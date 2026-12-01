#!/usr/bin/env python3
"""
Shared 5hmC region set and descriptive group comparisons.

Step 1  Read the candidate regions called separately in each 5hmC library
        (output of call_5hmc_regions.py) and merge overlapping intervals into
        one union region set.
Step 2  Re-count modified reads (reads still read as C, i.e. 5hmC) and total
        reads over every merged region in every library. By default the same
        CpGs are used in all four libraries, so the libraries are comparable.
Step 3  Per-region comparisons, ranked by a depth-aware effect size:
          KO_vs_WT_CD   KO_CD  vs WT_CD
          KO_vs_WT_HFD  KO_HFD vs WT_HFD
          HFD_vs_CD_WT  WT_HFD vs WT_CD
          HFD_vs_CD_KO  KO_HFD vs KO_CD
        Positive delta means higher in the first-named library.

One library per condition: results are descriptive rankings, not statistics.
Regions were selected because they are high in at least one library, so
differences are biased toward regions that look interesting in that library.

Needs call_5hmc_regions.py in the same directory. Its paths, depth filter and
loader are imported so both scripts always use identical settings.

Output (in <OUT_DIR>/merged_<cpg_set>/):
    merged_5hmC_regions.tsv          all merged regions, all libraries, all comparisons
    merged_5hmC_regions.bed          for IGV (score = number of libraries that called it x 250)
    <comparison>.ranked.tsv          comparable regions only, ranked by conservative_delta_pct
    merged_5hmC_regions.params.txt   versions, hashes, parameters, summary counts

Usage:
    python merge_compare_5hmc_regions.py
    python merge_compare_5hmc_regions.py --cpg-set per-library --merge-gap 200
    python merge_compare_5hmc_regions.py --fisher

Memory: loads all four counts files (about 20M CpGs each). Request ~16 GB.
"""

import argparse
import datetime as dt
import platform
import socket
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import call_5hmc.py as caller  # noqa: E402


LIBS = list(caller.SAMPLES)          # KO_CD, KO_HFD, WT_CD, WT_HFD
COMPARISONS = [                      # (name, library A, library B); delta = A - B
    ("KO_vs_WT_CD", "KO_CD", "WT_CD"),
    ("KO_vs_WT_HFD", "KO_HFD", "WT_HFD"),
    ("HFD_vs_CD_WT", "WT_HFD", "WT_CD"),
    ("HFD_vs_CD_KO", "KO_HFD", "KO_CD"),
]
Z = 1.96                             # 95% Wilson interval


# ---------------------------------------------------------------------
# Step 1: merge called regions
# ---------------------------------------------------------------------

def read_called_regions():
    frames, paths = [], {}
    for cond, sample in caller.SAMPLES.items():
        path = caller.OUT_DIR / f"{sample}_{cond}_5hmC_candidate_regions.tsv"
        if not path.exists():
            sys.exit(f"Missing caller output: {path}\n"
                     f"Run call_5hmc_regions.py --condition {cond} first.")
        df = pd.read_csv(path, sep="\t", usecols=["chrom", "start", "end"],
                         dtype={"chrom": str})
        df["chrom_raw"] = df["chrom"]
        df["chrom"] = df["chrom"].map(caller.strip_chr)
        df["library"] = cond
        frames.append(df)
        paths[cond] = path
    return pd.concat(frames, ignore_index=True), paths


def merge_regions(calls, gap):
    """Union of all called intervals; touching or overlapping (within gap bp) are merged."""
    display = dict(zip(calls["chrom"], calls["chrom_raw"]))
    pieces = []
    for chrom in sorted(calls["chrom"].unique(), key=caller.chrom_sort_key):
        g = calls[calls["chrom"] == chrom].sort_values(["start", "end"], kind="stable")
        s, e = g["start"].to_numpy(), g["end"].to_numpy()
        run_end = np.maximum.accumulate(e)
        new = np.r_[True, s[1:] > run_end[:-1] + gap]
        first = np.flatnonzero(new)
        piece = {
            "chrom_key": chrom,
            "start": s[first],
            "end": np.maximum.reduceat(e, first),
            "n_input_intervals": np.diff(np.r_[first, s.size]),
        }
        libs_col = g["library"].to_numpy()
        for lib in LIBS:
            piece[f"called_{lib}"] = np.add.reduceat((libs_col == lib).astype(np.int64), first) > 0
        pieces.append(pd.DataFrame(piece))
    m = pd.concat(pieces, ignore_index=True)
    flags = m[[f"called_{lib}" for lib in LIBS]].to_numpy()
    names = np.array(LIBS)
    m["n_libs_called"] = flags.sum(axis=1)
    m["called_in"] = [",".join(names[row]) for row in flags]
    m["chrom"] = m["chrom_key"].map(display)
    m["width_bp"] = m["end"] - m["start"]
    m.insert(0, "region_id", [f"MERGED_5hmC_{i + 1:06d}" for i in range(len(m))])
    return m


# ---------------------------------------------------------------------
# Step 2: re-quantify
# ---------------------------------------------------------------------

def load_libraries(cpg_set):
    libs, inputs = {}, {}
    for cond, sample in caller.SAMPLES.items():
        path = caller.COUNTS_DIR / caller.COUNTS_PATTERN.format(sample=sample)
        if not path.exists():
            sys.exit(f"Counts file not found: {path}")
        print(f"Reading {cond} ({sample}): {path}", flush=True)
        chroms, stats = caller.load_counts(path)
        libs[cond] = {
            caller.strip_chr(k): {"start": v["start"], "meth": v["meth"], "depth": v["depth"]}
            for k, v in chroms.items()
        }
        inputs[cond] = (path, stats)
        del chroms

    n_shared = None
    if cpg_set == "shared":
        common = set.intersection(*(set(libs[lib]) for lib in LIBS))
        n_shared = 0
        for lib in LIBS:
            libs[lib] = {c: libs[lib][c] for c in common}
        for chrom in common:
            shared = libs[LIBS[0]][chrom]["start"]
            for lib in LIBS[1:]:
                shared = np.intersect1d(shared, libs[lib][chrom]["start"], assume_unique=True)
            n_shared += int(shared.size)
            for lib in LIBS:
                a = libs[lib][chrom]
                keep = np.isin(a["start"], shared, assume_unique=True)
                libs[lib][chrom] = {k: v[keep] for k, v in a.items()}
    return libs, inputs, n_shared


def count_over_regions(a, starts, ends):
    """Modified reads, total reads and CpG count over [start, end) for each region."""
    if a is None:
        z = np.zeros(len(starts), dtype=np.int64)
        return z, z.copy(), z.copy()
    pos = a["start"]
    lo = np.searchsorted(pos, starts, side="left")
    hi = np.searchsorted(pos, ends, side="left")     # CpGs with start < region end
    cm = np.r_[0, np.cumsum(a["meth"], dtype=np.int64)]
    cd = np.r_[0, np.cumsum(a["depth"], dtype=np.int64)]
    return cm[hi] - cm[lo], cd[hi] - cd[lo], hi - lo


def quantify_all(merged, libs):
    cols, bg = {}, {}
    for lib in LIBS:
        tot_m = sum(int(a["meth"].sum(dtype=np.int64)) for a in libs[lib].values())
        tot_d = sum(int(a["depth"].sum(dtype=np.int64)) for a in libs[lib].values())
        bg[lib] = 100.0 * tot_m / tot_d
        mod = np.zeros(len(merged), dtype=np.int64)
        dep = np.zeros(len(merged), dtype=np.int64)
        ncp = np.zeros(len(merged), dtype=np.int64)
        for chrom, g in merged.groupby("chrom_key", sort=False):
            idx = g.index.to_numpy()
            mod[idx], dep[idx], ncp[idx] = count_over_regions(
                libs[lib].get(chrom), g["start"].to_numpy(), g["end"].to_numpy())
        pct = np.where(dep > 0, 100.0 * mod / np.maximum(dep, 1), np.nan)
        cols[f"{lib}_mod"] = mod
        cols[f"{lib}_depth"] = dep
        cols[f"{lib}_ncpg"] = ncp
        cols[f"{lib}_pct"] = np.round(pct, 3)
        cols[f"{lib}_fold"] = np.round(pct / bg[lib], 3)
    return pd.DataFrame(cols), bg


# ---------------------------------------------------------------------
# Step 3: comparisons
# ---------------------------------------------------------------------

def wilson(k, n):
    """95% Wilson interval for k/n, in percent."""
    k, n = k.astype(float), n.astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = k / n
        denom = 1 + Z**2 / n
        centre = (p + Z**2 / (2 * n)) / denom
        half = Z * np.sqrt(p * (1 - p) / n + Z**2 / (4 * n**2)) / denom
    return 100 * (centre - half), 100 * (centre + half)


def compare(tbl, name, a, b, min_cpgs, min_depth, use_fisher):
    ma, da, na = (tbl[f"{a}_mod"].to_numpy(), tbl[f"{a}_depth"].to_numpy(), tbl[f"{a}_ncpg"].to_numpy())
    mb, db, nb = (tbl[f"{b}_mod"].to_numpy(), tbl[f"{b}_depth"].to_numpy(), tbl[f"{b}_ncpg"].to_numpy())
    comparable = (na >= min_cpgs) & (nb >= min_cpgs) & (da >= min_depth) & (db >= min_depth)

    delta = tbl[f"{a}_pct"].to_numpy() - tbl[f"{b}_pct"].to_numpy()
    lo_a, hi_a = wilson(ma, da)
    lo_b, hi_b = wilson(mb, db)
    # Gap between the two confidence intervals, signed like delta; 0 if they overlap.
    cons = np.where(lo_a > hi_b, lo_a - hi_b, np.where(hi_a < lo_b, hi_a - lo_b, 0.0))
    l2 = np.log2(((ma + 0.5) / (da + 1)) / ((mb + 0.5) / (db + 1)))
    cons = np.where(comparable, cons, np.nan)

    out = {
        f"{name}__comparable": comparable,
        f"{name}__delta_pct": np.round(delta, 3),
        f"{name}__log2_fc_pseudo": np.round(l2, 3),
        f"{name}__conservative_delta_pct": np.round(cons, 3),
    }
    if use_fisher:
        try:
            from scipy.stats import fisher_exact
        except ImportError:
            sys.exit("--fisher needs scipy (pip install scipy).")
        p = np.full(len(tbl), np.nan)
        for i in np.flatnonzero(comparable):
            p[i] = fisher_exact([[ma[i], da[i] - ma[i]], [mb[i], db[i] - mb[i]]])[1]
        out[f"{name}__exploratory_fisher_p"] = p
    return pd.DataFrame(out)


def write_ranked(tbl, name, a, b, out_dir, use_fisher):
    sub = tbl.loc[tbl[f"{name}__comparable"]]
    out = pd.DataFrame({
        "region_id": sub["region_id"], "chrom": sub["chrom"], "start": sub["start"],
        "end": sub["end"], "width_bp": sub["width_bp"], "called_in": sub["called_in"],
        f"{a}_mod": sub[f"{a}_mod"], f"{a}_depth": sub[f"{a}_depth"], f"{a}_pct": sub[f"{a}_pct"],
        f"{b}_mod": sub[f"{b}_mod"], f"{b}_depth": sub[f"{b}_depth"], f"{b}_pct": sub[f"{b}_pct"],
        "delta_pct": sub[f"{name}__delta_pct"],
        "log2_fc_pseudo": sub[f"{name}__log2_fc_pseudo"],
        "conservative_delta_pct": sub[f"{name}__conservative_delta_pct"],
    })
    if use_fisher:
        out["exploratory_fisher_p"] = sub[f"{name}__exploratory_fisher_p"]
    order = np.lexsort((-out["delta_pct"].abs().to_numpy(),
                        -out["conservative_delta_pct"].abs().to_numpy()))
    out = out.iloc[order].reset_index(drop=True)
    out.insert(0, "rank", np.arange(1, len(out) + 1))
    out.to_csv(out_dir / f"{name}.ranked.tsv", sep="\t", index=False)
    return len(out)


# ---------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--cpg-set", choices=["shared", "per-library"], default="shared",
                    help="shared: only CpGs passing the depth filter in all four libraries (default); "
                         "per-library: each library's own CpGs")
    ap.add_argument("--merge-gap", type=int, default=0,
                    help="bp gap allowed when merging intervals from different libraries (default 0)")
    ap.add_argument("--min-cpgs", type=int, default=3,
                    help="CpGs a region needs in both libraries of a comparison (default 3)")
    ap.add_argument("--min-region-depth", type=int, default=30,
                    help="total reads a region needs in both libraries of a comparison (default 30)")
    ap.add_argument("--fisher", action="store_true",
                    help="add an exploratory Fisher p-value column (ignores biological variability)")
    ap.add_argument("--out-dir", type=Path, default=None)
    args = ap.parse_args()

    out_dir = args.out_dir or (caller.OUT_DIR / f"merged_{args.cpg_set.replace('-', '_')}")
    out_dir.mkdir(parents=True, exist_ok=True)

    print("Step 1: merging called regions", flush=True)
    calls, region_paths = read_called_regions()
    merged = merge_regions(calls, args.merge_gap)
    print(f"  {len(calls)} called intervals -> {len(merged)} merged regions", flush=True)

    print("Step 2: re-quantifying in every library", flush=True)
    libs, inputs, n_shared = load_libraries(args.cpg_set)
    counts_tbl, bg = quantify_all(merged, libs)
    tbl = pd.concat([merged, counts_tbl], axis=1)

    print("Step 3: comparisons", flush=True)
    comp_tables = [compare(tbl, n, a, b, args.min_cpgs, args.min_region_depth, args.fisher)
                   for n, a, b in COMPARISONS]
    tbl = pd.concat([tbl] + comp_tables, axis=1)
    n_ranked = {n: write_ranked(tbl, n, a, b, out_dir, args.fisher) for n, a, b in COMPARISONS}

    lead = ["region_id", "chrom", "start", "end", "width_bp", "n_libs_called", "called_in"]
    lib_cols = [f"{lib}_{k}" for lib in LIBS for k in ("mod", "depth", "ncpg", "pct", "fold")]
    comp_cols = [c for t in comp_tables for c in t.columns]
    base = out_dir / "merged_5hmC_regions"
    tbl[lead + lib_cols + comp_cols].to_csv(f"{base}.tsv", sep="\t", index=False)
    pd.DataFrame({
        "chrom": tbl["chrom"], "start": tbl["start"], "end": tbl["end"],
        "name": tbl["region_id"], "score": tbl["n_libs_called"] * 250, "strand": ".",
    }).to_csv(f"{base}.bed", sep="\t", index=False, header=False)

    lines = [
        f"date_utc:        {dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        f"host:            {socket.gethostname()}",
        f"script:          {Path(__file__).resolve()}",
        f"script_sha256:   {caller.file_sha256(__file__)}",
        f"caller_script:   {Path(caller.__file__).resolve()}",
        f"caller_sha256:   {caller.file_sha256(caller.__file__)}",
        f"python:          {platform.python_version()}",
        f"numpy:           {np.__version__}",
        f"pandas:          {pd.__version__}",
        f"cpg_set:         {args.cpg_set}",
        f"merge_gap_bp:    {args.merge_gap}",
        f"min_cpgs_for_comparison: {args.min_cpgs}",
        f"min_region_depth_for_comparison: {args.min_region_depth}",
        f"wilson_z:        {Z}",
        f"fisher_columns:  {args.fisher}",
        f"caller MIN_DEPTH (CpG depth filter): {caller.MIN_DEPTH}",
    ]
    for cond in LIBS:
        lines.append(f"region_input_{cond}: {region_paths[cond]}  sha256 {caller.file_sha256(region_paths[cond])}")
    for cond in LIBS:
        path, stats = inputs[cond]
        lines.append(f"counts_input_{cond}: {path}  {path.stat().st_size} bytes, "
                     f"{dt.datetime.fromtimestamp(path.stat().st_mtime).isoformat()}  {stats}")
    if n_shared is not None:
        lines.append(f"shared_cpgs_used: {n_shared}")
    for cond in LIBS:
        lines.append(f"background_5hmC_pct_{cond}: {bg[cond]:.4f}  (over the CpGs used here)")
    lines += [
        f"called_intervals_total: {len(calls)}",
        f"merged_regions:  {len(tbl)}",
        f"median_width_bp: {int(tbl['width_bp'].median())}",
    ]
    for k, v in tbl["n_libs_called"].value_counts().sort_index().items():
        lines.append(f"regions_called_in_{k}_libraries: {v}")
    for n, count in n_ranked.items():
        lines.append(f"comparable_regions_{n}: {count}")
    Path(f"{base}.params.txt").write_text("\n".join(lines) + "\n")

    print(f"Merged regions: {len(tbl)}", flush=True)
    for n, count in n_ranked.items():
        print(f"  {n}: {count} comparable regions ranked", flush=True)
    print(f"Wrote outputs to {out_dir}", flush=True)


if __name__ == "__main__":
    main()