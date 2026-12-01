#!/usr/bin/env python3
"""
Candidate 5hmC regions from per-CpG counts, one sample at a time.

Stage A: find candidate peaks
  1. Tile each chromosome in 1 kb windows.
  2. Keep CpGs with depth >= MIN_DEPTH.
  3. In each window take the strongest qualifying CpG (the "seed").
  4. Build the chain of qualifying CpGs around each seed: consecutive
     qualifying CpGs no more than EXTEND_GAP_BP apart, in both directions.
     The other CpGs in that chain are the seed's supporting neighbors.
  5. Retain seeds with at least MIN_SUPPORT_NEIGHBORS supporting neighbors; the
     retained region spans the whole chain.
  6. Merge retained windows that are adjacent and whose spans are close.

Stage B: quantify each merged region (see COLUMNS below).

A "qualifying" (signal) CpG has depth >= MIN_DEPTH, at least MIN_MOD_READS
modified reads, and a percent 5hmC of at least SUPPORT_FOLD x the sample's
genome-wide mean. A seed must also reach SEED_FOLD x the genome-wide mean.

Input : lifted (GRCm39) counts, columns chrom, start, end, methylated, unmethylated
Output: <OUT_DIR>/<sample>_<condition>_5hmC_candidate_regions.tsv
        <OUT_DIR>/<sample>_<condition>_5hmC_candidate_regions.bed   (for IGV)
        <OUT_DIR>/<sample>_<condition>_5hmC_candidate_regions.params.txt

One sample per condition: results are descriptive, not replicate-based statistics.

Usage:
    python call_5hmc_regions.py                    # all four 5hmC libraries
    python call_5hmc_regions.py --condition KO_CD  # one library
"""

import argparse
import datetime as dt
import hashlib
import os
import platform
import socket
import sys
from pathlib import Path

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------
# PATHS (edit if needed)
# ---------------------------------------------------------------------

PROJECT = Path(os.environ.get(
    "PROJECT",
    "/net/nfs-irwrsrchnas01/labs/yunroseli_grp/mchosco/Abner/emseq-test",
))
COUNTS_DIR = PROJECT / "mapping" / "methyl" / "grcm39_v2"
COUNTS_PATTERN = "{sample}.grcm39.counts.bed"
# Column order in the counts file. Only the first five columns are read.
COUNT_COLUMNS = ["chrom", "start", "end", "meth", "unmeth"]
OUT_DIR = PROJECT / "mapping" / "hmC_peaks"

SAMPLES = {            # 5hmC-seq libraries
    "KO_CD": "YRLP_0076",
    "KO_HFD": "YRLP_0072",
    "WT_CD": "YRLP_0074",
    "WT_HFD": "YRLP_0071",
}

# ---------------------------------------------------------------------
# PARAMETERS (starting values, tune after looking at the first output)
# ---------------------------------------------------------------------

WINDOW_BP = 1000           # window size for seed selection
MIN_DEPTH = 5              # minimum reads at a CpG to be used at all
MIN_MOD_READS = 2          # modified reads needed for a CpG to count as signal
SEED_FOLD = 4.0            # seed percent must be >= this x genome-wide mean
SUPPORT_FOLD = 2.0         # supporting CpG percent must be >= this x mean
EXTEND_GAP_BP = 500        # qualifying CpGs this close or closer belong to one chain
MIN_SUPPORT_NEIGHBORS = 2  # other qualifying CpGs needed in the seed's chain
MERGE_GAP_WINDOWS = 0      # 0 = merge only directly adjacent windows
MERGE_MAX_GAP_BP = 1000    # ...and only if their spans are within this many bp
NULL_SEED = 1              # random seed for the permutation null (reproducible)

CHUNK_SIZE = 2_000_000
CANONICAL = {str(i) for i in range(1, 20)} | {"X", "Y"}   # chr prefix ignored

PARAMETER_NAMES = [
    "WINDOW_BP", "MIN_DEPTH", "MIN_MOD_READS", "SEED_FOLD", "SUPPORT_FOLD",
    "EXTEND_GAP_BP", "MIN_SUPPORT_NEIGHBORS",
    "MERGE_GAP_WINDOWS", "MERGE_MAX_GAP_BP", "NULL_SEED",
]


# ---------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------

def strip_chr(name):
    name = str(name)
    return name[3:] if name.lower().startswith("chr") else name


def chrom_sort_key(name):
    s = strip_chr(name)
    return (0, int(s), "") if s.isdigit() else (1, 0, s)


def detect_skiprows(path, max_lines=10):
    """Count leading header lines before the first data row."""
    skip = 0
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) > 2 and fields[1].isdigit():
                break
            skip += 1
            if skip >= max_lines:
                break
    return skip


def load_counts(path):
    """Read a counts file, keep canonical chromosomes and CpGs with depth >= MIN_DEPTH.

    Returns a dict chrom -> arrays (start, end, meth, depth), sorted by start with
    duplicate start positions removed, plus load statistics.
    """
    reader = pd.read_csv(
        path, sep="\t", header=None, skiprows=detect_skiprows(path),
        names=COUNT_COLUMNS, usecols=range(len(COUNT_COLUMNS)),
        dtype={"chrom": str, "start": "int64", "end": "int64",
               "meth": "float64", "unmeth": "float64"},
        comment="#", chunksize=CHUNK_SIZE, on_bad_lines="skip",
    )
    pieces, n_read = [], 0
    for chunk in reader:
        n_read += len(chunk)
        keep_names = {c for c in chunk["chrom"].unique() if strip_chr(c) in CANONICAL}
        chunk = chunk[chunk["chrom"].isin(keep_names)]
        depth = chunk["meth"] + chunk["unmeth"]
        keep = (depth >= MIN_DEPTH) & (chunk["meth"] >= 0) & (chunk["unmeth"] >= 0)
        chunk = chunk[keep]
        if chunk.empty:
            continue
        pieces.append(pd.DataFrame({
            "chrom": chunk["chrom"].to_numpy(),
            "start": chunk["start"].to_numpy(),
            "end": chunk["end"].to_numpy(),
            "meth": chunk["meth"].to_numpy().astype(np.int32),
            "depth": depth[keep].to_numpy().astype(np.int32),
        }))
    if not pieces:
        sys.exit(f"No CpGs passed the filters in {path}. Check chromosome names and columns.")

    df = pd.concat(pieces, ignore_index=True)
    chroms, n_dup = {}, 0
    for chrom, g in df.groupby("chrom", sort=False):
        g = g.sort_values("start", kind="stable")
        dup = g["start"].duplicated(keep="first")
        n_dup += int(dup.sum())
        g = g[~dup]
        chroms[chrom] = {
            "start": g["start"].to_numpy(),
            "end": g["end"].to_numpy(),
            "meth": g["meth"].to_numpy(),
            "depth": g["depth"].to_numpy(),
        }
    stats = {
        "cpgs_read": n_read,
        "cpgs_used_canonical_depth_filtered": int(sum(len(a["start"]) for a in chroms.values())),
        "duplicate_positions_dropped": n_dup,
    }
    return chroms, stats


# ---------------------------------------------------------------------
# Stage A
# ---------------------------------------------------------------------

def find_regions(a, signal, seed_min):
    """Return (starts, ends, n_windows) of merged regions, plus seed counts."""
    pos, end, meth, depth = a["start"], a["end"], a["meth"], a["depth"]
    pct = 100.0 * meth / depth
    win = pos // WINDOW_BP

    cand = np.flatnonzero(signal & (pct >= seed_min))
    if cand.size == 0:
        return None, 0, 0

    # Strongest qualifying CpG per window (ties broken by depth).
    order = cand[np.lexsort((depth[cand], pct[cand], win[cand]))]
    last = np.r_[np.flatnonzero(np.diff(win[order])), order.size - 1]
    seeds = order[last]
    n_seed_windows = int(seeds.size)

    # Chains of qualifying CpGs: consecutive ones no more than EXTEND_GAP_BP apart.
    # A seed's supporting neighbors are the other CpGs in its chain.
    supp_idx = np.flatnonzero(signal)
    supp_pos, supp_end = pos[supp_idx], end[supp_idx]
    new_chain = np.r_[True, np.diff(supp_pos) > EXTEND_GAP_BP]
    chain_id = np.cumsum(new_chain) - 1
    chain_first = np.flatnonzero(new_chain)
    chain_last = np.r_[chain_first[1:] - 1, supp_pos.size - 1]
    chain_size = chain_last - chain_first + 1

    chain = chain_id[np.searchsorted(supp_pos, pos[seeds])]   # seeds are qualifying CpGs
    keep = (chain_size[chain] - 1) >= MIN_SUPPORT_NEIGHBORS
    if not keep.any():
        return None, n_seed_windows, 0
    seeds, chain = seeds[keep], chain[keep]
    w = win[seeds]
    ext_start = supp_pos[chain_first[chain]]               # span of the whole chain
    ext_end = supp_end[chain_last[chain]]
    n_retained = int(seeds.size)

    # Merge adjacent retained windows whose supported spans are close or overlap.
    group_starts = [0]
    cur_end = ext_end[0]
    for i in range(1, n_retained):
        adjacent = (w[i] - w[i - 1]) <= 1 + MERGE_GAP_WINDOWS
        close = (ext_start[i] - cur_end) <= MERGE_MAX_GAP_BP
        overlap = ext_start[i] <= cur_end
        if (adjacent and close) or overlap:
            cur_end = max(cur_end, ext_end[i])
        else:
            group_starts.append(i)
            cur_end = ext_end[i]
    gs = np.asarray(group_starts)
    starts = np.minimum.reduceat(ext_start, gs)
    ends = np.maximum.reduceat(ext_end, gs)
    n_windows = np.diff(np.r_[gs, n_retained])
    return (starts, ends, n_windows), n_seed_windows, n_retained


# ---------------------------------------------------------------------
# Stage B
# ---------------------------------------------------------------------

COLUMNS = [
    "chrom", "start", "end", "region_id", "n_windows", "width_bp",
    "peak_max_pct", "peak_max_pos", "peak_max_depth", "peak_max_mod_reads",
    "mean_pct_unweighted", "weighted_pct", "fold_over_background",
    "n_cpgs_covered", "n_supported_cpgs", "integrated_pct_sum",
    "total_mod_reads", "mean_depth",
]


def quantify_regions(chrom, a, signal, regions, bg_pct):
    starts, ends, n_windows = regions
    pos, meth, depth = a["start"], a["meth"], a["depth"]
    pct = 100.0 * meth / depth
    pct_sig = np.where(signal, pct, -1.0)      # peak maximum uses qualifying CpGs only

    lo = np.searchsorted(pos, starts, side="left")
    hi = np.searchsorted(pos, ends, side="left")     # CpGs with start < region end
    cs_meth = np.r_[0, np.cumsum(meth, dtype=np.int64)]
    cs_depth = np.r_[0, np.cumsum(depth, dtype=np.int64)]
    cs_pct = np.r_[0.0, np.cumsum(pct)]
    cs_sig = np.r_[0, np.cumsum(signal, dtype=np.int64)]

    n_cov = hi - lo
    sum_meth = cs_meth[hi] - cs_meth[lo]
    sum_depth = cs_depth[hi] - cs_depth[lo]
    sum_pct = cs_pct[hi] - cs_pct[lo]
    n_sig = cs_sig[hi] - cs_sig[lo]

    pk_pct = np.empty(len(starts))
    pk_pos = np.empty(len(starts), dtype=np.int64)
    pk_depth = np.empty(len(starts), dtype=np.int64)
    pk_mod = np.empty(len(starts), dtype=np.int64)
    for i in range(len(starts)):
        seg = pct_sig[lo[i]:hi[i]]
        m = seg.max()
        ties = np.flatnonzero(seg == m)
        j = lo[i] + ties[np.argmax(depth[lo[i] + ties])]
        pk_pct[i], pk_pos[i], pk_depth[i], pk_mod[i] = pct[j], pos[j], depth[j], meth[j]

    weighted = 100.0 * sum_meth / sum_depth
    return pd.DataFrame({
        "chrom": chrom,
        "start": starts,
        "end": ends,
        "n_windows": n_windows,
        "width_bp": ends - starts,
        "peak_max_pct": pk_pct.round(3),
        "peak_max_pos": pk_pos,
        "peak_max_depth": pk_depth,
        "peak_max_mod_reads": pk_mod,
        "mean_pct_unweighted": (sum_pct / n_cov).round(3),
        "weighted_pct": weighted.round(3),
        "fold_over_background": (weighted / bg_pct).round(3),
        "n_cpgs_covered": n_cov,
        "n_supported_cpgs": n_sig,
        "integrated_pct_sum": sum_pct.round(2),
        "total_mod_reads": sum_meth,
        "mean_depth": (sum_depth / n_cov).round(2),
    })


# ---------------------------------------------------------------------
# One sample
# ---------------------------------------------------------------------

def compute_signal(a, support_min):
    """Boolean array: CpGs that qualify as 5hmC signal."""
    pct = 100.0 * a["meth"] / a["depth"]
    return (a["meth"] >= MIN_MOD_READS) & (pct >= support_min)


def count_regions(chroms, support_min, seed_min, perm_seed):
    """Run the same caller after shuffling (methylated, depth) pairs among CpGs.

    Shuffling within each chromosome keeps the per-CpG depth and percent
    distribution but destroys spatial clustering, so the number of regions it
    still finds is a rough measure of how often noise alone passes the filters.
    """
    rng = np.random.default_rng(perm_seed)
    total = 0
    for chrom in sorted(chroms, key=chrom_sort_key):
        a = chroms[chrom]
        perm = rng.permutation(len(a["start"]))
        shuffled = {"start": a["start"], "end": a["end"],
                    "meth": a["meth"][perm], "depth": a["depth"][perm]}
        regions, _, _ = find_regions(shuffled, compute_signal(shuffled, support_min), seed_min)
        if regions is not None:
            total += len(regions[0])
    return total


def file_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def run_sample(condition, sample_id, n_null):
    path = COUNTS_DIR / COUNTS_PATTERN.format(sample=sample_id)
    if not path.exists():
        sys.exit(f"Counts file not found: {path}")
    print(f"\n=== {condition} ({sample_id}) ===\nReading {path}", flush=True)
    chroms, load_stats = load_counts(path)

    tot_meth = sum(int(a["meth"].sum(dtype=np.int64)) for a in chroms.values())
    tot_depth = sum(int(a["depth"].sum(dtype=np.int64)) for a in chroms.values())
    bg_pct = 100.0 * tot_meth / tot_depth
    support_min = SUPPORT_FOLD * bg_pct
    seed_min = max(SEED_FOLD * bg_pct, support_min)
    print(f"Genome-wide mean 5hmC (depth>={MIN_DEPTH} CpGs): {bg_pct:.3f}%  "
          f"seed >= {seed_min:.2f}%, support >= {support_min:.2f}%", flush=True)

    tables, n_seed_windows, n_retained = [], 0, 0
    for chrom in sorted(chroms, key=chrom_sort_key):
        a = chroms[chrom]
        signal = compute_signal(a, support_min)
        regions, n_seed, n_ret = find_regions(a, signal, seed_min)
        n_seed_windows += n_seed
        n_retained += n_ret
        if regions is not None:
            tables.append(quantify_regions(chrom, a, signal, regions, bg_pct))

    if not tables:
        print("No regions retained. Consider lowering SEED_FOLD, SUPPORT_FOLD or "
              "MIN_SUPPORT_NEIGHBORS.", flush=True)
        return
    out = pd.concat(tables, ignore_index=True)
    out["region_id"] = [f"{condition}_5hmC_{i + 1:06d}" for i in range(len(out))]
    out = out[COLUMNS]

    null_counts = [count_regions(chroms, support_min, seed_min, NULL_SEED + k)
                   for k in range(n_null)]

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    base = OUT_DIR / f"{sample_id}_{condition}_5hmC_candidate_regions"
    out.to_csv(f"{base}.tsv", sep="\t", index=False)
    bed = pd.DataFrame({
        "chrom": out["chrom"], "start": out["start"], "end": out["end"],
        "name": out["region_id"],
        "score": np.clip((out["weighted_pct"] * 10).round(), 0, 1000).astype(int),
        "strand": ".",
    })
    bed.to_csv(f"{base}.bed", sep="\t", index=False, header=False)

    lines = [
        f"date_utc:        {dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        f"host:            {socket.gethostname()}",
        f"script:          {Path(__file__).resolve()}",
        f"script_sha256:   {file_sha256(__file__)}",
        f"python:          {platform.python_version()}",
        f"numpy:           {np.__version__}",
        f"pandas:          {pd.__version__}",
        f"condition:       {condition}",
        f"library:         {sample_id}",
        f"input:           {path}",
        f"input_size_mtime: {path.stat().st_size} bytes, "
        f"{dt.datetime.fromtimestamp(path.stat().st_mtime).isoformat()}",
        f"chromosomes:     canonical autosomes + X + Y (chr prefix ignored)",
    ]
    lines += [f"{name}: {globals()[name]}" for name in PARAMETER_NAMES]
    lines += [
        f"genome_mean_5hmC_pct: {bg_pct:.4f}",
        f"seed_min_pct:    {seed_min:.4f}",
        f"support_min_pct: {support_min:.4f}",
    ]
    lines += [f"{k}: {v}" for k, v in load_stats.items()]
    lines += [
        f"windows_with_qualifying_seed: {n_seed_windows}",
        f"windows_retained_after_neighbor_support: {n_retained}",
        f"merged_regions:  {len(out)}",
        f"median_width_bp: {int(out['width_bp'].median())}",
        f"median_weighted_pct: {out['weighted_pct'].median():.3f}",
    ]
    if null_counts:
        mean_null = float(np.mean(null_counts))
        lines += [
            f"null_permutations: {len(null_counts)} (seeds {NULL_SEED}..{NULL_SEED + len(null_counts) - 1})",
            f"null_regions_per_permutation: {null_counts}",
            f"rough_false_discovery_estimate: {min(1.0, mean_null / len(out)):.3f}",
        ]
    Path(f"{base}.params.txt").write_text("\n".join(lines) + "\n")

    print(f"Windows with a qualifying seed: {n_seed_windows}", flush=True)
    print(f"Retained after neighbor support: {n_retained}", flush=True)
    print(f"Merged regions: {len(out)} (median width {int(out['width_bp'].median())} bp)", flush=True)
    if null_counts:
        print(f"Permutation null: mean {np.mean(null_counts):.0f} regions "
              f"(n={len(null_counts)}) vs {len(out)} observed; rough false discovery "
              f"estimate {min(1.0, np.mean(null_counts) / len(out)):.2f}", flush=True)
    print(f"Wrote {base}.tsv / .bed / .params.txt", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    parser.add_argument("--condition", choices=list(SAMPLES), nargs="+",
                        help="condition(s) to run (default: all four)")
    parser.add_argument("--null-permutations", type=int, default=3,
                        help="shuffled-data runs used to estimate noise-only regions "
                             "(default 3, 0 to skip)")
    args = parser.parse_args()
    for condition in (args.condition or list(SAMPLES)):
        run_sample(condition, SAMPLES[condition], args.null_permutations)


if __name__ == "__main__":
    main()