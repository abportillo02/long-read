from pathlib import Path

input_dir = Path(
    "/net/nfs-irwrsrchnas01/labs/yunroseli_grp/"
    "mchosco/Abner/emseq-test/mapping/methyl/grcm39_v2"
)

output_dir = "/net/nfs-irwrsrchnas01/labs/yunroseli_grp/mchosco/Abner/emseq-test/mapping/methyl/grcm39_v2/DSS_input/5hmC_DSS"
output_dir.mkdir(exist_ok=True)

samples = [
    "YRLP_0071",
    "YRLP_0072",
    "YRLP_0074",
    "YRLP_0076",
]

for sample in samples:

    infile = input_dir / f"{sample}.grcm39.counts.bed"
    outfile = output_dir / f"{sample}.DSS.txt"

    count = 0

    with open(infile) as fin, open(outfile, "w") as fout:

        fout.write("chr\tpos\tN\tX\n")

        for line in fin:

            fields = line.strip().split()

            if len(fields) != 5:
                continue

            chrom, start, end, meth, unmeth = fields

            pos = int(start) + 1
            meth = int(meth)
            unmeth = int(unmeth)

            total = meth + unmeth

            if total == 0:
                continue

            fout.write(
                f"{chrom}\t{pos}\t{total}\t{meth}\n"
            )

            count += 1

    print(f"{sample}: {count:,} CpGs converted")
    print(f"Output: {outfile}")
