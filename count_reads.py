#!/usr/bin/env python3
"""
Count reads per sample in paired-end FASTQ files and summarize across samples.

R1 and R2 of a pair always hold the same number of reads, so only one end is
counted (R1 by default); the number reported is the number of read pairs.

Output:
  <out>               TSV of per-sample read counts (sample, reads)
  <out>_summary.txt   samples counted/missing, total, mean, min, max, range
                      (also printed to stdout)

Example:
  python count_reads.py -s ./data -p popmap_mmar.txt -t 8 -o read_counts.tsv
"""

import argparse
import gzip
import os
import re
import sys
from collections import OrderedDict
from concurrent.futures import ProcessPoolExecutor, as_completed


def count_lines(path):
    """Number of lines in a FASTQ file (gzipped if the name ends in .gz)."""
    if os.path.getsize(path) == 0:
        raise ValueError("file is empty (0 bytes)")
    n, last = 0, b""
    with (gzip.open if path.endswith(".gz") else open)(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):  # 1 MB reads: ~4x faster than by line
            n += chunk.count(b"\n")
            last = chunk[-1:]
    return n + (last not in (b"", b"\n"))  # last line may lack a trailing newline


def read_popmap(path):
    """Sample names from column 1 of a popmap, in file order, without duplicates."""
    with open(path) as fh:
        names = [l.split()[0] for l in map(str.strip, fh) if l and not l.startswith("#")]
    for s in sorted({s for s in names if names.count(s) > 1}):
        print("WARNING: {} listed more than once in popmap; counting once".format(s),
              file=sys.stderr)
    return list(OrderedDict.fromkeys(names))


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-s", "--samples", default=".",
                   help="directory containing the FASTQ files (default: %(default)s)")
    p.add_argument("-p", "--popmap", help="popmap file; only samples in column 1 are counted "
                   "(default: all files in --samples ending in --suffix)")
    p.add_argument("-t", "--threads", type=int, default=len(os.sched_getaffinity(0)),
                   help="files to count in parallel (default: CPUs available, here %(default)s)")
    p.add_argument("-o", "--out", default="read_counts.tsv", help="per-sample TSV; summary "
                   "goes to <out stem>_summary.txt (default: %(default)s)")
    p.add_argument("-x", "--suffix", default=".1.fq.gz", help="file suffix of the read end "
                   "to count (default: %(default)s; use .2.fq.gz for R2)")
    args = p.parse_args()
    if args.threads < 1:
        p.error("--threads must be >= 1")
    if not os.path.isdir(args.samples):
        p.error("samples directory not found: {}".format(args.samples))
    if args.popmap and not os.path.exists(args.popmap):
        p.error("popmap not found: {}".format(args.popmap))
    if not os.access(os.path.dirname(os.path.abspath(args.out)), os.W_OK):
        p.error("cannot write output to {}".format(args.out))

    if args.popmap:
        requested, source = read_popmap(args.popmap), "popmap {}".format(args.popmap)
    else:
        source = "all *{} files in {}".format(args.suffix, args.samples)
        requested = sorted(  # natural sort: mmar_pop2 before mmar_pop10
            (f[:-len(args.suffix)] for f in os.listdir(args.samples)
             if f.endswith(args.suffix) and f != args.suffix
             and not f.endswith(".rem" + args.suffix)),  # skip Stacks .rem (orphan) files
            key=lambda s: [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", s)])

    paths = {s: os.path.join(args.samples, s + args.suffix) for s in requested}
    missing = [s for s in requested if not os.path.isfile(paths[s])]
    present = [s for s in requested if s not in missing]
    for s in missing:
        print("WARNING: no file for {} ({})".format(s, paths[s]), file=sys.stderr)
    if not present:
        sys.exit("ERROR: none of the {} requested samples have a *{} file in {}"
                 .format(len(requested), args.suffix, args.samples))

    workers = min(args.threads, len(present))
    print("Counting {} samples with {} workers".format(len(present), workers), file=sys.stderr)
    reads = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(count_lines, paths[s]): s for s in present}
        for fut in as_completed(futures):
            s = futures[fut]
            try:
                n = fut.result()
            except Exception as e:
                print("ERROR: {}: {}".format(s, e), file=sys.stderr)
                continue
            if n % 4:
                print("WARNING: {} has {} lines (not a multiple of 4); file may be truncated"
                      .format(s, n), file=sys.stderr)
            reads[s] = n // 4
            print("  {}\t{:,}".format(s, reads[s]), file=sys.stderr)
    counted = [s for s in present if s in reads]  # requested order
    failed = [s for s in present if s not in reads]
    if not counted:
        sys.exit("ERROR: no files could be counted")

    with open(args.out, "w") as fh:
        fh.write("sample\treads\n" + "".join("{}\t{}\n".format(s, reads[s]) for s in counted))
    total = sum(reads.values())
    lo, hi = min(counted, key=reads.get), max(counted, key=reads.get)
    lines = ["Read counts ({} end, i.e. read pairs)".format(args.suffix),
             "Samples from:      {}".format(source),
             "Samples counted:   {} of {}".format(len(counted), len(requested))]
    lines += ["{} ({}): {}".format(k, len(v), ", ".join(v))
              for k, v in (("Missing files", missing), ("Failed to read", failed)) if v]
    lines += ["Total reads:       {:,}".format(total),
              "Mean per sample:   {:,.1f}".format(total / len(counted)),
              "Min:               {:,} ({})".format(reads[lo], lo),
              "Max:               {:,} ({})".format(reads[hi], hi),
              "Range:             {:,}".format(reads[hi] - reads[lo]),
              "Per-sample table:  {}".format(args.out)]
    summary = "\n".join(lines) + "\n"
    with open(os.path.splitext(args.out)[0] + "_summary.txt", "w") as fh:
        fh.write(summary)
    print(summary, end="")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
