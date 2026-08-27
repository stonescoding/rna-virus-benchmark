#!/usr/bin/env python3
# decoy_reads.py
# Generate decoy FASTQ files by shuffling reads with uShuffle.
#
# uShuffle destroys biological sequence signal while preserving trinucleotide
# frequencies, making decoy reads a realistic null model for estimating
# false-positive rates of viral detection tools.
#
# Usage:
#   python decoy_reads.py \
#       --r1 <R1.fastq.gz> --r2 <R2.fastq.gz> \
#       --out-dir <outdir> --sample <name> [--k 3] [--seed 42]

import gzip, random, os, argparse, logging
from ushuffle import shuffle as ushuffle

logging.basicConfig(
    level=logging.INFO,
    format="[%(asctime)s] %(levelname)s: %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger(__name__)


def process_fastq(infile, outfile, k, seed):
    """Shuffle every read in infile with uShuffle; write results to outfile."""
    opener     = gzip.open if infile.endswith(".gz")  else open
    out_opener = gzip.open if outfile.endswith(".gz") else open
    rng = random.Random(seed)
    n = 0
    with opener(infile, "rt") as fin, out_opener(outfile, "wt") as fout:
        while True:
            header = fin.readline()
            if not header:
                break
            seq  = fin.readline().rstrip()
            plus = fin.readline().rstrip()
            qual = fin.readline().rstrip()
            # Shuffle nucleotide sequence preserving trinucleotide frequencies
            new_seq = ushuffle(seq.encode(), k).decode()
            # Shuffle quality scores independently (preserves quality distribution)
            q_list  = list(qual)
            rng.shuffle(q_list)
            fout.write(f"{header.rstrip()}\n{new_seq}\n{plus}\n{''.join(q_list)}\n")
            n += 1
    return n


def main():
    parser = argparse.ArgumentParser(
        description="Generate decoy FASTQ files using uShuffle (trinucleotide-preserving)."
    )
    parser.add_argument("--r1",      required=True, help="Input R1 FASTQ (gzipped)")
    parser.add_argument("--r2",      required=True, help="Input R2 FASTQ (gzipped)")
    parser.add_argument("--out-dir", required=True, help="Output directory")
    parser.add_argument("--sample",  required=True, help="Sample name (used in output filenames)")
    parser.add_argument("--k",       type=int, default=3,
                        help="k-mer size for uShuffle (default: 3 = trinucleotide)")
    parser.add_argument("--seed",    type=int, default=42,
                        help="Random seed for quality-score shuffling (default: 42)")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    log.info("uShuffle k=%d | Sample: %s | Seed: %d", args.k, args.sample, args.seed)

    for tag, infile, seed_offset in [("r1", args.r1, 0), ("r2", args.r2, 1)]:
        outfile = os.path.join(args.out_dir, f"{args.sample}_decoy_{tag}.fastq.gz")
        log.info("Processing %s: %s", tag.upper(), infile)
        n = process_fastq(infile, outfile, args.k, args.seed + seed_offset)
        log.info("  -> %d reads written to: %s", n, outfile)

    log.info("Done.")


if __name__ == "__main__":
    main()
