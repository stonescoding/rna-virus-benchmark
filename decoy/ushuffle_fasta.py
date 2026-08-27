#!/usr/bin/env python3
# ushuffle_fasta.py
# Generate a decoy FASTA by shuffling each contig sequence with uShuffle.
#
# uShuffle destroys biological sequence signal while preserving trinucleotide
# frequencies, making decoy contigs a realistic null model for estimating
# false-positive rates of contig-based viral detection tools
# (geNomad, DeepVirFinder, RdRp-scan).
#
# This script mirrors decoy_reads.py but operates on FASTA instead of FASTQ:
#   - same import:        from ushuffle import shuffle as ushuffle
#   - same call:          ushuffle(seq.encode(), k)
#   - same logging style
#
# Usage:
#   python3 ushuffle_fasta.py \
#       --input  <transcripts.fasta> \
#       --output <decoy_contigs.fasta> \
#       --sample <name> [--k 3] [--seed 42]

import os, argparse, logging
from ushuffle import shuffle as ushuffle

logging.basicConfig(
    level=logging.INFO,
    format="[%(asctime)s] %(levelname)s: %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger(__name__)


def parse_fasta(path):
    """Yield (header_line, sequence) pairs from a FASTA file."""
    header, parts = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(parts)
                header, parts = line, []
            else:
                parts.append(line)
    if header is not None:
        yield header, ''.join(parts)


def main():
    parser = argparse.ArgumentParser(
        description="Generate a decoy FASTA using uShuffle (trinucleotide-preserving)."
    )
    parser.add_argument("--input",  required=True,
                        help="Input FASTA (e.g. rnaSPAdes transcripts.fasta)")
    parser.add_argument("--output", required=True,
                        help="Output shuffled FASTA")
    parser.add_argument("--sample", required=True,
                        help="Sample name (used in log messages)")
    parser.add_argument("--k",      type=int, default=3,
                        help="k-mer size for uShuffle (default: 3 = trinucleotide)")
    parser.add_argument("--seed",   type=int, default=42,
                        help="Random seed (logged for reproducibility; default: 42)")
    args = parser.parse_args()

    log.info("uShuffle k=%d | Sample: %s | Seed: %d", args.k, args.sample, args.seed)
    log.info("Input : %s", args.input)
    log.info("Output: %s", args.output)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    n = 0
    with open(args.output, 'w') as fout:
        for header, seq in parse_fasta(args.input):
            if not seq:
                continue
            # Shuffle sequence preserving trinucleotide frequencies
            shuffled = ushuffle(seq.encode(), args.k).decode()
            fout.write(f'{header}\n')
            # Write in 60-character lines (standard FASTA wrapping)
            for i in range(0, len(shuffled), 60):
                fout.write(shuffled[i:i + 60] + '\n')
            n += 1

    log.info("  -> %d contigs written to: %s", n, args.output)
    log.info("Done.")


if __name__ == '__main__':
    main()
