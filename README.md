# RNA Virus Detection Benchmark

A reproducible pipeline for benchmarking RNA virus/phage detection tools on metagenomic sequencing data, using a spike-in simulation framework with known ground truth.

This is a **sanitised, self-contained extract** of the benchmarking component of my MSc thesis (*Systematic Evaluation of RNA Virus Detection Approaches in VLP-Enriched Metagenomics Data from a Human Birth Cohort*, Vatanen Lab, University of Helsinki, HiLIFE, 2025–2026). The thesis analysed real reads from an unpublished birth-cohort study; that part is not included here. What **is** included is the part of the pipeline that never touches cohort data: synthetic ground-truth generation, the detection-tool wrappers, and the true/false-positive-rate analysis, all with cohort-specific paths, project identifiers, and sample IDs replaced by placeholders.

## What this demonstrates

Given four metagenomic viral/phage detection tools (Kraken2/Bracken, BAQLaVa, geNomad, VITAP), how do you know whether a detection reflects real biological signal or an artifact of the method?

The approach:

1. **Decoy generation** (`decoy/`) — shuffle real reads/contigs with [uShuffle](https://github.com/agdanov/uShuffle), preserving trinucleotide frequency but destroying biological signal. Any tool that reports a detection on decoy input is, by construction, reporting a false positive. This is the basis of the false-positive-rate estimate.
2. **Spike-in generation** (`spike_in/`) — simulate reads from four public NCBI GenBank reference genomes at defined mutation rates (0–30%) and read depths (50–5000 reads), using [InSilicoSeq](https://github.com/HadrienG/InSilicoSeq), and concatenate them onto real background reads. Because the ground truth (which species, at what abundance, at what divergence from the reference) is known exactly, every detection can be scored as a true or false negative.
3. **Detection** (`detection/`) — run each tool across the full factorial design (5 samples × 7 mutation rates × 8 read depths = 280 conditions), as SLURM array jobs on an HPC cluster.
4. **Analysis** (`analysis/`) — compute sensitivity (TPR) as a function of mutation rate and read depth per tool and per species, and false-positive rate from the decoy runs.

## What's deliberately excluded

- Any script that operates on the real cohort's full sample set, characterises its actual viral community composition, or references the unpublished study by name.
- All result files (figures, tables) — these were generated from data that isn't public. The thesis itself is available on request.
- Real sample identifiers, HPC project/account numbers, and absolute cluster paths — replaced with placeholder sample IDs (`S1`–`S5`) and environment variables (`PROJECT_ROOT`, `REF_DB_ROOT`, `APPTAINER_DIR`).

## Structure

```
decoy/            uShuffle-based decoy generation (FASTQ and FASTA)
spike_in/          Spike-in read simulation and concatenation (SLURM array job)
detection/
  kraken2_bracken/  Kraken2 + Bracken wrappers, plus the standard KrakenTools/
                     Bracken merge utilities (third-party, GPL-3.0, included
                     as distributed — see their headers for attribution)
  baqlava/          BAQLaVa wrapper (Apptainer)
  genomad/          geNomad wrapper (Apptainer)
  vitap/            VITAP wrapper (Apptainer)
analysis/
  true_positive_rate.R    Sensitivity analysis + figures across the factorial design
  false_positive_rate.R   False-positive rate from decoy samples + figure
```

## Running it

These scripts were written for a SLURM-managed HPC cluster (originally CSC's Puhti, Finland) with Apptainer for containerised tools. To run them elsewhere:

1. Set `PROJECT_ROOT`, `REF_DB_ROOT`, and `APPTAINER_DIR` to your own storage locations.
2. Replace `YOUR_SLURM_ACCOUNT` in each `#SBATCH` header with your own allocation.
3. Populate `PROJECT_ROOT` with your own reads and reference genomes — the sample IDs and paths here are illustrative placeholders, not runnable out of the box against real data.

## License

My own code (`decoy/`, `spike_in/`, `detection/*/[a-z]*.sh`, `analysis/`) is released under the MIT License (see `LICENSE`). `detection/kraken2_bracken/combine_kreports.py` and `combine_bracken_outputs.py` are third-party utilities from [KrakenTools](https://github.com/jenniferlu717/KrakenTools) and [Bracken](https://github.com/jenniferlu717/Bracken) (Jennifer Lu), included unmodified under their original GPL-3.0 license and headers.
