# Nanopore WGS Pipeline

## Purpose

Two-stage Snakemake pipeline for processing Oxford Nanopore whole genome sequencing data: alignment/filtering and variant calling.

## Requirements

- Snakemake installed in activated conda environment
- Access to Oscar HPC cluster
- Demultiplexed, basecalled FASTQ files

## Usage

### 1. Start Interactive Session
```bash
screen -S nanopore_pipeline
interact -n 8 -m 200g -t 12:00:00
```

### 2. Run Pipeline Stages
```bash
# Stage 1: Alignment and filtering
snakemake -s nanopore_alignment.smk --rerun-incomplete

# Stage 2: Variant calling
snakemake -s nanopore_variant_calling.smk --rerun-incomplete
```

## Configuration

Edit `mips_to_nanopore.yaml`:

### Required Parameters
- `fastq_dir`: Directory containing demultiplexed FASTQ files (.fastq.gz)
- `output_dir`: Output directory for results
- `genome_directory`: Reference genome directory (must contain genome.fa)
- `clair3_sif_path`: Path to Clair3 Singularity container
- `amplicon_targets`: BED file with amplicon coordinates (required if optional features enabled)

### Optional Parameters
- `enable_bam_filtering`: Filter BAMs using amplicon targets (default: false)
- `enable_coverage_analysis`: Generate coverage statistics (default: false)

## Pipeline Stages

### Stage 1: Alignment (nanopore_alignment.smk)
1. Align reads to reference with minimap2
2. Convert SAM to BAM and sort
3. Index BAM files
4. Optional: Filter BAMs by amplicon targets
5. Optional: Calculate amplicon coverage statistics

### Stage 2: Variant Calling (nanopore_variant_calling.smk)
1. Run Clair3 variant calling on BAM files
2. Index VCF/GVCF outputs
3. Merge multi-sample VCF and GVCF files

## Outputs

- `mapping/bam_files/`: Aligned BAM files and indices
- `mapping/filtered_bam_files/`: Filtered BAM files (if enabled)
- `coverage_analysis/`: Coverage tables (if enabled)
- `variant_calling/`: Individual and merged VCF/GVCF files

## Notes

- Pipeline automatically detects samples from FASTQ filenames
- Excludes files containing 'Undetermined' or 'NTC'
- Uses filtered BAMs for variant calling if filtering is enabled
- Falls back to unfiltered BAMs if filtering is disabled
