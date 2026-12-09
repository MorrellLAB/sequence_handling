# sequence_handling v4.0.0 Workflow Diagram

## Overview
`sequence_handling` now supports three main variant calling paths: the traditional GATK short-read path, a new long-read Clair3 path, and a lightweight SNP-only bcftools path. External DeepVariant GVCFs, particularly from UG100 reads, can also be side-loaded into GLnexus for joint genotyping. These alternative paths converge at optional joint calling and downstream filtering, although UG100-derived joint calls may require additional filtering beyond the default VCF cleanup steps.

## Complete Workflow

```
┌─────────────────────────────────────────────────────────────────────────┐
│ 1. QUALITY CONTROL & PREPROCESSING (All paths share these steps)         │
├─────────────────────────────────────────────────────────────────────────┤
│ Handler 1: Fastp / Fastplong                                            │
│   Input: Raw Illumina/ONT/PacBio FASTQ reads                            │
│   Output: Trimmed FASTQ files + QC reports                              │
│                                                                           │
│ Handler 2: Read_Mapping (BWA-MEM for short reads, minimap2 for long)   │
│   Input: Trimmed FASTQ files                                            │
│   Output: SAM files                                                      │
│                                                                           │
│ Handler 3: SAM_Processing                                               │
│   Input: SAM files                                                       │
│   Output: Sorted, deduplicated, indexed BAM files                        │
│                                                                           │
│ Handler 4: Coverage_Mapping                                             │
│   Input: BAM files                                                       │
│   Output: Coverage histograms and statistics                             │
└────────┬──────────────────────────┬──────────────────────────┬──────────────────────┘
         │                          │                          │
         ▼                          ▼                          ▼
┌────────────────────────┐  ┌──────────────────────┐  ┌──────────────────┐
│  GATK SHORT-READ PATH  │  │  CLAIR3 LONG-READ    │  │ BCFTOOLS SNP-ONLY│
│   (Default, GATK 4.6)  │  │      PATH            │  │     PATH         │
├────────────────────────┤  ├──────────────────────┤  ├──────────────────┤
│                        │  │                      │  │                  │
│ H5: Haplotype_Caller   │  │ H13: Clair3_Variant_ │  │ H14: Bcftools_   │
│ → Per-sample GVCF      │  │      Calling         │  │      Mpileup_    │
│                        │  │ → Per-sample VCF     │  │      Variant_    │
│ H6: Genomics_DB_Import │  │   (auto model sel.)  │  │      Calling     │
│ → GenomicsDB           │  │   [ONT/Q20/HIFI]     │  │ → Per-sample VCF │
│                        │  │                      │  │   (SNPs only)    │
│ H7: Genotype_GVCFs     │  │                      │  │                  │
│ → Per-chromosome VCF   │  │                      │  │                  │
│                        │  │                      │  │                  │
│ H8: Create_HC_Subset   │  │                      │  │                  │
│ (Optional filtering)   │  │                      │  │                  │
│                        │  │                      │  │                  │
│ H9: Variant_Recal      │  │                      │  │                  │
│ (Optional VQSR)        │  │                      │  │                  │
└────────┬───────────────┘  └──────────┬───────────┘  └────────┬─────────┘
         │                            │                        │
         └────────────────┬───────────┴────────────┬───────────┘
                          │                        │
                          ▼                        ▼
                ┌──────────────────────────────┐
                │ Side-loaded DeepVariant GVCFs│
                │ (especially UG100 datasets)  │
                │ → External per-sample GVCFs  │
                └──────────────┬───────────────┘
                               │
                               ▼
         ┌────────────────────────────────────────┐
         │ H15: GLnexus_Joint_Calling (Optional)  │
         │ Input: Multi-sample VCF/GVCF list      │
         │ Function:                              │
         │  • Convert VCF → BCF                   │
         │  • Run GLnexus (DeepVariant config)    │
         │  • Output: Joint VCF (all samples)     │
         │  • Supports side-loaded DeepVariant    │
         │    GVCFs for UG100 joint calling       │
         │                                        │
         │ Dependencies:                          │
         │  • glnexus, bcftools, samtools        │
         └────────────┬─────────────────────────┘
                      │
                      ▼
         ┌────────────────────────────────────────┐
         │ H10-12: GATK Filtering (Optional)      │
         ├────────────────────────────────────────┤
         │ H10: Variant_Filtering                 │
         │   → Per-sample filtered VCF            │
         │   → Add UG100-specific filtering when  │
         │     starting from side-loaded          │
         │     DeepVariant GVCFs                  │
         │                                        │
         │ H11: Variant_Analysis                  │
         │   → Quality metrics & statistics       │
         │                                        │
         │ H12: [Deprecated GATK tools]           │
         │   → Use only if needed                 │
         └────────────────────────────────────────┘
                      │
                      ▼
         ┌────────────────────────────────────────┐
         │ FINAL OUTPUTS                          │
         ├────────────────────────────────────────┤
         │ • Filtered VCF files (per-sample)      │
         │ • Joint VCF file (if GLnexus used)     │
         │ • Quality metrics and statistics       │
         │ • Coverage reports                     │
         └────────────────────────────────────────┘
```

## Path Selection Guide

### Use GATK Short-Read Path (Handlers 5-12) when:
- Processing Illumina short-read (paired-end) data
- You need comprehensive VQSR recalibration
- You want to use GATK's best-practices germline workflow
- Indel detection is critical

### Use Clair3 Long-Read Path (Handler 13) when:
- Processing ONT (Oxford Nanopore) long-read data
- Processing PacBio HiFi long-read data
- Basecaller information is available (ONT specific)
- You want a non-GATK variant caller optimized for long reads
- Per-sample discovery is the primary goal

### Use Bcftools SNP-Only Path (Handler 14) when:
- You need SNPs only (no indels)
- Processing short-read data with minimal computational overhead
- A lightweight alternative to GATK is preferred
- Memory constraints are a concern

## Joint Calling with GLnexus (Handler 15)

GLnexus consolidates per-sample variant calls into joint genotypes. It is:
- **Required** if using Clair3 for multi-sample studies
- **Required** if using Bcftools_Mpileup for multi-sample studies
- **Supported** for side-loaded DeepVariant GVCFs, including UG100-derived callsets
- **Optional** if using GATK path (GATK has its own joint calling: Genomics_DB_Import + Genotype_GVCFs)
- **Recommended** for non-GATK callers (better than forcing through GATK's pipeline)

When GLnexus is driven from external DeepVariant GVCFs, especially UG100 data, plan for an additional filtering pass after joint calling to handle caller- and platform-specific artifacts.

## Configuration Parameters

### Fastp (Handler 1)
- `SAMPLE_LIST`: List of sample IDs
- `RAW_FASTQ_DIRECTORY`: Directory containing raw FASTQ files
- `OUTPUT_DIRECTORY`: Directory for trimmed FASTQ output
- Quality thresholds and adapter sequences

### Read_Mapping (Handler 2)
- `SAMPLE_LIST`: List of sample IDs
- `FASTQ_DIRECTORY`: Directory containing trimmed FASTQ files
- `REFERENCE_GENOME`: Path to reference FASTA file
- `MAPPER`: Usually BWA-MEM; minimap2 for long reads
- `NUM_THREADS`: Threads per job

### Clair3_Variant_Calling (Handler 13)
- `SAMPLE_LIST`: List of sample IDs
- `BAM_DIRECTORY`: Directory containing sorted BAM files
- `REFERENCE_GENOME`: Path to reference FASTA file
- `SEQUENCING_PLATFORM`: ONT, ONT_Q20, or PACBIO_HIFI
- `BASECALLER` (optional): For ONT read tracking
- `NUM_THREADS`: Threads per job
- `MEMORY`: Memory in MB per job

### Bcftools_Mpileup_Variant_Calling (Handler 14)
- `SAMPLE_LIST`: List of sample IDs
- `BAM_DIRECTORY`: Directory containing sorted BAM files
- `REFERENCE_GENOME`: Path to reference FASTA file
- `MIN_BASE_QUALITY`: Minimum base quality (default: 20)

### GLnexus_Joint_Calling (Handler 15)
- `VCF_LIST`: File containing paths to input VCF or GVCF files (one per line)
- `OUTPUT_DIRECTORY`: Directory for joint VCF output
- `REFERENCE_GENOME`: Path to reference FASTA file
- `GLNEXUS_CONFIG`: DeepVariant, CombinedGVCF, or custom

## Email the authors or post on our Slack for questions!
- Slack: [sequencehandling.slack.com](https://join.slack.com/t/sequencehandling/shared_invite/enQtNzQxNTc3NDE2NDUwLTlhYmFkOTM1NWQ1YjBjOGY5MmFlMmQ5MDVlNmM4NThhZjEzNzdkZjg1YWFlYjA1NTNmMTgwMjQ2YjY1NGE1ZDc)
- Issues: [GitHub Issues](https://github.com/MorrellLab/sequence_handling/issues)
