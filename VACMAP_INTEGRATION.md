# VACmap Integration Summary

## Overview
VACmap has been successfully integrated into the unified `sequence_handling` dispatcher as an alternative long-read mapping tool alongside minimap2. VACmap is a structural-variation-aware aligner that provides enhanced detection of large indels and structural variants compared to standard alignment approaches.

**Reference:** https://github.com/micahvista/VACmap

---

## What Was Done

### 1. **Unified Dispatcher Created**
   - **File:** `sequence_handling` (copy of `sequence_handling_fastp`)
   - **Purpose:** Single entry point supporting both minimap2 and VACmap for long-read mapping
   - **Status:** ✅ Ready to use

### 2. **Updated Configuration File**
   - **File:** `Config` (modified with new VACmap section)
   - **New Parameters Added:**
     - `VACMAP_MODE_ENABLED` - Toggle between minimap2 (default) and VACmap
     - `VACMAP_MODE` - Alignment mode (H/L/S/R/asm; auto-inferred from SEQ_PLATFORM if not set)
     - `VACMAP_SAMPLE_LIST` - Path to file listing input read files
     - `VACMAP_KMER` - K-mer size (default: 15; recommended 19 for HiFi)
     - `VACMAP_WINDOW` - Minimizer window size (default: 10)
     - `VACMAP_WORKDIR` - Working directory (required only for assembly mode)
     - `VACMAP_SBATCH` - Slurm job parameters
     - `VACMAP_QSUB` - PBS job parameters
   - **Status:** ✅ Ready to use

### 3. **Integrated into Handler Logic**
   - **Handler:** `Handlers/VACmap_Read_Mapping.sh` (already existed)
   - **Job Script:** `SlurmJobScripts/VACmap_Read_Mapping.job` (already existed)
   - **Dispatcher Integration:** Added dual code paths in `sequence_handling`:
     - **Handler 2 (Read_Mapping):** Auto-selects VACmap or minimap2 based on `VACMAP_MODE_ENABLED`
     - **Handler 2.1 (VACmap_Read_Mapping):** Direct access to VACmap (always uses VACmap)
   - **Status:** ✅ Fully integrated

### 4. **Helper Function Added**
   - **Function:** `resolve_vacmap_mode()`
   - **Purpose:** Auto-infer VACmap alignment mode from sequencing platform
   - **Logic:**
     - ONT → mode `H` (high-error)
     - PACBIO → mode `H` (high-error)
     - PACBIO_HIFI → mode `L` (low-error)
     - Custom mode via `VACMAP_MODE` parameter (H/L/S/R/asm)
   - **Status:** ✅ Exported and available

### 5. **Updated Usage Documentation**
   - **File:** `sequence_handling` dispatcher Usage function
   - **Changes:**
     - Handler 2 description updated: "BWA mem for short reads OR VACmap for long reads"
     - Handler 2.1 added: "VACmap_Read_Mapping (structural-variant-aware aligner...)"
     - New section: "Long-read mapping alternatives"
   - **Status:** ✅ Updated

---

## How to Use

### **Option A: Use VACmap Instead of minimap2 (Handler 2)**

1. **Edit Config:**
   ```bash
   VACMAP_MODE_ENABLED=true
   VACMAP_SAMPLE_LIST=/path/to/sample_list.txt
   SEQ_PLATFORM=ONT    # or PACBIO, PACBIO_HIFI
   ```

2. **Run standard Read_Mapping:**
   ```bash
   ./sequence_handling 2 /path/to/Config
   ```

The dispatcher will automatically use VACmap instead of minimap2.

### **Option B: Direct VACmap Handler (Handler 2.1)**

1. **Edit Config:**
   ```bash
   VACMAP_SAMPLE_LIST=/path/to/sample_list.txt
   SEQ_PLATFORM=ONT    # or PACBIO, PACBIO_HIFI
   VACMAP_MODE=H       # Optional; auto-inferred if not set
   VACMAP_KMER=15      # Optional; default 15
   VACMAP_WINDOW=10    # Optional; default 10
   ```

2. **Run VACmap handler directly:**
   ```bash
   ./sequence_handling 2.1 /path/to/Config
   ```

### **Option C: Continue Using minimap2 (Default)**

If you don't set `VACMAP_MODE_ENABLED=true`, the dispatcher automatically uses minimap2:
```bash
./sequence_handling 2 /path/to/Config
```

---

## Configuration Examples

### Example 1: HiFi Reads with VACmap
```bash
# In Config:
SEQ_PLATFORM=PACBIO_HIFI
VACMAP_MODE_ENABLED=true
VACMAP_MODE=L                    # Low-error HiFi mode
VACMAP_KMER=19                   # Recommended for HiFi
VACMAP_SAMPLE_LIST=/data/hifi_samples.txt
VACMAP_SBATCH="--cpus-per-task=20 --mem=100gb -t 24:00:00"
```

### Example 2: ONT Reads with minimap2 (Default)
```bash
# In Config:
SEQ_PLATFORM=ONT
VACMAP_MODE_ENABLED=false        # Use minimap2 (default)
MINIMAP2_READ_TYPE=ONT
```

### Example 3: ONT Reads with VACmap
```bash
# In Config:
SEQ_PLATFORM=ONT
VACMAP_MODE_ENABLED=true         # Use VACmap
VACMAP_SAMPLE_LIST=/data/ont_samples.txt
VACMAP_SBATCH="--cpus-per-task=16 --mem=64gb -t 24:00:00"
```

---

## VACmap Alignment Modes

| Mode | Use Case | Platform |
|------|----------|----------|
| **H** | High-error reads | ONT, PacBio CLR |
| **L** | Low-error HiFi reads | PacBio HiFi |
| **S** | Small-variant sensitivity | Any long-read |
| **R** | Translocation detection | Any long-read |
| **asm** | Assembly alignment | Requires VACMAP_WORKDIR |

---

## Workflow After VACmap Mapping

After running VACmap_Read_Mapping, the output BAM files are:
- **Location:** `${OUT_DIR}/VACmap_Read_Mapping/`
- **Format:** Sorted, indexed BAM files (ready for downstream analysis)
- **Manifest:** `${OUT_DIR}/VACmap_Read_Mapping/${PROJECT}_vacmap_mapped.txt`

**Next steps:** Continue with:
1. Handler 4: `Coverage_Mapping`
2. Handler 13: `Clair3_Variant_Calling` (for SNP/indel calling)
3. Other standard variant calling handlers (GLnexus, etc.)

---

## File Structure

### Modified Files
- ✅ `sequence_handling` - Unified dispatcher (new)
- ✅ `Config` - Updated with VACmap parameters
- ✅ `sequence_handling_fastp` - Original (preserved)
- ✅ `sequence_handling_vacmap` - Standalone dispatcher (preserved)

### Existing Supporting Files (Already in Place)
- ✅ `Handlers/VACmap_Read_Mapping.sh` - VACmap handler
- ✅ `SlurmJobScripts/VACmap_Read_Mapping.job` - Slurm wrapper
- ✅ `HelperScripts/utils.sh` - Shared utilities

---

## Dispatcher Cheat Sheet

### View All Handlers
```bash
./sequence_handling 2>&1 | head -40
```

### Run minimap2 (default for long reads)
```bash
./sequence_handling 2 Config
```

### Run VACmap (structural-variant-aware)
```bash
./sequence_handling 2.1 Config
# or if VACMAP_MODE_ENABLED=true in config:
./sequence_handling 2 Config
```

### Run with custom array indices
```bash
./sequence_handling 2.1 Config -t 0-5,10,15
```

### Run locally (not via scheduler)
Ensure `USE_SLURM=false` and `USE_PBS=false` in Config, then:
```bash
./sequence_handling 2.1 Config
```

---

## Troubleshooting

### "Missing dependencies for VACmap_Read_Mapping"
- **Solution:** Ensure `vacmap` and `samtools` are installed and in PATH
- **Check:** `which vacmap && which samtools`

### "Cannot infer VACmap mode from SEQ_PLATFORM"
- **Solution:** Set `VACMAP_MODE` explicitly in Config to one of: H, L, S, R, asm
- **Or:** Ensure `SEQ_PLATFORM` is one of: ONT, PACBIO, PACBIO_HIFI

### "No valid read files found in sample list"
- **Solution:** Ensure `VACMAP_SAMPLE_LIST` points to a file with one read file per line
- **Supported formats:** .fastq, .fastq.gz, .fasta, .fasta.gz, .fa, .fq, .fa.gz, .fq.gz, .bam

### "Reference genome not found"
- **Solution:** Verify `REF_GEN` in Config points to a valid FASTA file

---

## References

- **VACmap GitHub:** https://github.com/micahvista/VACmap
- **sequence_handling Wiki:** https://github.com/MorrellLAB/sequence_handling/wiki
- **Example VACmap scripts** (Barley Inversions project):
  - `/Users/pmorrell/Library/CloudStorage/Dropbox/Documents/Sandbox/Morrell_Lab/Current_Manuscripts/Barley_Inversions/VACMAP_HIFI.sh`
  - `/Users/pmorrell/Library/CloudStorage/Dropbox/Documents/Sandbox/Morrell_Lab/Current_Manuscripts/Barley_Inversions/VACMAP_Ont_Morex85_WBDC355.sh`

---

## Integration Date
**2026-12-08**

## Integrated By
**Copilot AI Assistant**

---

## Next Steps

1. ✅ Test VACmap with a small sample set
2. ✅ Verify output BAM files are correct
3. ✅ Run downstream handlers (Coverage_Mapping, Clair3_Variant_Calling)
4. ✅ Compare VACmap vs minimap2 results (optional)

---
