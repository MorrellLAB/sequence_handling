#!/bin/bash -l
#SBATCH --time=48:00:00
#SBATCH --ntasks=2
#SBATCH --mem=64g
#SBATCH --tmp=100g
#SBATCH --mail-type=ALL
#SBATCH --mail-user=pmorrell@umn.edu
#SBATCH -o %j.out
#SBATCH -e %j.err

# Merge a single called-variants VCF with per-chromosome all-sites VCFs for pixy.
# Produces one chromosome-level output VCF per contig found in either input set.

set -euo pipefail

# Load tools if available via modules
if command -v module >/dev/null 2>&1; then
    if ! command -v bcftools >/dev/null 2>&1; then
        module load bcftools/1.21 2>/dev/null || module load bcftools
    fi
    if ! command -v bgzip >/dev/null 2>&1; then
        module load htslib/1.16-gcc-8.2.0-x236tnl 2>/dev/null || module load htslib 2>/dev/null || true
    fi
fi

function usage() {
    cat <<'EOF'
Usage:
    merge_called_with_allsites_per_chrom.sh \
    --called-vcf CALLED_VCF_GZ \
    --allsites-dir ALLSITES_DIR \
    --output-dir OUT_DIR \
    [--allsites-prefix PIXY_ALLSITES_PREFIX] \
    [--output-prefix OUTPUT_PREFIX] \
    [--threads 2] \
    [--keep-temp] \
    [--skip-contigs] \
    [--no-skip-contigs]

Description:
    - Expects per-chromosome all-sites VCFs from generate_pixy_allsites_vcf.sh,
      named as: <allsites-prefix>.<chrom>.vcf.gz
        - Builds invariant sites from each all-sites chromosome VCF using bcftools (AC=0 or N_ALT=0)
    - Builds variant sites from the single called VCF per chromosome
    - Merges variant + invariant records per chromosome and writes compressed output

Notes:
    - Contigs/scaffolds present in only one input set are still emitted if they have records.
    - Default is to skip names starting with 'contig' or 'scaffold' (case-insensitive).
    - Use --no-skip-contigs to include contigs/scaffolds.
    - Requires: bcftools, bgzip, tabix
EOF
}

function require_cmd() {
    local cmd="$1"
    command -v "${cmd}" >/dev/null 2>&1 || {
        echo "[ERROR] Required command not found: ${cmd}" >&2
        exit 1
    }
}

function ensure_readable_file() {
    local path="$1"
    local label="$2"
    [[ -s "${path}" ]] || {
        echo "[ERROR] ${label} not found or empty: ${path}" >&2
        exit 1
    }
}

function index_vcf_if_needed() {
    local vcf_path="$1"
    local threads_arg="$2"
    if [[ -e "${vcf_path}.tbi" || -e "${vcf_path}.csi" ]]; then
        return 0
    fi
    bcftools index --threads "${threads_arg}" -t "${vcf_path}"
}

function vcf_has_records() {
    local vcf_path="$1"
    local count
    count=$(bcftools index -n "${vcf_path}" 2>/dev/null) || count=0
    [[ "${count}" -gt 0 ]]
}

function join_preview() {
    local file_path="$1"
    local n="${2:-5}"
    head -n "${n}" "${file_path}" | awk 'NR == 1 { printf "%s", $0; next } { printf ", %s", $0 } END { if (NR > 0) printf "\n" }'
}

function write_and_index_vcf() {
    local input_vcf="$1"
    local output_vcf="$2"
    local threads_arg="$3"
    bcftools view --threads "${threads_arg}" -Oz -o "${output_vcf}" "${input_vcf}"
    bcftools index --threads "${threads_arg}" -t "${output_vcf}"
}

function sort_vcf_compat() {
    local input_vcf="$1"
    local output_vcf="$2"
    local threads_arg="$3"

    # Older bcftools builds do not support --threads for sort.
    if bcftools sort --help 2>&1 | grep -q -- '--threads'; then
        bcftools sort --threads "${threads_arg}" -Oz -o "${output_vcf}" "${input_vcf}"
    else
        bcftools sort -Oz -o "${output_vcf}" "${input_vcf}"
    fi
}

called_vcf=""
allsites_dir=""
output_dir=""
allsites_prefix="pixy_allsites"
output_prefix="pixy_ready"
threads=2
keep_temp=0
skip_contigs=1

while [[ $# -gt 0 ]]; do
    case "$1" in
        --called-vcf) called_vcf="$2"; shift 2 ;;
        --allsites-dir) allsites_dir="$2"; shift 2 ;;
        --output-dir) output_dir="$2"; shift 2 ;;
        --allsites-prefix) allsites_prefix="$2"; shift 2 ;;
        --output-prefix) output_prefix="$2"; shift 2 ;;
        --threads) threads="$2"; shift 2 ;;
        --keep-temp) keep_temp=1; shift 1 ;;
        --skip-contigs) skip_contigs=1; shift 1 ;;
        --no-skip-contigs) skip_contigs=0; shift 1 ;;
        -h|--help) usage; exit 0 ;;
        *) echo "[ERROR] Unknown option: $1"; usage; exit 1 ;;
    esac
done

[[ -n "${called_vcf}" ]] || { echo "[ERROR] --called-vcf is required" >&2; exit 1; }
[[ -n "${allsites_dir}" ]] || { echo "[ERROR] --allsites-dir is required" >&2; exit 1; }
[[ -n "${output_dir}" ]] || { echo "[ERROR] --output-dir is required" >&2; exit 1; }

ensure_readable_file "${called_vcf}" "Called VCF"
[[ -d "${allsites_dir}" ]] || { echo "[ERROR] --allsites-dir is not a directory: ${allsites_dir}" >&2; exit 1; }
mkdir -p "${output_dir}"

require_cmd bcftools
require_cmd bgzip
require_cmd tabix

index_vcf_if_needed "${called_vcf}" "${threads}"

declare -A allsites_by_chrom
declare -A all_chroms

shopt -s nullglob
allsites_files=("${allsites_dir}/${allsites_prefix}."*.vcf.gz)
shopt -u nullglob

[[ ${#allsites_files[@]} -gt 0 ]] || {
    echo "[ERROR] No all-sites files found with pattern: ${allsites_dir}/${allsites_prefix}.*.vcf.gz" >&2
    exit 1
}

for file in "${allsites_files[@]}"; do
    base="$(basename "${file}")"
    chrom="${base#"${allsites_prefix}".}"
    chrom="${chrom%.vcf.gz}"

    if [[ "${chrom}" == "${base}" || -z "${chrom}" ]]; then
        echo "[WARN] Skipping unexpected filename: ${file}" >&2
        continue
    fi

    allsites_by_chrom["${chrom}"]="${file}"
    all_chroms["${chrom}"]=1
    index_vcf_if_needed "${file}" "${threads}"
done

while IFS=$'\t' read -r chrom _; do
    [[ -n "${chrom}" ]] || continue
    all_chroms["${chrom}"]=1
done < <(bcftools index -s "${called_vcf}")

[[ ${#all_chroms[@]} -gt 0 ]] || {
    echo "[ERROR] No contigs found in called VCF or all-sites inputs" >&2
    exit 1
}

tmp_root="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/pixy_merge_${SLURM_JOB_ID:-$$}"
mkdir -p "${tmp_root}"

if [[ "${keep_temp}" -ne 1 ]]; then
    trap 'rm -rf "${tmp_root}"' EXIT
fi

# Ensure headers are compatible for concat: same sample set and order.
# Canonicalization strips common sequencing suffixes (e.g., .fastq.gz, _R1, _001).
called_samples_sorted="${tmp_root}/called.samples.sorted.txt"
called_samples_ordered="${tmp_root}/called.samples.ordered.txt"
called_name_map="${tmp_root}/called.sample_name_map.tsv"
called_canonical_sorted="${tmp_root}/called.samples.canonical.sorted.txt"
called_ordered_canonical="${tmp_root}/called.samples.ordered.canonical.txt"
allsites_name_map="${tmp_root}/allsites.sample_name_map.tsv"
allsites_canonical_sorted="${tmp_root}/allsites.samples.canonical.sorted.txt"
called_only_samples="${tmp_root}/called_only.canonical.samples.txt"
allsites_only_samples="${tmp_root}/allsites_only.samples.txt"
duplicate_called_canonical_samples="${tmp_root}/called.duplicate_canonical_samples.txt"
duplicate_canonical_samples="${tmp_root}/allsites.duplicate_canonical_samples.txt"
allsites_subset_samples_file="${tmp_root}/allsites.samples.subset.txt"
sample_reheader_map="${tmp_root}/sample_reheader.map.txt"
called_to_allsites_missing="${tmp_root}/called_to_allsites_missing.txt"
rename_allsites_samples=0

bcftools query -l "${called_vcf}" > "${called_samples_ordered}"

awk 'BEGIN{OFS="\t"} {
    old=$0
    canon=$0
    gsub(/^[[:space:]]+|[[:space:]]+$/, "", canon)
    sub(/\.(fastq|fq)(\.gz)?$/, "", canon)
    sub(/([._-])*L[0-9][0-9][0-9]$/, "", canon)
    sub(/([._-])*R[12](_001)?$/, "", canon)
    sub(/([._-])*[12]$/, "", canon)
    sub(/[._-]+$/, "", canon)
    print old, canon
}' "${called_samples_ordered}" > "${called_name_map}"

cut -f2 "${called_name_map}" > "${called_ordered_canonical}"
sort -u "${called_ordered_canonical}" > "${called_canonical_sorted}"
sort -u "${called_samples_ordered}" > "${called_samples_sorted}"

cut -f2 "${called_name_map}" | sort | uniq -d > "${duplicate_called_canonical_samples}"
if [[ -s "${duplicate_called_canonical_samples}" ]]; then
    echo "[ERROR] Ambiguous called sample names after normalization." >&2
    echo "[ERROR] Duplicate canonical sample preview: $(join_preview "${duplicate_called_canonical_samples}" 5)" >&2
    exit 1
fi

bcftools query -l "${allsites_files[0]}" \
    | awk 'BEGIN{OFS="\t"} {
        old=$0
        canon=$0
        gsub(/^[[:space:]]+|[[:space:]]+$/, "", canon)
        sub(/\.(fastq|fq)(\.gz)?$/, "", canon)
        sub(/([._-])*L[0-9][0-9][0-9]$/, "", canon)
        sub(/([._-])*R[12](_001)?$/, "", canon)
        sub(/([._-])*[12]$/, "", canon)
        sub(/[._-]+$/, "", canon)
        print old, canon
    }' > "${allsites_name_map}"

cut -f2 "${allsites_name_map}" | sort | uniq -d > "${duplicate_canonical_samples}"
if [[ -s "${duplicate_canonical_samples}" ]]; then
    echo "[ERROR] Ambiguous all-sites sample names after normalization (_1.fastq.gz removal)." >&2
    echo "[ERROR] Duplicate canonical sample preview: $(join_preview "${duplicate_canonical_samples}" 5)" >&2
    exit 1
fi

cut -f2 "${allsites_name_map}" | sort -u > "${allsites_canonical_sorted}"

comm -23 "${called_canonical_sorted}" "${allsites_canonical_sorted}" > "${called_only_samples}"
comm -13 "${called_canonical_sorted}" "${allsites_canonical_sorted}" > "${allsites_only_samples}"

missing_count=$(wc -l < "${called_only_samples}")
extra_count=$(wc -l < "${allsites_only_samples}")

if [[ "${missing_count}" -gt 0 ]]; then
    echo "[ERROR] All-sites sample set is missing ${missing_count} sample(s) present in called VCF." >&2
    echo "[ERROR] Missing sample preview: $(join_preview "${called_only_samples}" 5)" >&2
    exit 1
fi

if [[ "${extra_count}" -gt 0 ]]; then
    echo "[WARN] All-sites VCF has ${extra_count} extra sample(s); subsetting all-sites to called sample list." >&2
    echo "[WARN] Extra sample preview: $(join_preview "${allsites_only_samples}" 5)" >&2
fi

# Build the exact all-sites sample order corresponding to called sample order.
awk -F '\t' 'NR==FNR { old_by_canon[$2]=$1; next }
    {
        canon=$1
        if (!(canon in old_by_canon)) {
            print canon > missing_path
            missing_any=1
            next
        }
        print old_by_canon[canon]
    }
    END { exit missing_any ? 1 : 0 }' \
    missing_path="${called_to_allsites_missing}" \
    "${allsites_name_map}" "${called_ordered_canonical}" > "${allsites_subset_samples_file}"

if [[ -s "${called_to_allsites_missing}" ]]; then
    echo "[ERROR] Internal sample mapping failure while building all-sites subset list." >&2
    echo "[ERROR] Missing canonical sample preview: $(join_preview "${called_to_allsites_missing}" 5)" >&2
    exit 1
fi

paste "${allsites_subset_samples_file}" "${called_samples_ordered}" > "${sample_reheader_map}"
if awk -F '\t' '$1 != $2 {diff=1} END {exit diff ? 0 : 1}' "${sample_reheader_map}"; then
    rename_allsites_samples=1
    echo "[WARN] Renaming all-sites sample IDs to match called VCF sample IDs before concat." >&2
fi

echo "[pixy-merge] Called VCF: ${called_vcf}"
echo "[pixy-merge] All-sites directory: ${allsites_dir}"
echo "[pixy-merge] Output directory: ${output_dir}"
echo "[pixy-merge] Chromosomes/contigs to process: ${#all_chroms[@]}"

processed=0
wrote=0
skipped=0

while IFS= read -r chrom; do
    [[ -n "${chrom}" ]] || continue
    if [[ "${skip_contigs}" -eq 1 ]] && [[ "${chrom,,}" == contig* || "${chrom,,}" == scaffold* ]]; then
        echo "[pixy-merge] Skipping contig/scaffold: ${chrom}"
        continue
    fi
    processed=$((processed + 1))

    chrom_tmp="${tmp_root}/${chrom}"
    mkdir -p "${chrom_tmp}"

    called_chr_vcf="${chrom_tmp}/called.${chrom}.vcf.gz"
    invariant_chr_vcf="${chrom_tmp}/invariant.${chrom}.vcf.gz"
    merged_unsorted_vcf="${chrom_tmp}/merged.unsorted.${chrom}.vcf.gz"
    output_vcf="${output_dir}/${output_prefix}.${chrom}.vcf.gz"

    has_called=0
    has_invariant=0

    bcftools view --threads "${threads}" -r "${chrom}" -Oz -o "${called_chr_vcf}" "${called_vcf}"
    tabix -f -p vcf "${called_chr_vcf}"
    if vcf_has_records "${called_chr_vcf}"; then
        has_called=1
    fi

    if [[ -n "${allsites_by_chrom[${chrom}]+x}" ]]; then
        allsites_chr_vcf="${allsites_by_chrom[${chrom}]}"
        # Keep invariant records only. AC/N_ALT are computed from GT when needed.
        bcftools view --threads "${threads}" \
            -r "${chrom}" \
            -S "${allsites_subset_samples_file}" \
            -i 'AC=0 || N_ALT=0' \
            -Oz -o "${invariant_chr_vcf}" \
            "${allsites_chr_vcf}"
        bcftools index --threads "${threads}" -f -t "${invariant_chr_vcf}"
        if [[ "${rename_allsites_samples}" -eq 1 ]]; then
            invariant_renamed_vcf="${chrom_tmp}/invariant.renamed.${chrom}.vcf.gz"
            bcftools reheader -s "${sample_reheader_map}" -o "${invariant_renamed_vcf}" "${invariant_chr_vcf}"
            mv -f "${invariant_renamed_vcf}" "${invariant_chr_vcf}"
            bcftools index --threads "${threads}" -f -t "${invariant_chr_vcf}"
        fi
        if vcf_has_records "${invariant_chr_vcf}"; then
            has_invariant=1
        fi
    fi

    if [[ "${has_called}" -eq 1 && "${has_invariant}" -eq 1 ]]; then
        bcftools concat --allow-overlaps -a -Oz \
            -o "${merged_unsorted_vcf}" \
            "${called_chr_vcf}" "${invariant_chr_vcf}"
        sort_vcf_compat "${merged_unsorted_vcf}" "${output_vcf}" "${threads}"
        bcftools index --threads "${threads}" -t "${output_vcf}"
        wrote=$((wrote + 1))
        echo "[pixy-merge] Wrote merged variant+invariant: ${output_vcf}"
    elif [[ "${has_called}" -eq 1 ]]; then
        write_and_index_vcf "${called_chr_vcf}" "${output_vcf}" "${threads}"
        wrote=$((wrote + 1))
        echo "[pixy-merge] Wrote variant-only (no all-sites contig): ${output_vcf}"
    elif [[ "${has_invariant}" -eq 1 ]]; then
        write_and_index_vcf "${invariant_chr_vcf}" "${output_vcf}" "${threads}"
        wrote=$((wrote + 1))
        echo "[pixy-merge] Wrote invariant-only (no called variants): ${output_vcf}"
    else
        skipped=$((skipped + 1))
        echo "[pixy-merge] Skipped ${chrom}: no records in called or invariant subsets"
    fi
done < <(printf '%s\n' "${!all_chroms[@]}" | sort)

echo "[pixy-merge] Done"
echo "[pixy-merge] Contigs processed: ${processed}"
echo "[pixy-merge] Output VCFs written: ${wrote}"
echo "[pixy-merge] Contigs skipped (no records): ${skipped}"
