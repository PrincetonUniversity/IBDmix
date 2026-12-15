#!/bin/bash

set -euo pipefail

test_type=$1

if [[ -n "${IBDMIX_BIN_DIR:-}" ]]; then
    # test executables from another location, e.g. installed from a wheel
    ibdmix="$IBDMIX_BIN_DIR/ibdmix"
    generate_gt="$IBDMIX_BIN_DIR/generate_gt"
else
    ibdmix="build/src/ibdmix"
    generate_gt="build/src/generate_gt"
    # to work for local tests use `ibdmix` and `generate_gt`
    # executables in IBDmix/build/src folder following README
    if [[ ! -f $ibdmix ]]; then
        ibdmix="../../../build/src/ibdmix"
        generate_gt="../../../build/src/generate_gt"
    fi
fi

echo "starting $test_type"

url_base="https://zenodo.org/records/15127123/files"

# Each test data file is downloaded once and read from disk, rather than
# streamed from Zenodo every time it is used. If IBDMIX_DATA_DIR is set, files
# are kept there between runs (e.g. a CI cache); otherwise a temporary
# directory is used and removed on exit.
if [[ -n "${IBDMIX_DATA_DIR:-}" ]]; then
    data_dir=$IBDMIX_DATA_DIR
    mkdir -p "$data_dir"
else
    data_dir=$(mktemp -d)
    trap 'rm -rf "$data_dir"' EXIT
fi

# get <url>: download the file if not already present; print its local path.
# A failed download exits non-zero, which aborts the script. Downloads go to a
# .part file first, so an interrupted download never looks complete.
get() {
    local url=$1
    local f="$data_dir/$(basename "$url")"
    if [[ ! -f $f ]]; then
        curl -fsSL --retry 5 --retry-all-errors -o "$f.part" "$url" \
            && mv "$f.part" "$f" \
            || { rm -f "$f.part"; return 1; }
    fi
    echo "$f"
}

read_result() {
    local result_gz=$1
    gzip -dc "$result_gz"
}

run_genotype() {
    local archaic_vcf_gz=$1 modern_vcf_gz=$2
    $generate_gt \
        -a <(gzip -dc "$archaic_vcf_gz") \
        -m <(gzip -dc "$modern_vcf_gz") \
        -o -
}

run_genotype_long() {
    local archaic_vcf_gz=$1 modern_vcf_gz=$2
    $generate_gt \
        --archaic <(gzip -dc "$archaic_vcf_gz") \
        --modern <(gzip -dc "$modern_vcf_gz") \
        --output -
}

run_ibd_pop() {
    local genotype_gz=$1 samples=$2 mask_bed=$3
    $ibdmix \
        -g <(gzip -dc "$genotype_gz") \
        -s "$samples" \
        -r "$mask_bed" \
        -d 3.0 \
        -m 1 \
        -a 0.01 \
        -e 0.002 \
        -c 2 \
        -o >( tail -n +2 )
    # the tail removes the header, which was absent in reference for these
}

run_ibd_pop_long() {
    local genotype_gz=$1 samples=$2 mask_bed=$3
    $ibdmix \
        --genotype <(gzip -dc "$genotype_gz") \
        --sample "$samples" \
        --mask "$mask_bed" \
        --LOD-threshold 3.0 \
        --minor-allele-count-threshold 1 \
        --archaic-error 0.01 \
        --modern-error-max 0.002 \
        --modern-error-proportion 2 \
        --output >( tail -n +2 )
    # the tail removes the header, which was absent in reference for these
}

run_ibd_all_mask() {
    local genotype_gz=$1 mask_bed=$2
    $ibdmix \
        -g <(gzip -dc "$genotype_gz") \
        -r "$mask_bed" \
        --output >( tail -n +2 )
    # the tail removes the header, which was absent in reference for these
}

run_ibd_all_no_mask() {
    local genotype_gz=$1
    $ibdmix \
        -g <(gzip -dc "$genotype_gz") \
        --output >( tail -n +2 )
    # the tail removes the header, which was absent in reference for these
}

run_ibd_extra() {
    local genotype_gz=$1 extra_args=$2
    $ibdmix \
        -g <(gzip -dc "$genotype_gz") \
        -s "$gwd_samples" \
        $extra_args \
        --output >( cat )
}

run_ibd_extra_mask() {
    local genotype_gz=$1 extra_args=$2 mask_bed=$3
    $ibdmix \
        -g <(gzip -dc "$genotype_gz") \
        -s "$gwd_samples" \
        $extra_args \
        -r "$mask_bed" \
        --output >( cat )
}

if [[ $test_type == "gen_20" ]]; then
    resultfile=$(get "$url_base/cell_data_outputs_genotype_altai_1kg_20.gz")
    mod=$(get "$url_base/cell_data_mod_chr20.vcf.gz")
    arch=$(get "$url_base/cell_data_altai_chr20.vcf.gz")

    cmp \
        <(read_result $resultfile) \
        <(run_genotype $arch $mod)

elif [[ $test_type == "populations" ]]; then
    for pop in ACB ASW BEB CDX CEU CHB CHS CLM ESN FIN GBR GIH GWD \
        IBS ITU JPT KHV LWK MSL MXL PEL PJL PUR STU TSI YRI ; do
        echo $pop
        resultfile=$(get "$url_base/cell_data_outputs_ibd_raw_altai_1kg_${pop}_20.gz")

        genotype=$(get "$url_base/cell_data_outputs_genotype_altai_1kg_20.gz")
        sample=$(get "$url_base/cell_data_samples_${pop}.txt")
        mask=$(get "$url_base/cell_data_masks_chr20.bed")

        cmp \
            <(read_result "$resultfile") \
            <(run_ibd_pop $genotype $sample $mask)
    done
    # one more for the long args
    cmp \
        <(read_result "$resultfile") \
        <(run_ibd_pop_long $genotype $sample $mask)

elif [[ $test_type == "all_mask" ]]; then
    resultfile=$(get "$url_base/cell_data_outputs_ibd_raw_all_with_mask.gz")

    genotype=$(get "$url_base/cell_data_outputs_genotype_altai_1kg_20.gz")
    mask=$(get "$url_base/cell_data_masks_chr20.bed")

    cmp \
        <(read_result "$resultfile") \
        <(run_ibd_all_mask $genotype $mask)

elif [[ $test_type == "all_no_mask" ]]; then
    resultfile=$(get "$url_base/cell_data_outputs_ibd_raw_all_no_mask.gz")

    genotype=$(get "$url_base/cell_data_outputs_genotype_altai_1kg_20.gz")

    cmp \
        <(read_result "$resultfile") \
        <(run_ibd_all_no_mask $genotype)

elif [[ $test_type == "extra" ]]; then
    genotype=$(get "$url_base/cell_data_outputs_genotype_altai_1kg_20.gz")
    mask=$(get "$url_base/cell_data_masks_chr20.bed")
    gwd_samples=$(get "$url_base/cell_data_samples_GWD.txt")

    echo "with tab"
    resultfile=$(get "$url_base/terminal_tab_genotype.out.gz")
    mod=$(get "$url_base/terminal_tab_mod_chr22.vcf.gz")
    arch=$(get "$url_base/terminal_tab_AltNea_n10000.vcf.gz")
    cmp \
        <(read_result $resultfile) \
        <(run_genotype_long $arch $mod)

    echo "more stats"
    resultfile=$(get "$url_base/cell_data_outputs_ibd_raw_GWD_20_stats.gz")
    cmp \
        <(read_result "$resultfile") \
        <(run_ibd_extra $genotype "--more-stats")

    echo "inclusive end"
    resultfile=$(get "$url_base/cell_data_outputs_ibd_raw_GWD_20_inclusive.gz")
    cmp \
        <(read_result "$resultfile") \
        <(run_ibd_extra $genotype "--inclusive-end")

    echo "with snps"
    resultfile=$(get "$url_base/cell_data_outputs_ibd_raw_GWD_20_snps.gz")
    cmp \
        <(read_result "$resultfile") \
        <(run_ibd_extra $genotype "--write-snps")

    echo "with lods"
    resultfile=$(get "$url_base/cell_data_outputs_ibd_raw_GWD_20_lods.gz")
    cmp \
        <(read_result "$resultfile") \
        <(run_ibd_extra $genotype "--write-snps --write-lods")

    echo "short args"
    resultfile=$(get "$url_base/cell_data_outputs_ibd_raw_GWD_20_itw.gz")
    cmp \
        <(read_result "$resultfile") \
        <(run_ibd_extra $genotype "-itw")

    echo "short args mask"
    resultfile=$(get "$url_base/cell_data_outputs_ibd_raw_GWD_20_itw_mask.gz")
    cmp \
        <(read_result "$resultfile") \
        <(run_ibd_extra_mask $genotype "-itw" $mask)

    echo "short args mask string chroms"
    resultfile=$(get "$url_base/cell_data_outputs_ibd_raw_GWD_20_itw_mask.gz")
    cmp \
        <(read_result "$resultfile" | awk 'BEGIN {OFS="\t"} NR>1{$2 = "chr" $2} {print $0}' | head) \
        <($ibdmix \
            -g <(gzip -dc "$genotype" | awk  'BEGIN {OFS="\t"} NR>1{$1 = "chr" $1} {print $0}') \
            -s "$gwd_samples" \
            -itw \
            -r <(awk  'BEGIN {OFS="\t"} {$1 = "chr" $1 ; print $0}' "$mask") \
            --output >( head ) \
         )

else
    echo "Unknown test type $test_type"
    exit 1
fi

echo "passed $test_type"
