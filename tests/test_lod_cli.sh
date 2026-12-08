#!/usr/bin/env bash
set -eu

ibdmix=$1
gt_lods=$2
input=$(mktemp)
trap 'rm -f "$input"' EXIT
printf 'chrom\tpos\tref\talt\tarchaic\taa\tab\tbb\n' > "$input"
for position in 10 20; do
    printf '1\t%s\tA\tG\t1\t0\t1\t2\n' "$position" >> "$input"
done

# At p=0.5 an archaic heterozygote contributes zero conditional LOD
# for every modern genotype. The published score is positive for all three.
set -o pipefail
"$gt_lods" -g "$input" --include-zeros |
    awk 'NR>1 && ($7!=0 || $8!=0 || $9!=0) {bad=1} END{exit (bad || NR!=3)}'
"$gt_lods" -g "$input" --legacy-lods |
    awk 'NR>1 && ($7<0.29251 || $7>0.29252 || $8!=$7 || $9!=$7) {bad=1}
         END{exit (bad || NR!=3)}'

"$ibdmix" -g "$input" -d 0.5 | awk 'END{exit (NR!=1)}'
"$ibdmix" -g "$input" -d 0.5 --legacy-lods |
    awk 'NR>1 && ($3!=10 || $5<0.58502 || $5>0.58504) {bad=1}
         END{exit (bad || NR!=4)}'
