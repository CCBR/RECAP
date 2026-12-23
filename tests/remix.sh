#!/usr/bin/env bash
set -euo pipefail

repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
export TERM=dumb

printf 'chr1\t0\t10\t.\t0\t+\nchr1\t10\t20\t.\t0\t+\nchr1\t20\t30\t.\t0\t+\n' > treatment.bed
printf 'chr1\t30\t40\t.\t0\t-\nchr1\t40\t50\t.\t0\t-\n' > control.bed
cat treatment.bed control.bed | sort > expected.bed

check_remix() {
    local method=$1 treatment_count=$2 control_count=$3
    local output="$work/output $method"
    mkdir "$output"
    bash "$repo/RECAP_Re-Mix.sh" -i "$work" -t treatment.bed -c control.bed \
        -o "$output" -m "$method" -b 2 --seed 20241211

    local bootstrap treatment control
    for bootstrap in 1 2; do
        treatment="$output/re-mix/treatment.bootstrap_$bootstrap.bed"
        control="$output/re-mix/control.bootstrap_$bootstrap.bed"
        test "$(wc -l < "$treatment")" -eq "$treatment_count"
        test "$(wc -l < "$control")" -eq "$control_count"
        cat "$treatment" "$control" | sort | diff -u expected.bed -
        test ! -e "$output/re-mix/treatment.bootstrap_$bootstrap.tmp"
    done
}

check_remix unequal 3 2
check_remix equal 2 3

mkdir blocked
touch blocked/re-mix
if PATH="$repo:$PATH" bash "$repo/RECAP_MACS.sh" -i "$work" -t treatment.bed -c control.bed \
    -o "$work/blocked" -b 1 -e 31 --seed 20241211; then
    echo "Expected RECAP_MACS.sh to fail when the remix directory cannot be created" >&2
    exit 1
fi
test ! -e blocked/MACS_original
