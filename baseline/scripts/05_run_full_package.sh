#!/bin/sh
# Полный пакет xrdtoolkit на трёх демо-файлах (используется для замеров времени).
#
# Аргумент $1 — каталог для результатов (содержимое удаляется).
# Печатает в stdout время работы каждой стадии (секунды) и список файлов.
#
# Запускать из корня проекта:  sh baseline/scripts/05_run_full_package.sh <out-dir>

set -eu
PROJECT_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$PROJECT_ROOT"
. baseline/scripts/00_env.sh

OUT="${1:-baseline/.tmp_full_package}"
CONFIG="examples/config_example.json"
DATABASE="data/reference_db.csv"

rm -rf "$OUT"
mkdir -p "$OUT"

t0=$(date +%s.%N)

.venv/bin/xrd-preprocess \
    examples/data/demo_mix_70_30.xy \
    examples/data/demo_single_nacl.xy \
    examples/data/demo_mixed_amorphous.xy \
    --out "$OUT/pre" --config "$CONFIG" > "$OUT/1_preprocess.log" 2>&1
t1=$(date +%s.%N)

for SID in $(find "$OUT/pre" -mindepth 1 -maxdepth 1 -type d -exec basename {} \;); do
    .venv/bin/xrd-analyze "$OUT/pre" \
        --out "$OUT/an_identify" --config "$CONFIG" --database "$DATABASE" \
        --identify-only > "$OUT/2_analyze_identify.log" 2>&1
    break
done
t2=$(date +%s.%N)

for SID in $(find "$OUT/pre" -mindepth 1 -maxdepth 1 -type d -exec basename {} \;); do
    .venv/bin/xrd-refine "$OUT/pre" \
        --out "$OUT/refine" --config "$CONFIG" \
        --phases "$OUT/an_identify/$SID/candidates.json" > "$OUT/3_refine.log" 2>&1
done
t3=$(date +%s.%N)

for SID in $(find "$OUT/pre" -mindepth 1 -maxdepth 1 -type d -exec basename {} \;); do
    .venv/bin/xrd-analyze "$OUT/pre" \
        --out "$OUT/an_final" --config "$CONFIG" --database "$DATABASE" \
        --refinement "$OUT/refine" > "$OUT/4_analyze_final.log" 2>&1
done
t4=$(date +%s.%N)

awk -v a="$t0" -v b="$t1" -v c="$t2" -v d="$t3" -v e="$t4" 'BEGIN{
    printf "preprocess  %.3f\n", b-a;
    printf "identify    %.3f\n", c-b;
    printf "refine      %.3f\n", d-c;
    printf "analyze_final %.3f\n", e-d;
    printf "total       %.3f\n", e-a;
}'
