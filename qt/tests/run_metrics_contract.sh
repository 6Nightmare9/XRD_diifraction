#!/bin/sh
# Согласованность метрик: отчёт окна против отчёта команды refine CLI.
#
# Использование:
#   run_metrics_contract.sh <xrd-core> <xrdtoolkit-qt-metrics-contract>
#                           <профиль> <фазы.json> <каталог для отчётов>
#
# Сначала выполняется уточнение командной строкой (те же настройки, что и в
# окне: тот же фон полиномом степени 8, те же веса, уточнение ячейки), затем
# сверяются остаток и метрики в отчёте окна и в отчёте командной строки.
set -e

CORE="$1"
CONTRACT="$2"
PROFILE="$3"
PHASES="$4"
OUT="$5"

if [ -z "$OUT" ]; then
    echo "нужен каталог для отчётов" >&2
    exit 2
fi
mkdir -p "$OUT"

"$CORE" refine --input "$PROFILE" --phases "$PHASES" --out "$OUT/cli_refine.json" \
    --background-method polynomial --background-degree 8 --weights unit \
    --method le_bail --refine-cell

"$CONTRACT" "$PROFILE" "$PHASES" "$OUT/cli_refine.json" "$OUT"
