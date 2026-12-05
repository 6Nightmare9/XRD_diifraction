#!/bin/sh
# Архитектурные требования этапа 5: единый результат расчёта, защита от
# устаревших результатов, сохранение и восстановление проекта.
#
# Использование:
#   run_arch_contract.sh <xrd-core> <xrdtoolkit-qt-arch-contract>
#                         <профиль A> <профиль B> <фазы.json> <каталог>
#
# Сначала выполняется уточнение командной строкой (те же настройки, что и в
# окне: тот же фон полиномом степени 8, те же веса, уточнение ячейки, та же
# маска по диапазону 2θ), затем сверяются ЧИСЛЕННЫЕ массивы отчёта окна и
# отчёта командной строки.
set -e

CORE="$1"
CONTRACT="$2"
PROFILE_A="$3"
PROFILE_B="$4"
PHASES="$5"
OUT="$6"

if [ -z "$OUT" ]; then
    echo "нужен каталог для отчётов" >&2
    exit 2
fi
mkdir -p "$OUT"

"$CORE" refine --input "$PROFILE_A" --phases "$PHASES" \
    --out "$OUT/cli_refine.json" \
    --background-method polynomial --background-degree 8 --weights unit \
    --method le_bail --refine-cell --mask-from 20 --mask-to 60

"$CONTRACT" "$PROFILE_A" "$PROFILE_B" "$PHASES" "$OUT/cli_refine.json" "$OUT"
