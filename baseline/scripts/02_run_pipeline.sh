#!/bin/sh
# Контрольные прогоны существующего Python-конвейера xrdtoolkit (этап 0 миграции).
#
# Для каждого демо-файла выполняется полный цикл:
#   1) xrd-preprocess                     -> pre/        (profile.csv, peaks.csv, preprocess.json, *.png)
#   2) xrd-analyze --identify-only        -> an_identify/ (candidates.json, phases.csv, analysis.json,
#                                                        matched_lines.csv, analysis.png)
#   3) xrd-refine --phases candidates.json-> refine/     (refinement.json, reflections.csv, fit.csv,
#                                                        iterations.csv, refinement*.png)
#   4) xrd-analyze --refinement refine/   -> an_final/   (analysis.json, phases.csv, matched_lines.csv,
#                                                        candidates.json, analysis.png)
#
# Результат: baseline/runs/<пример>/... и копия в baseline/artifacts/<пример>/...
# Логи консоли каждой команды: baseline/runs/<пример>/logs/<шаг>.log
#
# Запускать из корня проекта:  sh baseline/scripts/02_run_pipeline.sh

set -eu
PROJECT_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$PROJECT_ROOT"
. baseline/scripts/00_env.sh

CONFIG="examples/config_example.json"
DATABASE="data/reference_db.csv"
RUNS="baseline/runs"
ART="baseline/artifacts"

EXAMPLES="demo_mix_70_30 demo_single_nacl demo_mixed_amorphous"

rm -rf "$RUNS" "$ART"
mkdir -p "$RUNS" "$ART"

for NAME in $EXAMPLES; do
    SRC="examples/data/$NAME.xy"
    WORK="$RUNS/$NAME"
    mkdir -p "$WORK/logs"
    echo "=== $NAME ($SRC) ==="

    # 1) подготовка профиля
    .venv/bin/xrd-preprocess "$SRC" \
        --out "$WORK/pre" --config "$CONFIG" --plot \
        > "$WORK/logs/1_preprocess.log" 2>&1
    echo "  [1] xrd-preprocess      -> $WORK/pre"

    # образец получает имя от каталога результатов preprocess
    SID="$(find "$WORK/pre" -mindepth 1 -maxdepth 1 -type d | head -1 | xargs basename)"

    # 2) поиск фаз без количественного анализа
    .venv/bin/xrd-analyze "$WORK/pre" \
        --out "$WORK/an_identify" --config "$CONFIG" --database "$DATABASE" \
        --identify-only --plot \
        > "$WORK/logs/2_analyze_identify.log" 2>&1
    echo "  [2] xrd-analyze --identify-only -> $WORK/an_identify"

    # 3) полнопрофильное уточнение по модели из candidates.json
    .venv/bin/xrd-refine "$WORK/pre" \
        --out "$WORK/refine" --config "$CONFIG" \
        --phases "$WORK/an_identify/$SID/candidates.json" --plot \
        > "$WORK/logs/3_refine.log" 2>&1
    echo "  [3] xrd-refine          -> $WORK/refine"

    # 4) анализ с уточнением (количественный анализ + размер + микроискажения)
    .venv/bin/xrd-analyze "$WORK/pre" \
        --out "$WORK/an_final" --config "$CONFIG" --database "$DATABASE" \
        --refinement "$WORK/refine" --plot \
        > "$WORK/logs/4_analyze_final.log" 2>&1
    echo "  [4] xrd-analyze --refinement -> $WORK/an_final"

    # 5) копия полного набора результатов в baseline/artifacts/
    mkdir -p "$ART/$NAME"
    cp -R "$WORK/pre" "$WORK/an_identify" "$WORK/refine" "$WORK/an_final" "$WORK/logs" "$ART/$NAME/"
    echo "  -> скопировано в $ART/$NAME"
done

echo
echo "Готово. Дерево контрольных прогонов:"
find "$RUNS" -type f | sort | sed 's/^/  /'
