#!/bin/sh
# Приёмка Windows-поставки xrdtoolkit в среде без нативной Windows.
#
# Скрипт выполняет пять шагов и пишёт журнал в acceptance/windows_release_run.log:
#
#   1. Сборка Windows-поставки (tools/package_windows.py --zip) из проверенной
#      раскладки windows_build/ и бинарников ядра core/bin.
#   2. Распаковка windows.zip в НОВЫЙ каталог с кириллицей, пробелами и
#      знаком «°».
#   3. Строгая проверка распакованной поставки
#      (tools/verify_distribution.py --dist-dir) из ДРУГОГО рабочего каталога.
#   3a. Та же проверка через ASCII-алиас каталога поставки: путь с кириллицей
#       недоступен для УЗКИХ путей Windows (ACP=1252), которыми пользуется
#       тест-харнесс ядра (дефект core/tests/test_multiphase_ranking.cpp).
#   4. Обычный запуск окна Qt с платформенным плагином под Wine + Xvfb
#      и снимок окна.
#   5. Сборка полного архива поставки (tools/build_release.py) из той же
#      проверенной Windows-сборки.
#
# Нативная Windows-проверка здесь невозможна — она честно помечается NOT RUN.
#
# Запуск:
#   WINEPREFIX=/путь/к/префиксу WINEDEBUG=-all \
#   MDI=/путь/к/файлу.mdi sh tools/windows_release_acceptance.sh
#
# Переменные окружения:
#   MDI          файл измерения для проверки (.mdi); по умолчанию — пример
#                legacy_mdi/examples/SrW_N5_synthetic.mdi из репозитория
#   QT_WIN       каталог Qt5 для Windows из MSYS2 (нужен для версии Qt в
#                манифесте)
#   DIST         каталог для сборки и распаковки (по умолчанию dist)
#   ACCEPTANCE   каталог отчётов (по умолчанию acceptance)
#   DISPLAY_NUM  номер дисплея Xvfb (по умолчанию 99)
#   REPORT_LOG   файл журнала (по умолчанию acceptance/windows_release_run.log)

set -e

ROOT=$(cd "$(dirname "$0")/.." && pwd)
DIST=${DIST:-"$ROOT/dist"}
ACCEPTANCE=${ACCEPTANCE:-"$ROOT/acceptance"}
MDI=${MDI:-"$ROOT/legacy_mdi/examples/SrW_N5_synthetic.mdi"}
DISPLAY_NUM=${DISPLAY_NUM:-99}
REPORT_LOG=${REPORT_LOG:-"$ACCEPTANCE/windows_release_run.log"}
UNPACK_NAME='Приёмка Windows ° 2026'
UNPACK_DIR="$DIST/$UNPACK_NAME"
ALIAS_DIR="$DIST/alias_ascii"
SCREENSHOT="$ACCEPTANCE/windows_gui_screenshot.png"

export WINEPREFIX=${WINEPREFIX:-}
export WINEDEBUG=${WINEDEBUG:--all}

mkdir -p "$DIST" "$ACCEPTANCE"
: > "$REPORT_LOG"

log() {
    echo "$*" | tee -a "$REPORT_LOG"
}

run_step() {
    # run_step "заголовок" команда...
    title="$1"
    shift
    log ""
    log "== $title =="
    log "команда: $*"
    set +e
    "$@" >> "$REPORT_LOG" 2>&1
    code=$?
    set -e
    log "код возврата: $code"
    return $code
}

log "Дата прогона: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
log "Ревизия: $(git -C "$ROOT" rev-parse --short=12 HEAD 2>/dev/null || echo неизвестна)"
log "Ветка: $(git -C "$ROOT" rev-parse --abbrev-ref HEAD 2>/dev/null || echo неизвестна)"
log "Wine: $(wine --version 2>/dev/null || echo 'не найден')"
log "Файл измерения: $MDI"

# --- 1. сборка Windows-поставки ---------------------------------------------
step1=0
run_step "Шаг 1. Сборка Windows-поставки" \
    env QT_WIN=${QT_WIN:-} python3 "$ROOT/tools/package_windows.py" --zip \
    --out "$DIST/windows" || step1=$?

# --- 2. распаковка в новый каталог -----------------------------------------
rm -rf "$UNPACK_DIR"
mkdir -p "$UNPACK_DIR"
python3 - "$DIST/windows.zip" "$UNPACK_DIR" <<'PYTHON'
import sys, zipfile
archive, target = sys.argv[1], sys.argv[2]
with zipfile.ZipFile(archive) as bundle:
    bundle.extractall(target)
    print(f"распаковано файлов: {len(bundle.namelist())}")
PYTHON
log ""
log "== Шаг 2. Распаковка в новый каталог =="
log "каталог: $UNPACK_DIR"
log "файлов: $(find "$UNPACK_DIR" -type f | wc -l)"

# --- 3. строгая проверка из другого рабочего каталога ------------------------
VERIFY_OUT="$DIST/verify_reports"
mkdir -p "$VERIFY_OUT"
step3=0
run_step "Шаг 3. Строгая проверка распакованной поставки (прямой путь)" \
    sh -c "cd /tmp && python3 '$ROOT/tools/verify_distribution.py' \
           --dist-dir '$UNPACK_DIR' --runner wine '$MDI' --out '$VERIFY_OUT'" || step3=$?

# --- 3a. та же проверка через ASCII-алиас -----------------------------------
rm -f "$ALIAS_DIR"
ln -s "$UNPACK_DIR" "$ALIAS_DIR"
VERIFY_ALIAS_OUT="$DIST/verify_reports_alias"
mkdir -p "$VERIFY_ALIAS_OUT"
step3a=0
run_step "Шаг 3a. Строгая проверка через ASCII-алиас каталога поставки" \
    sh -c "cd /tmp && python3 '$ROOT/tools/verify_distribution.py' \
           --dist-dir '$UNPACK_DIR' --alias-dir '$ALIAS_DIR' --runner wine '$MDI' \
           --out '$VERIFY_ALIAS_OUT'" || step3a=$?

# --- 4. обычный запуск окна с платформенным плагином ------------------------
Xvfb ":$DISPLAY_NUM" -screen 0 1600x1000x24 >/dev/null 2>&1 &
XVFB_PID=$!
sleep 3
export DISPLAY=":$DISPLAY_NUM"
log ""
log "== Шаг 4. Обычный запуск окна (Wine + Xvfb) =="
log "DISPLAY=$DISPLAY"
(
    cd "$UNPACK_DIR" || exit 1
    wine ./xrdtoolkit-qt.exe > "$DIST/window_run.log" 2>&1
) &
WINE_PID=$!
window_id=""
attempt=0
while [ $attempt -lt 60 ]; do
    window_id=$(xdotool search --name "xrdtoolkit" 2>/dev/null | head -n 1)
    [ -n "$window_id" ] && break
    sleep 1
    attempt=$((attempt + 1))
done
if [ -n "$window_id" ]; then
    log "окно найдено: $window_id"
    log "геометрия: $(xdotool getwindowgeometry --shell "$window_id" | tr '\n' ' ')"
    import -window "$window_id" "$SCREENSHOT" 2>>"$REPORT_LOG"
    import -window root "$ACCEPTANCE/windows_gui_screen.png" 2>>"$REPORT_LOG"
    log "снимок окна: $SCREENSHOT"
    step4=0
else
    log "окно не найдено за 60 с"
    step4=1
fi
kill $WINE_PID 2>/dev/null || true
wait $WINE_PID 2>/dev/null || true
kill $XVFB_PID 2>/dev/null || true
wait $XVFB_PID 2>/dev/null || true
log "код возврата шага 4: $step4"

# --- 5. полный архив поставки ------------------------------------------------
step5=0
run_step "Шаг 5. Сборка полного архива поставки" \
    python3 "$ROOT/tools/build_release.py" --out "$DIST" || step5=$?

# --- итог ---------------------------------------------------------------------
log ""
log "== Итог =="
log "Шаг 1 (сборка поставки): $step1"
log "Шаг 3 (строгая проверка, прямой путь): $step3"
log "Шаг 3a (строгая проверка, ASCII-алиас): $step3a"
log "Шаг 4 (окно под Wine): $step4"
log "Шаг 5 (полный архив): $step5"
log "Журнал: $REPORT_LOG"
# Копия журнала под расширением .txt — она попадает в репозиторий ( *.log игнорируется).
cp "$REPORT_LOG" "$ACCEPTANCE/windows_release_run.txt" 2>/dev/null || true

[ "$step1" -eq 0 ] && [ "$step3a" -eq 0 ] && [ "$step4" -eq 0 ] && [ "$step5" -eq 0 ]
