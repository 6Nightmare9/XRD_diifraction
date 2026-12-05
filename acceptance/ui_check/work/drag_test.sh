#!/bin/bash
# Контролируемый перенос файлов в окно: каждый прогон — с чистым окном.
#   drag_test.sh <x_ист> <y_ист> <x_цел> <y_цел> <файл1> [файл2 ...]
set -u
export DISPLAY=${DISPLAY:-:98}
ROOT=$(cd "$(dirname "$0")/../../.." && pwd)

XS=$1; YS=$2; XT=$3; YT=$4; shift 4

pkill -x dnd_source 2>/dev/null
"$ROOT/acceptance/ui_check/work/app.sh" start > /tmp/app_ui.log 2>&1
sleep 1
( cd "$ROOT" && nohup ./acceptance/ui_check/work/dnd_source "$@" > /tmp/dnd_run.log 2>&1 & )
sleep 2
HID=$(xdotool search --name "dnd-source" | tail -1)
xdotool windowmove "$HID" 1300 0
sleep 1

# Выбрать все файлы в списке: клик по первому, ctrl+клик по остальным.
y=$YS
xdotool mousemove "$XS" "$y" click 1
sleep 0.3
for name in "$@"; do
  y=$((y + 17))
  xdotool keydown ctrl mousemove "$XS" "$y" click 1 keyup ctrl
  sleep 0.3
done

xdotool mousemove "$XS" "$YS"
sleep 0.5
xdotool mousedown 1
sleep 0.5
for i in $(seq 1 16); do
  x=$(python3 -c "print(int($XS+($XT-$XS)*$i/16))")
  y=$(python3 -c "print(int($YS+($YT-$YS)*$i/16))")
  xdotool mousemove "$x" "$y"
  sleep 0.08
done
# Колебание над целью: источник успевает отправить цели XdndPosition.
for j in 1 2; do
  xdotool mousemove $((XT + 2)) $((YT + 2)); sleep 0.2
  xdotool mousemove $XT $YT; sleep 0.2
done
sleep 1.0
xdotool mouseup 1
sleep 3
echo "перенос завершён"
tail -3 /tmp/app_ui.log