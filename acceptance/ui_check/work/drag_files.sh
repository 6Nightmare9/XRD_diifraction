#!/bin/bash
# Перетаскивание файлов из тестового помощника в окно xrdtoolkit.
# Запуск:
#   ./drag_files.sh <x_источника> <y_источника> <x_цели> <y_цели> <файл1> [файл2 ...]
#
# Помощник запускается заново на каждый перенос: после неудачного обмена
# данными X11 его состояние выбора «протухает», и следующий перенос
# не доходит до окна.
set -u
export DISPLAY=${DISPLAY:-:98}
ROOT=$(cd "$(dirname "$0")/../../.." && pwd)
APP_NAME="xrdtoolkit 2.0"

XS=$1; YS=$2; XT=$3; YT=$4; shift 4

# Старый помощник закрыть.
for id in $(xdotool search --name "dnd-source" 2>/dev/null); do kill "$id" 2>/dev/null; done
sleep 1

(nohup "$ROOT/acceptance/ui_check/work/dnd_source" "$@" > /tmp/dnd_run.log 2>&1 &)
sleep 2
HID=$(xdotool search --name "dnd-source" | tail -1)
xdotool windowmove "$HID" 1300 0
sleep 1

# Выбрать все файлы: клик по первому, ctrl+клик по остальным.
y=$YS
xdotool mousemove "$XS" "$y" click 1
sleep 0.4
for name in "$@"; do
  y=$((y + 17))
  xdotool keydown ctrl mousemove "$XS" "$y" click 1 keyup ctrl
  sleep 0.3
done

xdotool mousemove "$XS" "$YS"
sleep 0.4
xdotool mousedown 1
sleep 0.4
for i in $(seq 1 20); do
  x=$(python3 -c "print(int($XS+($XT-$XS)*$i/20))")
  y=$(python3 -c "print(int($YS+($YT-$YS)*$i/20))")
  xdotool mousemove "$x" "$y"
  sleep 0.03
done
sleep 0.6
xdotool mouseup 1
sleep 2
echo "перенос выполнен"