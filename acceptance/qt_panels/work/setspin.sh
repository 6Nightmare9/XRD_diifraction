#!/bin/bash
# setspin.sh <x> <y> <value>  — x,y = точка сразу справа от текста поля
export DISPLAY=:99
W=$(xdotool search --name 'xrdtoolkit 2.0' | head -1)
xdotool windowfocus $W 2>/dev/null
xdotool mousemove "$1" "$2"; sleep 0.3
xdotool click 1; sleep 0.4
for i in $(seq 1 15); do xdotool key --clearmodifiers BackSpace; done
sleep 0.2
xdotool type --clearmodifiers --delay 70 "$3"; sleep 0.3
xdotool key --clearmodifiers Return; sleep 1
