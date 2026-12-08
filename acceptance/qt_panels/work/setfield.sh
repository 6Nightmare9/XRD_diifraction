#!/bin/bash
# setfield.sh <x> <y> <text> [n_clicks]
export DISPLAY=:99
W=$(xdotool search --name 'xrdtoolkit 2.0' | head -1)
xdotool windowfocus $W 2>/dev/null
N=${4:-2}
for i in $(seq 1 $N); do
  xdotool mousemove "$1" "$2"; sleep 0.25
  xdotool click 1; sleep 0.25
done
sleep 0.4
xdotool key --clearmodifiers ctrl+a; sleep 0.3
xdotool type --clearmodifiers --delay 70 "$3"; sleep 0.4
