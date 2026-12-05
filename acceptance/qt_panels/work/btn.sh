#!/bin/bash
export DISPLAY=:99
W=$(xdotool search --name 'xrdtoolkit 2.0' | head -1)
xdotool windowfocus $W 2>/dev/null
xdotool mousemove "$1" "$2"; sleep 0.3
xdotool click 1; sleep "${3:-1.5}"
