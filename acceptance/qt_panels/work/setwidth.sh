#!/bin/bash
# setwidth.sh <value> <outprefix>
export DISPLAY=:99
W=$(xdotool search --name 'xrdtoolkit 2.0' | head -1)
xdotool windowfocus $W 2>/dev/null
xdotool mousemove 800 1137; sleep 0.3
xdotool click 1; sleep 0.4
for i in $(seq 1 10); do xdotool key --clearmodifiers BackSpace; done
sleep 0.2
xdotool type --clearmodifiers --delay 70 "$1"; sleep 0.3
xdotool key --clearmodifiers Return; sleep 1.2
import -window root "work/$2.png"
python3 -c "
from PIL import Image
im = Image.open('work/$2.png').crop((740,1112,1120,1152)).resize((380*4,40*4), Image.NEAREST)
im.save('work/${2}_zoom.png')"
