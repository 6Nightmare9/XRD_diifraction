#!/bin/bash
# grid.sh <src.png> <x0> <y0> <w> <h> <step> <out.png>
SRC=$1; X0=$2; Y0=$3; W=$4; H=$5; STEP=$6; OUT=$7
convert "$SRC" -crop ${W}x${H}+${X0}+${Y0} +repage -pointsize 22 -fill red -stroke none \
  -draw "rectangle 0,0 $((W-1)),$((H-1))" \
  $(for x in $(seq 0 $STEP $((W-1))); do echo -n "-draw line $x,0 $x,$((H-1)) -draw line $x,0 $x,26 -annotate +$((x+3))+$((H-1)) $((X0+x)) "; done) \
  $(for y in $(seq 0 $STEP $((H-1))); do echo -n "-draw line 0,$y $((W-1)),$y -draw line 0,$y 60,$y -annotate +3+$((y+20)) $((Y0+y)) "; done) \
  "$OUT"
