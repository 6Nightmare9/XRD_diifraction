#!/bin/bash
# Замеры отзывчивости графика (цель xrdtoolkit-qt-fps).
set -u
export DISPLAY=${DISPLAY:-:98}
ROOT=$(cd "$(dirname "$0")/../../.." && pwd)
OUT="$ROOT/acceptance/ui_check"
FPS="$ROOT/build/qt/xrdtoolkit-qt-fps"
PROFILE="$ROOT/data/measurements/SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi"

run() {
  name=$1; shift
  "$FPS" "$@" --size 1280x860 --steps 60 > "$OUT/${name}.txt" 2>&1
  echo "=== $name"
  grep -E "точек в профиле|время шага|fps_" "$OUT/${name}.txt"
}

run fps_4501_synthetic --points 4501
run fps_9001_synthetic --points 9001
run fps_9001_decimation --points 9001 --decimation
run fps_real_4501 --profile "$PROFILE"
echo "готово"