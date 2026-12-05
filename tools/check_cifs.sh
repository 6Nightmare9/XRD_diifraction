#!/bin/bash
cd /workspace/wt_import
mkdir -p /tmp/ph
ok=0; bad=0
for f in data/cif/*.cif; do
  b=$(basename "$f" .cif)
  if ./core/build/xrd-core cif --input "$f" --wavelength 1.54184 --phases-out /tmp/ph/$b.json > /tmp/ph/$b.out 2>&1; then
    ok=$((ok+1))
  else
    bad=$((bad+1))
    echo "FAIL $f"
    tail -3 /tmp/ph/$b.out
  fi
done
echo "OK=$ok BAD=$bad"
