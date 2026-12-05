#!/bin/bash
# Проверка импорта всей коллекции структур: сколько файлов читает ядро.
#
#   sh tools/check_cifs.sh [путь-каталог-со-сборкой]
#
# По умолчанию используется каталог сборки core/build рядом с репозиторием.
set -u
ROOT=$(cd "$(dirname "$0")/.." && pwd)
BUILD=${1:-"$ROOT/core/build"}
BIN="$BUILD/xrd-core"
if [ ! -x "$BIN" ]; then
  BIN="$ROOT/build/core/xrd-core"
fi
if [ ! -x "$BIN" ]; then
  echo "не найден исполняемый файл ядра; соберите проект и повторите" >&2
  exit 2
fi
OUT=$(mktemp -d)
ok=0
bad=0
for f in "$ROOT"/data/cif/*.cif; do
  b=$(basename "$f" .cif)
  if "$BIN" cif --input "$f" --wavelength 1.54184 --phases-out "$OUT/$b.json" > "$OUT/$b.out" 2>&1; then
    ok=$((ok + 1))
  else
    bad=$((bad + 1))
    echo "НЕ РАЗОБРАН: $(basename "$f")"
    tail -3 "$OUT/$b.out"
  fi
done
rm -rf "$OUT"
echo "разобрано: $ok, не разобрано: $bad"
[ "$bad" -eq 0 ]
