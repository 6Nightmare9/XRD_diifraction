#!/bin/sh
# Снимок исходного дерева xrdtoolkit (этап 0 миграции на C++-ядро).
#
# Архив: baseline/snapshot/xrdtoolkit-python-baseline-<ISO-дата>.tar.gz
# Исключаются: .venv/ results/ out/ dist/ .pytest_cache/ __pycache__/ и сам каталог baseline/.
# Рядом пишется baseline/snapshot/SHA256SUMS.txt: SHA-256 архива, число файлов и размер.
#
# Запускать из корня проекта:  sh baseline/scripts/01_make_snapshot.sh

set -eu
PROJECT_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$PROJECT_ROOT"

DATE="$(date +%F)"
SNAP_DIR="baseline/snapshot"
ARCHIVE="$SNAP_DIR/xrdtoolkit-python-baseline-$DATE.tar.gz"

mkdir -p "$SNAP_DIR"

# --exclude='./каталог' — чтобы исключения работали именно от корня проекта.
tar \
    --exclude='./.venv' \
    --exclude='./results' \
    --exclude='./out' \
    --exclude='./dist' \
    --exclude='./.pytest_cache' \
    --exclude='__pycache__' \
    --exclude='./baseline' \
    -czf "$ARCHIVE" .

SHA="$(sha256sum "$ARCHIVE" | awk '{print $1}')"
FILES="$(tar -tzf "$ARCHIVE" | grep -v '/$' | wc -l | tr -d ' ')"
BYTES="$(stat -c %s "$ARCHIVE")"
TREE_FILES="$(find . -type f \
    -not -path './.venv/*' \
    -not -path './results/*' \
    -not -path './out/*' \
    -not -path './dist/*' \
    -not -path './.pytest_cache/*' \
    -not -path '*/__pycache__/*' \
    -not -path './baseline/*' | wc -l | tr -d ' ')"

{
    echo "# Снимок исходной версии xrdtoolkit (этап 0 миграции на C++-ядро)"
    echo "# Создано (UTC): $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "# Корень проекта: $PROJECT_ROOT"
    echo "# Архив: $(basename "$ARCHIVE")"
    echo "sha256  $SHA"
    echo "files  $FILES"
    echo "bytes  $BYTES"
    echo "tree_files  $TREE_FILES   # файлов в дереве с теми же исключениями"
    echo "# Исключено из архива: .venv/ results/ out/ dist/ .pytest_cache/ __pycache__/ baseline/"
} > "$SNAP_DIR/SHA256SUMS.txt"

# Пофайловый манифест ТОЛЬКО Python-части дерева.
# Он нужен как стабильная опора для сверки с C++-ядром: параллельный поток
# работы над core/ меняет дерево, а пакет xrdtoolkit/ и его данные — нет.
MANIFEST="$SNAP_DIR/PYTHON_BASELINE_SHA256SUMS.txt"
{
    echo "# Пофайловые SHA-256 Python-базовой линии xrdtoolkit"
    echo "# Создано (UTC): $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "# Включены: xrdtoolkit/ data/ examples/ tests/ tools/ docs/ README.md pyproject.toml requirements.txt"
    find xrdtoolkit data examples tests tools docs         -type f -not -path '*/__pycache__/*' -not -name '*.pyc' -print0     | sort -z | xargs -0 sha256sum
    sha256sum README.md pyproject.toml requirements.txt
} > "$MANIFEST"
MANIFEST_FILES="$(grep -vc '^#' "$MANIFEST")"

# Подстановка фактических значений в baseline/BASELINE.md, чтобы документ
# и архив всегда оставались согласованы.
if [ -f baseline/BASELINE.md ]; then
    sed -i         -e "s|ARCHIVE_SHA256|$SHA|g"         -e "s|ARCHIVE_FILES|$FILES|g"         -e "s|ARCHIVE_BYTES|$BYTES|g"         baseline/BASELINE.md
fi

echo "Архив:      $ARCHIVE"
echo "SHA-256:    $SHA"
echo "Файлов:     $FILES"
echo "Размер, Б:  $BYTES"
echo "Контрольная сумма записана в $SNAP_DIR/SHA256SUMS.txt"
echo "Пофайловый манифест Python-части: $MANIFEST ($MANIFEST_FILES файлов)"
