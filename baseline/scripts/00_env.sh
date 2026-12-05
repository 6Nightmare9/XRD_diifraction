#!/bin/sh
# Общие настройки окружения для контрольных прогонов xrdtoolkit (этап 0 миграции).
#
# ВАЖНО (сбой окружения, зафиксированный в baseline/BASELINE.md):
# venv собран как "include-system-site-packages = false", но в
# .venv/lib/python3.11/site-packages/sandbox.pth прописаны ДВА пути:
#     /usr/lib/python3/dist-packages            <- numpy 1.24.2 (Debian)
#     /usr/local/lib/python3.11/dist-packages   <- numpy 2.4.6 + scipy 1.17.1
# Пути подставляются в sys.path именно в таком порядке, поэтому numpy 1.24.2
# перекрывает numpy 2.4.6, а scipy 1.17.1 требует numpy >= 1.26.4 и падает с
#     ModuleNotFoundError: No module named 'numpy.exceptions'
# Обход без правки исходников: PYTHONPATH ставит /usr/local/... первым.
#
# Ничего вне baseline/ этот скрипт не меняет.

PROJECT_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
PY="$PROJECT_ROOT/.venv/bin/python"

# системные dist-packages с согласованной связкой numpy 2.4.6 / scipy 1.17.1
PYTHONPATH="/usr/local/lib/python3.11/dist-packages"
export PYTHONPATH

# детерминированная среда для повторов
export PYTHONHASHSEED=0
export MPLBACKEND=Agg

export PROJECT_ROOT PY
