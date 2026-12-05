#!/usr/bin/env bash
#
# Сборка и запуск тестов вычислительного ядра XRD.
#
# Скрипт собирает проект в каталоге build/, запускает тесты и печатает сводку
# "N тестов, M провалов". При наличии провалов скрипт завершается с ненулевым
# кодом возврата.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CORE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
BUILD_DIR="${CORE_DIR}/build"
LOG_FILE="${BUILD_DIR}/test-output.log"

cd "${CORE_DIR}"

echo "=== Сборка xrdcore (${CORE_DIR}) ==="
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j

echo
echo "=== Запуск тестов ==="
set +e
"${BUILD_DIR}/xrdcore_tests" | tee "${LOG_FILE}"
TEST_STATUS="${PIPESTATUS[0]}"
set -e

SUMMARY="$(grep -E '[0-9]+ тестов, [0-9]+ провалов' "${LOG_FILE}" | tail -n 1 || true)"
if [ -n "${SUMMARY}" ]; then
    echo "Сводка: ${SUMMARY}"
fi

if [ "${TEST_STATUS}" -ne 0 ]; then
    echo "ТЕСТЫ НЕ ПРОЙДЕНЫ (код возврата ${TEST_STATUS})." >&2
    exit "${TEST_STATUS}"
fi

echo "Тесты пройдены."
exit 0
