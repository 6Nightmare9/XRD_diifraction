#!/bin/sh
# Сборка исполняемых файлов вычислительного ядра и нативного окна.
#
#   sh tools/build_core_binaries.sh
#
# Linux  — обычная сборка CMake (нужен cmake и компилятор C++17).
#         Нативное окно на Qt5 собирается, если установлены Qt5 Widgets
#         и Qt5 Charts (apt-get install -y qtbase5-dev libqt5charts5-dev).
# Windows — кросс-сборка ядра через mingw-w64 (нужен g++-mingw-w64-x86-64);
#         если компилятора нет, этот шаг пропускается с предупреждением.
#         Окно на Qt5 под Windows здесь не собирается: нужны Qt5-сборки mingw.
#
# Готовые файлы кладутся в core/bin/ и qt/bin/ и попадают в архив поставки.
set -e

ROOT=$(cd "$(dirname "$0")/.." && pwd)
CORE="$ROOT/core"
QT="$ROOT/qt"
BIN="$CORE/bin"
mkdir -p "$BIN"

# --- проверка правил окончаний строк ---------------------------------------
#
# Windows-лаунчеры (.bat) обязаны храниться в формате CRLF. Нарушение
# останавливает сборку с ненулевым кодом возврата и диагностическим
# сообщением. Без python3 проверка пропускается.
if command -v python3 >/dev/null 2>&1; then
  echo "== Проверка окончаний строк =="
  python3 "$ROOT/tools/check_line_endings.py" --root "$ROOT"
else
  echo "python3 не найден — проверка окончаний строк пропущена."
fi

echo "== Сборка для Linux =="
cmake -S "$CORE" -B "$CORE/build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON >/dev/null
cmake --build "$CORE/build" -j "$(nproc 2>/dev/null || echo 2)"

# Тесты ядра запускаются до копирования файлов в core/bin: неисправный
# бинарник в поставку не попадает.
echo "== Тесты ядра =="
if command -v ctest >/dev/null 2>&1; then
  ctest --test-dir "$CORE/build" --output-on-failure
else
  echo "ctest не найден — тесты ядра не запускались."
fi

cp "$CORE/build/xrd-core" "$BIN/xrd-core"
cp "$CORE/build/xrdcore_tests" "$BIN/xrdcore_tests"
echo "Linux: $BIN/xrd-core"

# --- нативное окно на Qt5 ---
QT_BUILD="$ROOT/build"
if [ -d /usr/lib/x86_64-linux-gnu/cmake/Qt5Widgets ] || [ -d /usr/lib64/cmake/Qt5Widgets ] || [ -d /usr/lib/cmake/Qt5Widgets ]; then
  echo "== Сборка нативного окна на Qt5 =="
  cmake -S "$ROOT" -B "$QT_BUILD" -DCMAKE_BUILD_TYPE=Release >/dev/null
  cmake --build "$QT_BUILD" -j "$(nproc 2>/dev/null || echo 2)"
  mkdir -p "$QT/bin"
  cp "$QT_BUILD/qt/xrdtoolkit-qt" "$QT/bin/xrdtoolkit-qt"
  echo "Окно: $QT/bin/xrdtoolkit-qt"
else
  echo "Qt5 Widgets не найдены — нативное окно не собирается."
  echo "Установите пакеты qtbase5-dev и libqt5charts5-dev и запустите скрипт снова."
fi

# --- Сборка для Windows ------------------------------------------------------
#
# Собирается штатная цель CMake xrd-core с core/src/main.cpp: точка входа
# читает аргументы командной строки через GetCommandLineW и CommandLineToArgvW
# (xrd::utf8Arguments), поэтому пути с кириллицей и знаком «°» работают.
# Временный файл с собственным main() больше не используется: он терял
# Unicode-аргументы и был причиной дефекта поставки.
#
# Тесты Windows собираются той же целью: список обязательных ресурсов
# (core/tests/testdata.txt) копируется рядом с xrdcore_tests.exe, поэтому
# тесты не зависят от дерева исходников и переменной XRD_SOURCE_DIR.
MINGW_CXX=${MINGW_CXX_COMPILER:-x86_64-w64-mingw32-g++-posix}
if command -v "$MINGW_CXX" >/dev/null 2>&1; then
  echo "== Сборка для Windows (CMake + mingw-w64) =="
  export MINGW_CXX_COMPILER="$MINGW_CXX"
  cmake -S "$CORE" -B "$CORE/build-windows" \
    -DCMAKE_TOOLCHAIN_FILE="$ROOT/cmake/toolchains/mingw-w64-x86_64.cmake" \
    -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON >/dev/null
  cmake --build "$CORE/build-windows" -j "$(nproc 2>/dev/null || echo 2)"
  cp "$CORE/build-windows/xrd-core.exe" "$BIN/xrd-core.exe"
  cp "$CORE/build-windows/xrdcore_tests.exe" "$BIN/xrdcore_tests.exe"
  echo "Windows: $BIN/xrd-core.exe"
  echo "Windows: $BIN/xrdcore_tests.exe"
  echo "Ресурсы тестов: $CORE/build-windows/testdata"
else
  echo "mingw-w64 не найден — сборка для Windows пропущена."
  echo "Установите пакет g++-mingw-w64-x86-64 и запустите скрипт снова."
fi

ls -l "$BIN"
