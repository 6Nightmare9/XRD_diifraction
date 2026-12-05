#!/bin/sh
# Кросс-сборка нативного окна xrdtoolkit для Windows.
#
# Этот скрипт — ЕДИНСТВЕННЫЙ владелец финальной раскладки DLL: он кладёт в
# windows_build/ исполняемый файл, Qt5, ICU, C++ runtime и платформенный
# плагин, а затем проверяет, что каждый импортируемый символ действительно
# экспортируется поставляемой DLL. Упаковщики (tools/package_windows.py,
# tools/build_release.py) копируют эту раскладку целиком и ничего не
# дособирают сами.
#
# Компилятор. Окно собирается ТЕМ ЖЕ компилятором, что и поставляемый runtime:
# mingw-w64-x86_64-gcc из того же снимка MSYS2 (QT_WIN/bin/g++.exe). Иначе
# исполняемый файл импортирует символы, которых нет в поставляемой
# libstdc++-6.dll, и Windows падает с 0xC0000139 (Entry Point Not Found);
# Wine такой дефект маскирует, поэтому дополнительно выполняется статическая
# проверка таблиц импорта/экспорта (tools/check_pe_symbols.py).
#
# Компилятор MSYS2 — нативный Windows-бинарь, поэтому он запускается под Wine.
# Пути Linux он понимает напрямую (Wine отображает «/» в «Z:\\»).
#
# Что нужно:
#   * Qt5 для Windows в раскладке MSYS2: каталог с include/, lib/, bin/,
#     share/qt5/plugins/ — см. tools/fetch_qt5_windows.sh (он же кладёт
#     компилятор и default-manifest.o);
#   * wine — для запуска компилятора и moc;
#   * objdump: x86_64-w64-mingw32-objdump (Debian) или objdump из MSYS2.
#
# Запуск:
#   QT_WIN=/путь/к/root/mingw64 sh tools/build_qt_windows.sh
#
# Результат: windows_build/xrdtoolkit-qt.exe и windows_build/ с DLL
# (Qt5, зависимости, платформенный плагин platforms/qwindows.dll).
set -e

ROOT=$(cd "$(dirname "$0")/.." && pwd)
QT_WIN=${QT_WIN:-}
OUT="$ROOT/windows_build"

if [ -z "$QT_WIN" ] || [ ! -d "$QT_WIN/include" ]; then
  echo "Укажите QT_WIN — каталог Qt5 для Windows (с include/, lib/, bin/)."
  exit 2
fi

# --- компилятор ---------------------------------------------------------------
#
# CXX_MODE=msys2  — компилятор из снимка MSYS2 под Wine (правильный вариант);
# CXX_MODE=debian — кросс-компилятор Debian (только для отладки: runtime
#                   не совпадёт с поставляемым, проверка символов это покажет).
CXX_MODE=${CXX_MODE:-auto}
if [ "$CXX_MODE" = "auto" ]; then
  if [ -f "$QT_WIN/bin/g++.exe" ]; then
    CXX_MODE=msys2
  else
    CXX_MODE=debian
  fi
fi

WINE=${WINE:-wine}
if [ "$CXX_MODE" = "msys2" ]; then
  if ! command -v "$WINE" >/dev/null 2>&1; then
    echo "Не найден wine — компилятор MSYS2 без него не запустить."
    exit 2
  fi
  CXX_CMD="$WINE $QT_WIN/bin/g++.exe"
  MOC_CMD="$WINE $QT_WIN/bin/moc.exe"
  export WINEPATH="$QT_WIN/bin${WINEPATH:+;$WINEPATH}"
  export WINEDEBUG=${WINEDEBUG:--all}
  # Пустой WINEPREFIX Wine не принимает: переменную задаём, только если она
  # действительно задана снаружи.
  if [ -n "${WINEPREFIX:-}" ]; then
    export WINEPREFIX
  fi
else
  if command -v x86_64-w64-mingw32-g++-posix >/dev/null 2>&1; then
    CXX_CMD=x86_64-w64-mingw32-g++-posix
  else
    CXX_CMD=x86_64-w64-mingw32-g++
  fi
  MOC_CMD=${MOC:-moc}
  echo "ВНИМАНИЕ: сборка кросс-компилятором Debian. Окно импортирует символы"
  echo "своего libstdc++, которых может не быть в поставляемом runtime MSYS2."
fi

if [ "$CXX_MODE" = "debian" ] && ! command -v "$MOC_CMD" >/dev/null 2>&1; then
  echo "Не найден moc из Qt5 для Linux (Debian: qtbase5-dev)."
  exit 2
fi

if [ "${SKIP_COMPILE:-0}" != "1" ]; then
  rm -rf "$OUT"
fi
mkdir -p "$OUT/obj" "$OUT/platforms"

# --- 1. moc для заголовков с Q_OBJECT ----------------------------------------
MOC_SOURCES=""
for header in "$ROOT"/qt/src/*.hpp "$ROOT"/qt/src/panels/*.hpp; do
  if grep -q "Q_OBJECT" "$header"; then
    name=$(basename "$header" .hpp)
    case "$header" in
      */panels/*) name="panel_$name" ;;
    esac
    $MOC_CMD -DUNICODE -D_UNICODE -DQT_NO_DEBUG \
      -I"$QT_WIN/include" -I"$QT_WIN/include/QtCore" -I"$QT_WIN/include/QtGui" \
      -I"$QT_WIN/include/QtWidgets" -I"$QT_WIN/include/QtCharts" \
      -I"$ROOT/qt/src" -I"$ROOT/core/include" \
      "$header" -o "$OUT/obj/moc_$name.cpp"
    # moc из MSYS2 пишет CRLF; в репозитории действует правило LF, поэтому
    # сгенерированный файл сразу приводится к LF.
    sed -i 's/\r$//' "$OUT/obj/moc_$name.cpp"
    MOC_SOURCES="$MOC_SOURCES $OUT/obj/moc_$name.cpp"
    echo "moc: $name"
  fi
done

# --- 2. исходники -------------------------------------------------------------
SOURCES=""
for source in "$ROOT"/core/src/*.cpp; do
  case "$(basename "$source")" in
    main.cpp) continue ;;   # точка входа CLI, окну не нужна
  esac
  SOURCES="$SOURCES $source"
done
for source in "$ROOT"/qt/src/*.cpp "$ROOT"/qt/src/panels/*.cpp; do
  SOURCES="$SOURCES $source"
done

# --- 3. компиляция и компоновка ----------------------------------------------
INCLUDES="-I$QT_WIN/include -I$QT_WIN/include/QtCore -I$QT_WIN/include/QtGui \
  -I$QT_WIN/include/QtWidgets -I$QT_WIN/include/QtCharts \
  -I$ROOT/core/include -I$ROOT/qt/src"
DEFINES="-DUNICODE -D_UNICODE -DWIN32 -DQT_NO_DEBUG -DQT_WIDGETS_LIB -DQT_GUI_LIB \
  -DQT_CORE_LIB -DQT_CHARTS_LIB"
LIBS="-L$QT_WIN/lib -lQt5Charts -lQt5Widgets -lQt5Gui -lQt5Core \
  -lshell32 -lole32 -loleaut32 -luuid -lcomdlg32 -lshlwapi -limm32 -lwinmm \
  -lws2_32 -lgdi32 -luser32"

if [ "${SKIP_COMPILE:-0}" = "1" ] && [ -f "$OUT/xrdtoolkit-qt.exe" ]; then
  echo "Компиляция пропущена (SKIP_COMPILE=1), используется готовый $OUT/xrdtoolkit-qt.exe"
else
  echo "Компиляция и компоновка ($CXX_MODE)…"
  # shellcheck disable=SC2086
  $CXX_CMD -std=c++17 -O2 -mwindows $DEFINES $INCLUDES \
    $SOURCES $MOC_SOURCES \
    -o "$OUT/xrdtoolkit-qt.exe" $LIBS
fi

# --- 4. поставка: DLL Qt, зависимости, платформенный плагин -------------------
OBJDUMP=${OBJDUMP:-x86_64-w64-mingw32-objdump}
if ! command -v "$OBJDUMP" >/dev/null 2>&1; then
  OBJDUMP=objdump
fi

# Порядок поиска DLL: только MSYS2 (QT_WIN/bin) и каталог сборки. Каталоги
# компилятора Debian в поиск не входят: смешивать runtime нельзя.
RUNTIME_DIRS="$QT_WIN/bin $OUT"

# C++ runtime обязан прийти из MSYS2.
for runtime in libstdc++-6.dll libgcc_s_seh-1.dll libwinpthread-1.dll; do
  if [ ! -f "$QT_WIN/bin/$runtime" ]; then
    echo "НЕТ runtime MSYS2: $QT_WIN/bin/$runtime"
    echo "Распакуйте mingw-w64-x86_64-gcc-libs в тот же каталог mingw64."
    exit 3
  fi
done

find_dll() {
  name=$1
  for dir in $RUNTIME_DIRS; do
    if [ -f "$dir/$name" ]; then
      printf '%s\n' "$dir/$name"
      return 0
    fi
  done
  return 1
}

copy_dll() {
  path=$1
  [ -f "$path" ] || return 1
  base=$(basename "$path")
  [ -f "$OUT/$base" ] && return 0
  cp "$path" "$OUT/$base"
  echo "DLL: $base"
}

# обход зависимостей: файловая очередь, чтобы не зациклиться на пробелах
WORK=$(mktemp)
DONE=$(mktemp)
echo "$OUT/xrdtoolkit-qt.exe" > "$WORK"
while [ -s "$WORK" ]; do
  current=$(head -n 1 "$WORK")
  sed -i '1d' "$WORK"
  [ -z "$current" ] && continue
  if grep -qxF "$current" "$DONE" 2>/dev/null; then
    continue
  fi
  echo "$current" >> "$DONE"
  [ -f "$current" ] || continue
  if [ "${current##*.}" = "dll" ]; then
    copy_dll "$current" >/dev/null 2>&1 || true
  fi
  deps=$("$OBJDUMP" -p "$current" 2>/dev/null | awk '/DLL Name:/ {print $3}' || true)
  for dep in $deps; do
    case "$dep" in
      KERNEL32.dll|kernel32.dll|USER32.dll|user32.dll|GDI32.dll|gdi32.dll|SHELL32.dll|\
      shell32.dll|OLE32.dll|ole32.dll|OLEAUT32.dll|oleaut32.dll|ADVAPI32.dll|advapi32.dll|\
      COMDLG32.dll|comdlg32.dll|IMM32.dll|imm32.dll|WINMM.dll|winmm.dll|WS2_32.dll|ws2_32.dll|\
      UUID.dll|uuid.dll|SHLWAPI.dll|shlwapi.dll|msvcrt.dll|MSVCRT.dll|dwmapi.dll|DWMAPI.dll|\
      D3D11.dll|d3d11.dll|opengl32.dll|OPENGL32.dll|GLU32.dll|glu32.dll|DXGI.dll|dxgi.dll|\
      dcomp.dll|uxtheme.dll|UxTheme.dll|version.dll|VERSION.dll|userenv.dll|USERENV.dll|\
      dbghelp.dll|psapi.dll|MPR.dll|mpr.dll|NETAPI32.dll|netapi32.dll|RPCRT4.dll|rpcrt4.dll|\
      USP10.dll|usp10.dll|DWrite.dll|dwrite.dll|api-ms-win-*.dll) continue ;;
    esac
    if found=$(find_dll "$dep"); then
      echo "$found" >> "$WORK"
    else
      echo "НЕТ DLL: $dep (для $(basename "$current"))"
    fi
  done
done
rm -f "$WORK" "$DONE"

# Проверка: C++ runtime в поставке — ровно тот, что лежит в MSYS2.
for runtime in libstdc++-6.dll libgcc_s_seh-1.dll libwinpthread-1.dll; do
  if [ -f "$OUT/$runtime" ]; then
    if cmp -s "$OUT/$runtime" "$QT_WIN/bin/$runtime"; then
      echo "runtime MSYS2: $runtime"
    else
      echo "ОШИБКА: $runtime в поставке отличается от $QT_WIN/bin/$runtime"
      exit 3
    fi
  fi
done

# платформенный плагин
PLUGIN="$QT_WIN/share/qt5/plugins/platforms/qwindows.dll"
if [ -f "$PLUGIN" ]; then
  cp "$PLUGIN" "$OUT/platforms/qwindows.dll"
  echo "плагин: platforms/qwindows.dll"
else
  echo "НЕТ платформенного плагина: $PLUGIN"
  exit 3
fi

# --- 5. проверка символов импорта --------------------------------------------
#
# Каждый символ, который импортирует exe и каждая поставляемая DLL, обязан
# экспортироваться той DLL, из которой он импортируется. Проверка статическая:
# Wine отсутствующие символы не показывает, а Windows — падает.
echo
echo "== Проверка символов импорта =="
status=0
python3 "$ROOT/tools/check_pe_symbols.py" "$OUT" || status=$?
if [ "$status" -ne 0 ]; then
  echo "ОШИБКА: расхождение символов импорта и экспорта (код $status)." >&2
  echo "Поставка не собирается: Windows упадёт с 0xC0000139." >&2
  exit "$status"
fi

echo
echo "Готово: $OUT/xrdtoolkit-qt.exe"
ls -l "$OUT" | head -40
echo
echo "Проверка под Wine:"
echo "  xvfb-run -a wine $OUT/xrdtoolkit-qt.exe --self-test профиль.mdi --model модель.json"
