#!/bin/sh
# Загрузка и распаковка Qt5 для Windows (пакеты MSYS2) для кросс-сборки окна.
#
# Запуск:
#   sh tools/fetch_qt5_windows.sh /путь/к/Qt5Windows
#
# После этого:
#   QT_WIN=/путь/к/Qt5Windows/root/mingw64 sh tools/build_qt_windows.sh
#
# Внимание: список пакетов ниже — это одна строка в кавычках. Комментарии
# внутри неё недопустимы: символ «#» станет отдельным элементом списка, и
# цикл попытается скачать файл с именем «#».
set -e

TARGET=${1:-/workspace/qt_win}
MIRROR=${MIRROR:-https://mirror.msys2.org/mingw/mingw64}

# Пакеты runtime и Qt5.
RUNTIME_PACKAGES="
  mingw-w64-x86_64-qt5-base-5.15.19%2Bkde%2Br96-2-any.pkg.tar.zst
  mingw-w64-x86_64-qt5-charts-5.15.19-1-any.pkg.tar.zst
  mingw-w64-x86_64-gcc-libs-16.2.0-7-any.pkg.tar.zst
  mingw-w64-x86_64-libstdc%2B%2B-16.2.0-7-any.pkg.tar.zst
  mingw-w64-x86_64-libgcc-16.2.0-7-any.pkg.tar.zst
  mingw-w64-x86_64-libwinpthread-git-12.0.0.r747.g1a99f8514-1-any.pkg.tar.zst
  mingw-w64-x86_64-icu-78.3-4-any.pkg.tar.zst
  mingw-w64-x86_64-double-conversion-3.4.0-1-any.pkg.tar.zst
  mingw-w64-x86_64-zlib-1.4-2-any.pkg.tar.zst
  mingw-w64-x86_64-libpng-1.6.59-2-any.pkg.tar.zst
  mingw-w64-x86_64-pcre2-10.49-2-any.pkg.tar.zst
  mingw-w64-x86_64-freetype-2.15.0-1-any.pkg.tar.zst
  mingw-w64-x86_64-harfbuzz-15.2.0-1-any.pkg.tar.zst
  mingw-w64-x86_64-libjpeg-turbo-3.2.1-1-any.pkg.tar.zst
  mingw-w64-x86_64-brotli-1.2.1-1-any.pkg.tar.zst
  mingw-w64-x86_64-libwebp-1.6.0-1-any.pkg.tar.zst
  mingw-w64-x86_64-sqlite3-3.54.1-1-any.pkg.tar.zst
  mingw-w64-x86_64-dbus-1.16.4-1-any.pkg.tar.zst
  mingw-w64-x86_64-graphite2-1.3.15-1-any.pkg.tar.zst
  mingw-w64-x86_64-zstd-1.6.0-1-any.pkg.tar.zst
  mingw-w64-x86_64-md4c-0.6.0-1-any.pkg.tar.zst
  mingw-w64-x86_64-glib2-2.90.2-1-any.pkg.tar.zst
  mingw-w64-x86_64-libiconv-1.19.1-1-any.pkg.tar.zst
  mingw-w64-x86_64-libffi-3.8.2-1-any.pkg.tar.zst
  mingw-w64-x86_64-bzip2-1.0.8-4-any.pkg.tar.zst
  mingw-w64-x86_64-gettext-runtime-1.0-1-any.pkg.tar.zst
"

# Компилятор и его окружение — тот же снимок MSYS2, что и runtime.
# Окно Qt и CLI собираются именно этим компилятором: тогда exe, Qt5, ICU и
# runtime-библиотеки приходят из одного набора и расхождений символов нет.
# Версии crt/headers/winpthreads взяты одной ревизии r747 — той же, что у
# уже поставляемой libwinpthread-1.dll.
COMPILER_PACKAGES="
  mingw-w64-x86_64-gcc-16.2.0-7-any.pkg.tar.zst
  mingw-w64-x86_64-binutils-2.47-5-any.pkg.tar.zst
  mingw-w64-x86_64-crt-git-12.0.0.r747.g1a99f8514-1-any.pkg.tar.zst
  mingw-w64-x86_64-headers-git-12.0.0.r747.g1a99f8514-1-any.pkg.tar.zst
  mingw-w64-x86_64-winpthreads-git-12.0.0.r747.g1a99f8514-1-any.pkg.tar.zst
  mingw-w64-x86_64-gmp-6.3.0-2-any.pkg.tar.zst
  mingw-w64-x86_64-mpfr-4.2.2-3-any.pkg.tar.zst
  mingw-w64-x86_64-mpc-1.4.1-1-any.pkg.tar.zst
  mingw-w64-x86_64-isl-0.28-1-any.pkg.tar.zst
"

PACKAGES="$RUNTIME_PACKAGES $COMPILER_PACKAGES"

mkdir -p "$TARGET/pkgs" "$TARGET/root"
cd "$TARGET/pkgs"
for name in $PACKAGES; do
  file=$(python3 -c "import urllib.parse,sys; print(urllib.parse.unquote(sys.argv[1]))" "$name")
  if [ ! -s "$file" ] || ! bsdtar -tf "$file" >/dev/null 2>&1; then
    echo "загрузка $file"
    rm -f "$file"
    # -f: при ошибке HTTP curl возвращает ненулевой код и не оставляет
    # файл-пустышку, который потом молча ломает распаковку.
    curl -fsSL -m 900 -o "$file" "$MIRROR/$name"
  fi
  bsdtar -xf "$file" -C "$TARGET/root"
done

# Проверка, что компилятор и runtime действительно на месте.
for required in \
  "$TARGET/root/mingw64/bin/g++.exe" \
  "$TARGET/root/mingw64/bin/ld.exe" \
  "$TARGET/root/mingw64/bin/libstdc++-6.dll" \
  "$TARGET/root/mingw64/bin/Qt5Core.dll"
do
  if [ ! -f "$required" ]; then
    echo "ошибка: нет обязательного файла $required" >&2
    exit 1
  fi
done

# default-manifest.o: gcc 16 передаёт его компоновщику, но в пакетах MSYS2
# этой ревизии его нет. Собираем манифест приложения сами — тем же
# windres из binutils MSYS2, чтобы объект был совместим с компоновщиком.
MANIFEST_DIR="$TARGET/manifest"
if [ ! -f "$TARGET/root/mingw64/x86_64-w64-mingw32/lib/default-manifest.o" ]; then
  mkdir -p "$MANIFEST_DIR"
  cat > "$MANIFEST_DIR/xrdtoolkit.manifest" <<'MANIFEST_EOF'
<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<assembly xmlns="urn:schemas-microsoft-com:asm.v1" manifestVersion="1.0">
  <assemblyIdentity type="win32" name="xrdtoolkit" version="2.0.0.0" processorArchitecture="amd64"/>
  <description>xrdtoolkit</description>
  <dependency>
    <dependentAssembly>
      <assemblyIdentity type="win32" name="Microsoft.Windows.Common-Controls" version="6.0.0.0" processorArchitecture="*" publicKeyToken="6595b64144ccf1df" language="*"/>
    </dependentAssembly>
  </dependency>
</assembly>
MANIFEST_EOF
  printf '1 24 "xrdtoolkit.manifest"\n' > "$MANIFEST_DIR/default-manifest.rc"
  if command -v x86_64-w64-mingw32-windres >/dev/null 2>&1; then
    (cd "$MANIFEST_DIR" && x86_64-w64-mingw32-windres --codepage=65001 -I. \
      default-manifest.rc -o default-manifest.o)
  else
    # Запасной вариант: windres из MSYS2 под Wine.
    (cd "$MANIFEST_DIR" && WINEDEBUG=-all WINEPATH="$TARGET/root/mingw64/bin" \
      wine "$TARGET/root/mingw64/bin/windres.exe" --codepage=65001 -I. \
      default-manifest.rc -o default-manifest.o)
  fi
  cp "$MANIFEST_DIR/default-manifest.o" \
     "$TARGET/root/mingw64/x86_64-w64-mingw32/lib/default-manifest.o"
  cp "$MANIFEST_DIR/default-manifest.o" "$TARGET/root/mingw64/lib/default-manifest.o"
  echo "Собран default-manifest.o (манифест приложения)"
fi

echo "Qt5 и компилятор для Windows готовы: $TARGET/root/mingw64"
