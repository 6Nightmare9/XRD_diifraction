# Файл цепочки инструментов для сборки Windows через MinGW-w64.
#
#   cmake -S core -B core/build-windows \
#         -DCMAKE_TOOLCHAIN_FILE=cmake/toolchains/mingw-w64-x86_64.cmake
#
# Требуется 64-разрядный MinGW-w64: x86_64-w64-mingw32-g++ (и gcc, windres).
#
# Компилятор выбирается в таком порядке:
#   1) переменная окружения MINGW_CXX_COMPILER (полный путь или имя);
#   2) x86_64-w64-mingw32-g++-posix — вариант с потоками POSIX: в варианте
#      win32 библиотека libstdc++ не содержит std::thread и std::mutex, а
#      ядро и окно их используют;
#   3) x86_64-w64-mingw32-g++ — запасной вариант.

set(CMAKE_SYSTEM_NAME Windows)
set(CMAKE_SYSTEM_PROCESSOR x86_64)

if(DEFINED ENV{MINGW_CXX_COMPILER} AND NOT "$ENV{MINGW_CXX_COMPILER}" STREQUAL "")
    set(XRD_MINGW_CXX "$ENV{MINGW_CXX_COMPILER}")
elseif(EXISTS "/usr/bin/x86_64-w64-mingw32-g++-posix")
    set(XRD_MINGW_CXX "x86_64-w64-mingw32-g++-posix")
else()
    set(XRD_MINGW_CXX "x86_64-w64-mingw32-g++")
endif()

set(CMAKE_C_COMPILER   x86_64-w64-mingw32-gcc)
set(CMAKE_CXX_COMPILER ${XRD_MINGW_CXX})
set(CMAKE_RC_COMPILER  x86_64-w64-mingw32-windres)

# Поиск библиотек и заголовков — только внутри тулчейна MinGW-w64.
set(CMAKE_FIND_ROOT_PATH /usr/x86_64-w64-mingw32)
set(CMAKE_FIND_ROOT_PATH_MODE_PROGRAM NEVER)
set(CMAKE_FIND_ROOT_PATH_MODE_LIBRARY ONLY)
set(CMAKE_FIND_ROOT_PATH_MODE_INCLUDE ONLY)
set(CMAKE_FIND_ROOT_PATH_MODE_PACKAGE ONLY)

# C++ runtime статически вшивается в исполняемые файлы ядра.
#
# Так командная строка и тесты не зависят ни от какой поставляемой DLL:
# в Windows-архиве рядом с ними лежит runtime MSYS2 (нужный окну Qt и ICU),
# и два разных libstdc++ в одной поставке не понадобятся. Статическая
# линковка снимает сам класс дефектов «exe собран одним компилятором, а
# runtime взят от другого» (0xC0000139).
option(XRD_WINDOWS_STATIC "Статическая линковка C++ runtime для Windows" ON)
if(XRD_WINDOWS_STATIC)
    set(CMAKE_EXE_LINKER_FLAGS_INIT "-static")
endif()
