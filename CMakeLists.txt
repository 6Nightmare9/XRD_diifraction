# Сборка xrdtoolkit: вычислительное ядро C++ и нативное окно на Qt5.
#
#   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
#   cmake --build build -j
#   ctest --test-dir build --output-on-failure
#
# Цели:
#   xrdcore, xrd-core        — вычислительное ядро и его командная строка;
#   xrdtoolkit-qt            — нативное окно на Qt5 (нужны Qt5 Widgets и Charts).
#
# Готовые варианты сборки описаны в CMakePresets.json:
#   cmake --preset release        — оптимизированная сборка;
#   cmake --preset debug          — сборка с отладочными символами;
#   cmake --preset qt-off         — только численное ядро, без окна;
#   cmake --preset windows-mingw  — сборка для Windows через MinGW-w64.

cmake_minimum_required(VERSION 3.16)

project(xrdtoolkit
    VERSION 2.1.0
    DESCRIPTION "xrdtoolkit — обработка порошковых рентгеновских дифрактограмм"
    LANGUAGES CXX)

# Стандарт языка для всего дерева: C++17 без расширений компилятора.
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# По умолчанию собираем оптимизированную версию.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Тип сборки" FORCE)
endif()

# Регистрация тестов.
#
# include(CTest) включает enable_testing() в корневом каталоге проекта: только
# тогда в корне build/ появляется CTestTestfile.cmake со ссылками на
# подкаталоги, и `ctest --test-dir build` находит и выполняет тесты ядра
# (core/), а `ctest --test-dir build --no-tests=error` не завершается ошибкой.
# Опция BUILD_TESTING (создаётся include(CTest)) управляет сборкой тестов.
include(CTest)

option(XRD_BUILD_QT "Собрать нативное окно на Qt5" ON)
option(XRD_REQUIRE_QT "Ошибка настройки, если Qt5 не найден" OFF)

add_subdirectory(core)

# Окно на Qt5 — необязательная часть: численное ядро от неё не зависит.
if(XRD_BUILD_QT)
    find_package(Qt5 5.9 QUIET COMPONENTS Core Widgets Charts)
    if(Qt5_FOUND)
        add_subdirectory(qt)
    elseif(XRD_REQUIRE_QT)
        message(FATAL_ERROR
            "Qt5 (Core, Widgets, Charts) не найден, а опция XRD_REQUIRE_QT включена")
    else()
        message(WARNING
            "Qt5 не найден — нативное окно не собирается. Численное ядро "
            "и его тесты собираются как есть (см. опцию XRD_REQUIRE_QT).")
    endif()
endif()
