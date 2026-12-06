cmake_minimum_required(VERSION 3.16)

project(xrdcore
    VERSION 2.1.0
    DESCRIPTION "Инфраструктура вычислительного ядра XRD"
    LANGUAGES CXX)

# --- Общие настройки ---------------------------------------------------------

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# По умолчанию собираем оптимизированную версию с -O2.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Тип сборки" FORCE)
endif()

set(CMAKE_CXX_FLAGS_RELEASE "-O2 -DNDEBUG" CACHE STRING "Флаги оптимизированной сборки" FORCE)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Единый набор предупреждений для всех целей проекта.
function(xrdcore_set_warnings target)
    target_compile_features(${target} PUBLIC cxx_std_17)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
    elseif(MSVC)
        target_compile_options(${target} PRIVATE /W4)
    endif()
endfunction()

# --- Справочники и расчёты по структуре ---------------------------------------
#
# Отдельная статическая библиотека: таблица пространственных групп,
# коэффициенты рассеяния, разбор CIF, структурные факторы и порошковые
# линии. Используется командой `xrd-core cif` и настольным окном.
add_library(xrdcore_ref STATIC)
target_sources(xrdcore_ref PRIVATE
    src/space_groups.cpp
    src/element_tables.cpp
    src/scattering.cpp
    src/crystal.cpp
    src/cif.cpp
    src/reference.cpp
    src/absorption.cpp
    src/quantify.cpp
    src/radiation.cpp
)
target_include_directories(xrdcore_ref PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
xrdcore_set_warnings(xrdcore_ref)
add_library(xrdcore::xrdcore_ref ALIAS xrdcore_ref)

# --- Движок полнопрофильного уточнения ---------------------------------------
#
# Движок (Le Bail / Pawley, оценка кандидатов) собирается отдельной целью
# xrdcore_engine со своим CMakeLists: так его можно собрать и протестировать
# независимо от инфраструктуры JSON/CSV.
add_subdirectory(engine)

option(XRD_WITH_ENGINE "Включить команды уточнения и ранжирования в CLI" ON)

# --- Прикладная библиотека ----------------------------------------------------
#
# xrdcore — единственная прикладная библиотека проекта: с ней линкуются и
# командная строка (xrd-core), и настольное окно (qt/). Она содержит и
# инфраструктуру (JSON, CSV), и численные алгоритмы, и прикладной слой
# (src/analysis_service.cpp) — публичный вход операций над дифрактограммой.
add_library(xrdcore STATIC)
target_sources(xrdcore PRIVATE
    src/json.cpp
    src/csv.cpp
    src/linalg.cpp
    src/profile.cpp
    src/background.cpp
    src/peaks.cpp
    src/denoise.cpp
    src/full_curve.cpp
    src/metrics.cpp
    src/cli.cpp
    src/analysis_service.cpp
    src/model_io.cpp
)

# Модуль теории (core/src/theory.cpp) пишет другой субагент. Файл подключается
# автоматически, как только он появится в дереве: отдельная правка списка
# исходников не нужна, и список целей остаётся явным.
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/src/theory.cpp")
    target_sources(xrdcore PRIVATE src/theory.cpp)
    message(STATUS "xrdcore: подключён модуль теории (src/theory.cpp)")
endif()

# Расчёты по структуре (CIF → эталон) нужны всегда, движок уточнения — по
# умолчанию; при XRD_WITH_ENGINE=OFF команды refine и rank не собираются.
target_link_libraries(xrdcore PUBLIC xrdcore_ref xrdcore_engine)
if(XRD_WITH_ENGINE)
    # Макрос виден и библиотеке (cli.cpp), и исполняемому файлу, и тестам.
    target_compile_definitions(xrdcore PUBLIC XRD_WITH_ENGINE)
endif()
add_library(xrdcore::xrdcore ALIAS xrdcore)

target_include_directories(xrdcore PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
xrdcore_set_warnings(xrdcore)

# --- Исполняемый файл --------------------------------------------------------

add_executable(xrd-core)
target_sources(xrd-core PRIVATE
    src/main.cpp
)
target_link_libraries(xrd-core PRIVATE xrdcore)
# На Windows аргументы командной строки читаются через GetCommandLineW и
# CommandLineToArgvW (shell32) — иначе пути с кириллицей не открываются.
if(WIN32)
    target_link_libraries(xrd-core PRIVATE shell32)
endif()
xrdcore_set_warnings(xrd-core)

# --- Тесты -------------------------------------------------------------------

if(BUILD_TESTING)
    enable_testing()

    # Необязательные дополнительные тесты.
    #
    # Файл подключается к цели тестов только если он уже есть в репозитории:
    # список расширяется по мере появления новых проверок, а сборка не ломается,
    # пока файла нет. Каждый подключённый файл печатается в вывод настройки.
    set(XRD_OPTIONAL_TEST_FILES
        tests/test_mdi_import.cpp
        tests/test_metrics_contract.cpp
        tests/test_quantify_contract.cpp
        tests/test_denoise.cpp
        tests/test_theory_and_doublet.cpp
        tests/test_radiation_doublet.cpp
        tests/test_multiphase_ranking.cpp
        tests/test_ranking_evidence.cpp
        tests/test_phase_evidence.cpp
        tests/test_sequential_search.cpp
        tests/test_sampling_and_denoise.cpp
        tests/test_unicode_paths.cpp
        tests/test_import_physical.cpp
        tests/test_cell_refinement.cpp
        tests/test_profile_computation.cpp
        tests/test_analytic_profile_grids.cpp
        tests/test_full_curve.cpp
    )

    set(XRD_OPTIONAL_TEST_SOURCES "")
    foreach(xrd_optional_test IN LISTS XRD_OPTIONAL_TEST_FILES)
        if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${xrd_optional_test}")
            list(APPEND XRD_OPTIONAL_TEST_SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/${xrd_optional_test}")
            message(STATUS "xrdcore: подключён дополнительный тест ${xrd_optional_test}")
        endif()
    endforeach()

    # Обязательные ресурсы тестов перечислены в tests/testdata.txt — это
    # единственный список: его читают CMake, упаковщики и (через
    # xrdtest::testDataFile) сами тесты. Тесты не знают про дерево исходников
    # и не используют XRD_SOURCE_DIR: рядом с исполняемым файлом появляется
    # каталог testdata, который попадает в поставку.
    set(XRD_TESTDATA_LIST "${CMAKE_CURRENT_SOURCE_DIR}/tests/testdata.txt")
    set(XRD_TESTDATA_DIR "${CMAKE_CURRENT_BINARY_DIR}/testdata")
    if(NOT EXISTS "${XRD_TESTDATA_LIST}")
        message(FATAL_ERROR "xrdcore: нет списка ресурсов ${XRD_TESTDATA_LIST}")
    endif()
    # ENCODING UTF-8 обязателен: без него file(STRINGS) режет строку по
    # байтам кириллицы, и комментарии превращаются в «строки без разделителя».
    file(STRINGS "${XRD_TESTDATA_LIST}" XRD_TESTDATA_LINES ENCODING UTF-8)
    set(XRD_TESTDATA_RESOURCES "")
    foreach(xrd_line IN LISTS XRD_TESTDATA_LINES)
        string(STRIP "${xrd_line}" xrd_line)
        if(xrd_line STREQUAL "" OR xrd_line MATCHES "^#")
            continue()
        endif()
        string(FIND "${xrd_line}" "|" xrd_sep)
        if(xrd_sep EQUAL -1)
            message(FATAL_ERROR "tests/testdata.txt: в строке нет разделителя «|»: ${xrd_line}")
        endif()
        string(SUBSTRING "${xrd_line}" 0 ${xrd_sep} xrd_src)
        math(EXPR xrd_rest "${xrd_sep} + 1")
        string(SUBSTRING "${xrd_line}" ${xrd_rest} -1 xrd_dst)
        string(STRIP "${xrd_src}" xrd_src)
        string(STRIP "${xrd_dst}" xrd_dst)
        if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../${xrd_src}")
            message(FATAL_ERROR "tests/testdata.txt: нет файла ${xrd_src}")
        endif()
        list(APPEND XRD_TESTDATA_RESOURCES "${xrd_src}|${xrd_dst}")
    endforeach()
    if(XRD_TESTDATA_RESOURCES STREQUAL "")
        message(FATAL_ERROR "tests/testdata.txt: список ресурсов пуст")
    endif()

    add_custom_target(xrdcore_testdata ALL
        COMMAND ${CMAKE_COMMAND} -E echo "xrdcore: ресурсы тестов"
        COMMENT "xrdcore: копирование ресурсов тестов в testdata/")
    foreach(xrd_resource IN LISTS XRD_TESTDATA_RESOURCES)
        string(REPLACE "|" ";" xrd_parts "${xrd_resource}")
        list(GET xrd_parts 0 xrd_src)
        list(GET xrd_parts 1 xrd_dst)
        add_custom_command(TARGET xrdcore_testdata POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E make_directory "${XRD_TESTDATA_DIR}"
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    "${CMAKE_CURRENT_SOURCE_DIR}/../${xrd_src}"
                    "${XRD_TESTDATA_DIR}/${xrd_dst}"
            VERBATIM)
    endforeach()

    add_executable(xrdcore_tests)
    target_sources(xrdcore_tests PRIVATE
        tests/test_main.cpp
        tests/test_json.cpp
        tests/test_csv.cpp
        tests/test_profile.cpp
        tests/test_background.cpp
        tests/test_peaks.cpp
        tests/test_metrics.cpp
        tests/test_engine.cpp
        tests/test_refine_engine.cpp
        tests/test_cif.cpp
        tests/test_quantify.cpp
        tests/test_analysis_service.cpp
        tests/test_model_io.cpp
        ${XRD_OPTIONAL_TEST_SOURCES}
    )
    target_link_libraries(xrdcore_tests PRIVATE xrdcore)
    target_include_directories(xrdcore_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    xrdcore_set_warnings(xrdcore_tests)
    add_dependencies(xrdcore_tests xrdcore_testdata)
    # Модуль шумоподавления всегда входит в состав ядра, поэтому и тесты на
    # него должны собираться: макрос нигде не был задан, и проверка
    # шумоподавления молча выпадала из прогона.
    target_compile_definitions(xrdcore_tests PRIVATE XRD_HAVE_DENOISE)
    # На Windows аргументы тестовой программы читаются через
    # GetCommandLineW и CommandLineToArgvW (xrd::utf8Arguments): иначе путь
    # к каталогу ресурсов с кириллицей теряется в ANSI-кодовой странице.
    if(WIN32)
        target_link_libraries(xrdcore_tests PRIVATE shell32)
    endif()

    # CTest передаёт каталог ресурсов явно. Если каталог не передан, тест
    # ищет testdata рядом с исполняемым файлом — так он работает из
    # распакованного архива, где дерева исходников нет.
    add_test(NAME xrdcore_tests
             COMMAND xrdcore_tests --testdata=${XRD_TESTDATA_DIR})
endif()

# --- Установка ---------------------------------------------------------------

install(TARGETS xrdcore xrd-core
    ARCHIVE DESTINATION lib
    RUNTIME DESTINATION bin
)
install(DIRECTORY include/ DESTINATION include)
