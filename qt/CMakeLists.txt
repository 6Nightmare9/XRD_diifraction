# Нативное окно xrdtoolkit на Qt5 — оболочка над вычислительным
# ядром C++ (core/). Физика в окне не дублируется: все расчёты выполняет
# ядро, окно показывает результаты и передаёт параметры.
#
# Окно линкуется с той же прикладной библиотекой xrdcore, что и командная
# строка: численное ядро не зависит ни от Qt, ни от Python.

cmake_minimum_required(VERSION 3.16)

project(xrdtoolkit_qt
    VERSION 2.1.0
    DESCRIPTION "Нативное окно xrdtoolkit на Qt5"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_AUTOMOC ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Тип сборки" FORCE)
endif()

find_package(Qt5 5.9 REQUIRED COMPONENTS Core Widgets Charts)

add_executable(xrdtoolkit-qt)
target_sources(xrdtoolkit-qt PRIVATE
    src/main.cpp
    src/version.hpp
    src/core_bridge.cpp
    src/group_view.cpp
    src/plotpanel.cpp
    src/mainwindow.cpp
    src/dragdrop.cpp
    src/worker.cpp
    src/panels/denoise_panel.cpp
    src/panels/groups_panel.cpp
    src/panels/phases_panel.cpp
    src/panels/theory_panel.cpp
)

# Версия окна передаётся из project(xrdtoolkit_qt VERSION ...):
# она же показывается в заголовке окна и в QApplication.
target_compile_definitions(xrdtoolkit-qt PRIVATE XRD_APP_VERSION="${PROJECT_VERSION}")

target_link_libraries(xrdtoolkit-qt PRIVATE xrdcore Qt5::Widgets Qt5::Charts)
# На Windows аргументы командной строки читаются через GetCommandLineW и
# CommandLineToArgvW (shell32) — иначе пути с кириллицей не открываются.
if(WIN32)
    target_link_libraries(xrdtoolkit-qt PRIVATE shell32)
endif()
target_include_directories(xrdtoolkit-qt PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(xrdtoolkit-qt PRIVATE -Wall -Wextra -Wpedantic)
endif()

install(TARGETS xrdtoolkit-qt RUNTIME DESTINATION bin)

# --- Самопроверка модулей окна (без дисплея) ---------------------------------
#
# Проверяет модули импорта файлов и фоновых задач: поддерживаемые форматы,
# дубликаты, ошибки чтения, прогресс, отмену и счётчик поколений.
add_executable(xrdtoolkit-qt-selftest)
target_sources(xrdtoolkit-qt-selftest PRIVATE
    tools/selftest_modules.cpp
    src/core_bridge.cpp
    src/group_view.cpp
    src/dragdrop.cpp
    src/worker.cpp
)

target_link_libraries(xrdtoolkit-qt-selftest PRIVATE xrdcore Qt5::Core)
target_include_directories(xrdtoolkit-qt-selftest PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_compile_definitions(xrdtoolkit-qt-selftest
    PRIVATE XRD_QT_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(xrdtoolkit-qt-selftest PRIVATE -Wall -Wextra -Wpedantic)
endif()

# --- Приёмочная проверка состояния образца и кандидатов ---------------------
#
# Программа повторяет сценарий этапа 4 на демонстрационных данных: профиль →
# фон и пики → первая активная фаза → пробная оценка кандидатов → добавление
# второй фазы → количественный анализ → ручная правка диагностического пика →
# согласованность пробной и итоговой подгонок. Мост не зависит от Qt, поэтому
# программа собирается и запускается без дисплея.
add_executable(xrdtoolkit-qt-acceptance-state)
target_sources(xrdtoolkit-qt-acceptance-state PRIVATE
    tests/acceptance_state_candidates.cpp
    src/core_bridge.cpp
    src/group_view.cpp
)

target_link_libraries(xrdtoolkit-qt-acceptance-state PRIVATE xrdcore)
target_include_directories(xrdtoolkit-qt-acceptance-state PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(xrdtoolkit-qt-acceptance-state PRIVATE -Wall -Wextra -Wpedantic)
endif()

# Данные для проверки — из корня репозитория, поэтому пути абсолютные.
# Программа пишет отчёт и проект в подкаталог build относительно текущего
# каталога: каталог создаётся при настройке, чтобы проверка не зависела от
# места сборки.
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/build)
add_test(NAME xrdtoolkit_qt_acceptance_state
    COMMAND xrdtoolkit-qt-acceptance-state
            ${CMAKE_SOURCE_DIR}/examples/data/demo_mix_70_30.xy
            ${CMAKE_SOURCE_DIR}/data/reference_db.csv)

# --- Согласованность метрик: окно против команды refine ----------------------
#
# Программа повторяет сценарий этапа 4: тот же профиль, тот же фон и та же
# фаза, что и у команды refine CLI, — и сверяет остаток и метрики в отчёте
# окна с отчётом командной строки. Мост не зависит от Qt Widgets, поэтому
# программа собирается и запускается без дисплея.
add_executable(xrdtoolkit-qt-metrics-contract)
target_sources(xrdtoolkit-qt-metrics-contract PRIVATE
    tests/metrics_contract_gui.cpp
    src/core_bridge.cpp
    src/group_view.cpp
)

target_link_libraries(xrdtoolkit-qt-metrics-contract PRIVATE xrdcore)
target_include_directories(xrdtoolkit-qt-metrics-contract PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(xrdtoolkit-qt-metrics-contract PRIVATE -Wall -Wextra -Wpedantic)
endif()

# Проверка запускается без дисплея: мост не зависит от Qt Widgets.
add_test(NAME xrdtoolkit_qt_metrics_contract
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_metrics_contract.sh
            $<TARGET_FILE:xrd-core>
            $<TARGET_FILE:xrdtoolkit-qt-metrics-contract>
            ${CMAKE_SOURCE_DIR}/examples/data/demo_mix_70_30.xy
            ${CMAKE_SOURCE_DIR}/examples/models/model_mix.json
            ${CMAKE_CURRENT_BINARY_DIR}/build/metrics-contract)

# --- Архитектурные требования этапа 5 ------------------------------------------
#
# Программа проверяет, что окно и командная строка считают одно и то же
# (численные массивы, включая маскированные точки), что поздний ответ
# фоновой задачи не применяется к изменившемуся образцу и что проект
# переносится и восстанавливается целиком. Мост не зависит от Qt Widgets,
# поэтому программа собирается и запускается без дисплея.
add_executable(xrdtoolkit-qt-arch-contract)
target_sources(xrdtoolkit-qt-arch-contract PRIVATE
    tests/arch_contract.cpp
    src/core_bridge.cpp
    src/group_view.cpp
)

target_link_libraries(xrdtoolkit-qt-arch-contract PRIVATE xrdcore)
target_include_directories(xrdtoolkit-qt-arch-contract PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(xrdtoolkit-qt-arch-contract PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_test(NAME xrdtoolkit_qt_arch_contract
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_arch_contract.sh
            $<TARGET_FILE:xrd-core>
            $<TARGET_FILE:xrdtoolkit-qt-arch-contract>
            ${CMAKE_SOURCE_DIR}/examples/data/demo_mix_70_30.xy
            ${CMAKE_SOURCE_DIR}/examples/data/demo_single_nacl.xy
            ${CMAKE_SOURCE_DIR}/examples/models/model_mix.json
            ${CMAKE_CURRENT_BINARY_DIR}/build/arch-contract)

# --- Контракт полной кривой ---------------------------------------------------
#
# Программа проверяет порядок обработки в окне (фон → I_corr → I_smooth →
# пики), независимость показа от фильтра и восстановление проекта. Графику
# нужна отрисовка, поэтому программа идёт на платформе offscreen: дисплей не
# требуется.
add_executable(xrdtoolkit-qt-full-curve-contract)
target_sources(xrdtoolkit-qt-full-curve-contract PRIVATE
    tests/full_curve_contract.cpp
    src/core_bridge.cpp
    src/group_view.cpp
    src/plotpanel.cpp
)

target_link_libraries(xrdtoolkit-qt-full-curve-contract
    PRIVATE xrdcore Qt5::Widgets Qt5::Charts)
target_include_directories(xrdtoolkit-qt-full-curve-contract PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(xrdtoolkit-qt-full-curve-contract
        PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_test(NAME xrdtoolkit_qt_full_curve_contract
    COMMAND xrdtoolkit-qt-full-curve-contract
            ${CMAKE_SOURCE_DIR}/examples/data/demo_mix_70_30.xy
            ${CMAKE_CURRENT_BINARY_DIR}/build/full-curve-contract)
set_tests_properties(xrdtoolkit_qt_full_curve_contract PROPERTIES
    ENVIRONMENT "QT_QPA_PLATFORM=offscreen")

# --- Контракт наблюдаемых групп ---------------------------------------------
#
# Программа проверяет путь «фон → вычитание фона → сглаживание → поиск пиков →
# совместная подгонка по всей кривой»: решение по каждой группе, подробности
# группы, отображение в панели и на графике, а также сохранение проекта и
# повторное открытие. Графику и панели нужна отрисовка, поэтому программа идёт
# на платформе offscreen: дисплей не требуется.
add_executable(xrdtoolkit-qt-groups-contract)
target_sources(xrdtoolkit-qt-groups-contract PRIVATE
    tests/groups_contract.cpp
    src/core_bridge.cpp
    src/group_view.cpp
    src/plotpanel.cpp
    src/panels/groups_panel.cpp
)

target_link_libraries(xrdtoolkit-qt-groups-contract
    PRIVATE xrdcore Qt5::Widgets Qt5::Charts)
target_include_directories(xrdtoolkit-qt-groups-contract PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(xrdtoolkit-qt-groups-contract
        PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_test(NAME xrdtoolkit_qt_groups_contract
    COMMAND xrdtoolkit-qt-groups-contract
            ${CMAKE_SOURCE_DIR}/examples/data/demo_mix_70_30.xy
            ${CMAKE_CURRENT_BINARY_DIR}/build/groups-contract)
set_tests_properties(xrdtoolkit_qt_groups_contract PROPERTIES
    ENVIRONMENT "QT_QPA_PLATFORM=offscreen")

# --- Приёмочный прогон окна со снимками экрана ------------------------------
#
# Прогон идёт по настоящему окну: импорт → фон → сглаживание → пики →
# совместная подгонка по всей кривой → группы. Нужен дисплей (в песочнице —
# xvfb-run).
add_executable(xrdtoolkit-qt-groups-screenshot)
target_sources(xrdtoolkit-qt-groups-screenshot PRIVATE
    tools/groups_screenshot.cpp
    src/core_bridge.cpp
    src/group_view.cpp
    src/plotpanel.cpp
    src/mainwindow.cpp
    src/dragdrop.cpp
    src/worker.cpp
    src/panels/denoise_panel.cpp
    src/panels/groups_panel.cpp
    src/panels/phases_panel.cpp
    src/panels/theory_panel.cpp
)

target_link_libraries(xrdtoolkit-qt-groups-screenshot
    PRIVATE xrdcore Qt5::Widgets Qt5::Charts)
target_include_directories(xrdtoolkit-qt-groups-screenshot PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_compile_definitions(xrdtoolkit-qt-groups-screenshot
    PRIVATE XRD_APP_VERSION="${PROJECT_VERSION}")

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(xrdtoolkit-qt-groups-screenshot
        PRIVATE -Wall -Wextra -Wpedantic)
endif()

# --- Измерение отзывчивости графика ------------------------------------------
#
# Отдельное окно с графиком: считает частоту кадров при масштабировании и
# перетаскивании маркеров. Требует дисплея (в песочнице — xvfb-run).
add_executable(xrdtoolkit-qt-fps)
target_sources(xrdtoolkit-qt-fps PRIVATE
    tools/measure_fps.cpp
    src/core_bridge.cpp
    src/group_view.cpp
    src/plotpanel.cpp
)

target_link_libraries(xrdtoolkit-qt-fps PRIVATE xrdcore Qt5::Widgets Qt5::Charts)
target_include_directories(xrdtoolkit-qt-fps PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(xrdtoolkit-qt-fps PRIVATE -Wall -Wextra -Wpedantic)
endif()
