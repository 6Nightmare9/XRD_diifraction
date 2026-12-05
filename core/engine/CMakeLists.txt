# Движок полнопрофильного уточнения XRD — отдельная цель со статической
# библиотекой. Часть собирается и тестируется независимо от инфраструктуры
# JSON/CSV: используется только стандартная библиотека C++17.
#
# Цели:
#   xrdcore_engine        — движок (core/src/engine.cpp + core/include/xrd/engine.hpp);
#   xrdcore_engine_tests  — независимая проверка движка (core/engine_tests).

add_library(xrdcore_engine STATIC
    ${CMAKE_CURRENT_SOURCE_DIR}/../src/engine.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/../src/ranking.cpp
)

target_include_directories(xrdcore_engine PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/../include>
    $<INSTALL_INTERFACE:include>
)
# Расчёты по структуре (метрический тензор, симметрия) — общие с движком.
target_link_libraries(xrdcore_engine PUBLIC xrdcore_ref)
xrdcore_set_warnings(xrdcore_engine)
add_library(xrdcore::xrdcore_engine ALIAS xrdcore_engine)

add_executable(xrdcore_engine_tests
    ${CMAKE_CURRENT_SOURCE_DIR}/../engine_tests/engine_smoke.cpp
)
target_link_libraries(xrdcore_engine_tests PRIVATE xrdcore_engine)
xrdcore_set_warnings(xrdcore_engine_tests)

enable_testing()
add_test(NAME xrdcore_engine_tests COMMAND xrdcore_engine_tests)

# Инструмент командной строки: запуск движка на текстовом входе.
add_executable(xrd_refine_cli
    ${CMAKE_CURRENT_SOURCE_DIR}/../tools/refine_cli.cpp
)
target_link_libraries(xrd_refine_cli PRIVATE xrdcore_engine)
xrdcore_set_warnings(xrd_refine_cli)
