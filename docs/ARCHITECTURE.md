# Архитектура xrdtoolkit 2.0

Документ описывает **фактическое** состояние репозитория: какие файлы за что
отвечают, какие цели собирает CMake, как вызовы идут от точек входа к функциям
ядра и какое правило зависимостей между слоями. Желаемое состояние здесь не
описывается; незавершённые части помечены прямо в тексте.

Дата актуализации: 2026-12-04.

---

## 1. Слои

```
qt/                     нативное окно на Qt5 (оболочка)      ─┐
core/src/cli.cpp        командная строка ядра               ─┤─▶  xrdcore
                                                              │    (прикладная
core/src/analysis_      прикладный сервис над ядром        ─┘    библиотека)
service.cpp                                                         │
                                                                     ▼
                                                            xrdcore_engine
                                                            xrdcore_ref
                                                                     │
                                                                     ▼
                                                  стандартная библиотека C++17

xrdtoolkit/             Python-эталон (отдельное дерево, в сборку C++ не входит)
legacy_mdi/             эталон формата .mdi и его генератор (Python)
```

### Правило зависимостей

1. **Численное ядро (`core/`) не зависит ни от Qt, ни от Python**, ни от
   сторонних библиотек: только стандартная библиотека C++17. Это проверяется
   тем, что `core/CMakeLists.txt` не вызывает ни `find_package(Qt5)`, ни
   `find_package(Python)`, и тем, что ни один заголовок `core/include/xrd/`
   не включает `<Qt...>` или Python-заголовки.
2. Зависимость строго односторонняя: `qt/` → `core/`. Окно линкуется с той
   же прикладной библиотекой `xrdcore`, что и командная строка.
3. Python-дерево `xrdtoolkit/` — эталон поведения и источник тестовых
   данных, а не зависимость ядра. Ядро о нём не знает.
4. Прикладной слой не дублирует научные формулы: `xrd::AnalysisService`
   вызывает публичный API ядра и только связывает результаты.

---

## 2. Карта файлов

### Ядро (`core/`)

| Путь | Назначение |
|------|------------|
| `core/include/xrd/analysis_service.hpp`, `core/src/analysis_service.cpp` | **Прикладной вход операций** (новое): импорт, подготовка, теория, уточнение, ранжирование |
| `core/include/xrd/analysis_types.hpp` | **Типы прикладных операций** (новое): `Measurement`, `PreparedProfile`, `FitInput`, `PhaseModel`, `RefinementOptions`, `RankingOptions` и результаты |
| `core/include/xrd/theory.hpp` | **Контракт теории** (новое, заглушка): `TheoryRequest`/`TheoryResult`; реализация — `core/src/theory.cpp` (в работе у другого субагента) |
| `core/include/xrd/profile.hpp`, `core/src/profile.cpp` | Профиль измерения: чтение `.mdi` и текстовых форматов, обрезка по 2θ, формулы Брэгга |
| `core/include/xrd/spectrum.hpp` | Компоненты спектра излучения (одночастотный режим и дублет) |
| `core/include/xrd/background.hpp`, `core/src/background.cpp` | Фон: полином Лежандра с исключением пиков, SNIP, ручной фон по опорным точкам |
| `core/include/xrd/peaks.hpp`, `core/src/peaks.cpp` | Сглаживание Савицкого–Голэя, оценка шума, поиск пиков, FWHM |
| `core/include/xrd/metrics.hpp`, `core/src/metrics.cpp` | Rp, Rwp, SSE, RMSE, χ², χ²red, Rexp, GOF — единое определение для команды и движка |
| `core/include/xrd/engine.hpp`, `core/src/engine.cpp` | **Уточнение**: Le Bail / Pawley, псевдо-Войг и Томпсона–Кокса–Хастингса, Уильямсон–Холл, **оценка кандидатов** (`rankCandidates`) |
| `core/include/xrd/quantify.hpp`, `core/src/quantify.cpp` | **Количественный анализ** по Хиллу–Хоуарду (массовые доли по коэффициенту рассеяния) |
| `core/include/xrd/linalg.hpp`, `core/src/linalg.cpp` | Линейная алгебра: МНК, базис Лежандра, LDLᵀ |
| `core/include/xrd/json.hpp`, `core/src/json.cpp` | Разбор и сериализация JSON |
| `core/include/xrd/csv.hpp`, `core/src/csv.cpp` | Чтение и запись CSV |
| `core/include/xrd/cif.hpp`, `core/src/cif.cpp` | Разбор CIF |
| `core/include/xrd/reference.hpp`, `core/src/reference.cpp` | CIF → эталонная фаза: структурные факторы, порошковые линии, рассеивающие характеристики |
| `core/include/xrd/crystal.hpp`, `core/src/crystal.cpp` | Метрический тензор ячейки, симметрия, кратность |
| `core/include/xrd/scattering.hpp`, `core/src/scattering.cpp`, `core/src/element_tables.cpp` | Коэффициенты рассеяния и таблицы элементов |
| `core/include/xrd/space_groups.hpp`, `core/src/space_groups.cpp` | Таблица пространственных групп и операций симметрии |
| `core/include/xrd/absorption.hpp`, `core/src/absorption.cpp` | Поглощение: μ/ρ по формуле и коррекция |
| `core/include/xrd/args.hpp` | Аргументы командной строки и пути в UTF-8 (Windows) |
| `core/include/xrd/version.hpp` | Версия ядра (`XRDCORE_VERSION_STR`) |
| `core/src/cli.cpp`, `core/src/main.cpp` | **Разбор команд** и точка входа `xrd-core` |
| `core/tests/` | Тест-раннер (`test_main.hpp`, `test_main.cpp`) и тесты |
| `core/engine/CMakeLists.txt`, `core/engine_tests/` | Отдельная цель движка и его независимый тест |
| `core/tools/` | `bench_core.cpp`, `refine_cli.cpp`, `run_tests.sh` |

### Окно (`qt/`)

| Путь | Назначение |
|------|------------|
| `qt/src/main.cpp` | Точка входа окна |
| `qt/src/mainwindow.hpp/.cpp` | Главное окно: виды, действия, отчёты |
| `qt/src/core_bridge.hpp/.cpp` | Мост к ядру: состояние образца и операции над ним (фон, пики, уточнение, кандидаты, количественный анализ) |
| `qt/src/plotpanel.hpp/.cpp` | График профиля |
| `qt/src/worker.hpp/.cpp` | Фоновые задачи (поток, отмена, счётчик поколений) |
| `qt/src/dragdrop.hpp/.cpp` | Приём файлов перетаскиванием |
| `qt/tests/acceptance_state_candidates.cpp` | Приёмочная проверка сценария «состояние и кандидаты» |
| `qt/tools/` | `selftest_modules.cpp`, `measure_fps.cpp` |

### Вне C++-сборки

| Путь | Назначение |
|------|------------|
| `xrdtoolkit/` | Python-эталон поведения (профиль, фон, пики, уточнение, теория, отчёты) |
| `legacy_mdi/` | Спецификация формата `.mdi`, эталонный разбор, генератор и пример `examples/SrW_N5_synthetic.mdi` |
| `tests/` | Python-тесты |
| `docs/` | Документация (этот файл, контракты, отчёты по этапам) |

---

## 3. Соответствие требуемой структуре

Требуемая структура предполагает отдельные модули на каждую роль. В проекте
часть ролей уже выполняют существующие файлы — таблица показывает, где именно.

| Роль | Где в проекте (факт) | Комментарий |
|------|----------------------|-------------|
| Прикладной вход операций | `core/include/xrd/analysis_service.hpp`, `core/src/analysis_service.cpp` | **Новое.** Класс `xrd::AnalysisService` — публичный вход прикладных операций |
| Типы прикладных операций | `core/include/xrd/analysis_types.hpp` | **Новое.** Обёртки над типами ядра, а не их копии |
| Импорт измерения | `core/src/profile.cpp` (`xrd::readProfileFile`) | Своей отдельной роли не имеет — это часть ядра |
| Подготовка профиля (фон, пики) | `core/src/background.cpp`, `core/src/peaks.cpp` | То же: сервис вызывает эти функции, не переписывает их |
| **Уточнение** | `core/include/xrd/engine.hpp`, `core/src/engine.cpp` (`xrd::refinePattern`) | Отдельный модуль уже существует; прикладной слой его не дублирует |
| **Количественный анализ** | `core/include/xrd/quantify.hpp`, `core/src/quantify.cpp` (`xrd::quantifyPhases`) | То же |
| **Оценка кандидатов** | `core/src/engine.cpp` (`xrd::rankCandidates`) + координация в `analysis_service.cpp` | Алгоритм — в движке, порядок вызовов — в сервисе |
| **Разбор команд** | `core/src/cli.cpp` (`xrd::runCli`) | Отдельный файл уже существует |
| Теория | `core/include/xrd/theory.hpp` — **только контракт типов** | Реализация `core/src/theory.cpp` в работе у другого субагента; сервис пока возвращает признак «не реализовано» |
| Окно | `qt/src/` | Мост `core_bridge.cpp` переводит состояние окна в вызовы ядра |

---

## 4. Карта целей CMake

| Цель | Тип | Исходники | Связи | Назначение |
|------|-----|-----------|-------|------------|
| `xrdcore_ref` | статическая библиотека | `space_groups, element_tables, scattering, crystal, cif, reference, absorption, quantify` | — | Справочники и расчёты по структуре |
| `xrdcore_engine` | статическая библиотека | `src/engine.cpp` | `xrdcore_ref` | Движок полнопрофильного уточнения |
| `xrdcore` | **прикладная библиотека** | `json, csv, linalg, profile, background, peaks, metrics, cli, analysis_service` (+ `theory.cpp`, если файл появится) | `xrdcore_ref`, `xrdcore_engine` | Единственная библиотека, с которой линкуются и CLI, и окно |
| `xrd-core` | исполняемый файл | `src/main.cpp` | `xrdcore` | Командная строка ядра |
| `xrdcore_tests` | исполняемый файл | `tests/*.cpp` (список явный) | `xrdcore` | Тесты ядра; `ctest` регистрирует `xrdcore_tests` |
| `xrdcore_engine_tests` | исполняемый файл | `core/engine_tests/engine_smoke.cpp` | `xrdcore_engine` | Независимая проверка движка; `ctest` регистрирует `xrdcore_engine_tests` |
| `xrd_refine_cli` | исполняемый файл | `core/tools/refine_cli.cpp` | `xrdcore_engine` | Инструмент запуска движка на текстовом входе |
| `xrdtoolkit-qt` | исполняемый файл | `main, core_bridge, plotpanel, mainwindow, dragdrop, worker` | `xrdcore`, `Qt5::Widgets`, `Qt5::Charts` | Окно |
| `xrdtoolkit-qt-selftest` | исполняемый файл | `selftest_modules, core_bridge, dragdrop, worker` | `xrdcore`, `Qt5::Core` | Самопроверка модулей окна без дисплея |
| `xrdtoolkit-qt-acceptance-state` | исполняемый файл | `acceptance_state_candidates, core_bridge` | `xrdcore` | Приёмочный сценарий; зарегистрирован в `ctest` как `xrdtoolkit_qt_acceptance_state` |
| `xrdtoolkit-qt-fps` | исполняемый файл | `measure_fps, core_bridge, plotpanel` | `xrdcore`, `Qt5::Widgets`, `Qt5::Charts` | Замер отзывчивости графика (нужен дисплей) |

Цели с окном собираются только при `XRD_BUILD_QT=ON` **и** найденном Qt5
(`Core`, `Widgets`, `Charts`). Если Qt5 в системе нет, настройка выдаёт
предупреждение и собирает только численное ядро; включить жёсткую ошибку можно
опцией `XRD_REQUIRE_QT=ON`.

Исходники перечислены явно через `target_sources(...)` — и в `core/`, и в
`qt/`. Файл `main.cpp` в библиотеку не входит: он только у исполняемых
файлов. Модуль теории (`core/src/theory.cpp`) подключается автоматически, как
только файл появляется в дереве, — отдельная правка списка целей не нужна.

### Готовые варианты сборки (`CMakePresets.json`)

| Пресет | Назначение |
|--------|------------|
| `release` | Оптимизированная сборка всего (ядро + окно) |
| `debug` | Сборка с отладочной информацией |
| `qt-off` | Только численное ядро, Qt5 не требуется |
| `windows-mingw` | Windows через MinGW-w64, файл цепочки `cmake/toolchains/mingw-w64-x86_64.cmake` |

---

## 5. Цепочки вызовов

### 5.1 Командная строка

```
core/src/main.cpp:main()
  └─ xrd::runCli(argc, argv)                      core/src/cli.cpp
       ├─ commandProfile   → xrd::readProfileFile                      profile.cpp
       ├─ commandBackground → xrd::computeBackground                   background.cpp
       ├─ commandPeaks     → xrd::savgolSmooth, xrd::detectPeaks      peaks.cpp
       ├─ commandMetrics   → xrd::checkAngleGrids, xrd::computeMetricsCore  metrics.cpp
       ├─ commandCif       → xrd::readCif, xrd::structureFromCif,
       │                     xrd::powderLines, xrd::scatteringFromStructure cif.cpp/reference.cpp
       ├─ commandRefine    → xrd::readProfileFile, xrd::computeBackground,
       │                     xrd::refinePattern                        engine.cpp
       │                     xrd::quantifyPhases                       quantify.cpp
       └─ commandRank      → xrd::readProfileFile, xrd::computeBackground,
                             xrd::rankCandidates                       engine.cpp
```

Команды `refine` и `rank` собираются только при `XRD_WITH_ENGINE=ON`
(по умолчанию включено).

### 5.2 Окно Qt5

```
qt/src/main.cpp:main()
  └─ xrdqt::MainWindow                             qt/src/mainwindow.cpp
       └─ xrdqt::Bridge                            qt/src/core_bridge.cpp
            ├─ loadProfile     → xrd::readProfileFile                  profile.cpp
            ├─ computeBackground → xrd::computeBackground              background.cpp
            ├─ detectPeaks     → xrd::savgolSmooth, xrd::detectPeaks   peaks.cpp
            ├─ refine          → xrd::refinePattern                    engine.cpp
            │                     xrd::quantifyPhases                   quantify.cpp
            ├─ rankSubset      → xrd::refinePattern (базовая и совместная подгонки)  engine.cpp
            └─ exportReport    → xrd::Json                              json.cpp
```

Тяжёлые операции выполняются в фоновом потоке (`qt/src/worker.cpp`), но
вызывают те же функции ядра.

### 5.3 Прикладной сервис (новый слой)

```
xrd::AnalysisService                              core/src/analysis_service.cpp
  ├─ import_measurement → xrd::readProfileFile                          profile.cpp
  ├─ prepare_profile    → xrd::computeBackground                        background.cpp
  │                       xrd::savgolSmooth, xrd::estimateNoiseGain,
  │                       xrd::detectPeaks                              peaks.cpp
  ├─ calculate_theory   → заглушка: implemented = false + причина
  │                       (реализация — core/src/theory.cpp, другой субагент)
  ├─ refine             → xrd::refinePattern                           engine.cpp
  │                       xrd::quantifyPhases                          quantify.cpp
  └─ rank_candidates    → xrd::rankCandidates → xrd::refinePattern      engine.cpp
```

**Одна подгонка на все операции.** `refine()` и `rank_candidates()` получают
один и тот же тип входа `xrd::FitInput` и используют одну и ту же функцию
ядра `xrd::refinePattern`: внутри движка и базовая подгонка активного набора,
и совместная подгонка «активные фазы + кандидат» считаются одним и тем же
механизмом. Отдельной реализации подгонки в прикладном слое нет.

Срез по маске и вычитание применённого фона выполняет общий внутренний
`sliceForFit()`, поэтому уточнение и пробная подгонка видят буквально один и
тот же сигнал, а `Rwp` кандидатов измеряется в той же шкале, что и `Rwp`
уточнения.

### 5.4 Что задаёт `xrd::FitInput`

| Поле | Смысл |
|------|-------|
| `x`, `y` | полная сетка 2θ и наблюдаемый сигнал |
| `background` | применённый фон (вычитается сервисом перед подгонкой) |
| `mask` | маска точек полной сетки: 1 — точка входит в анализ |
| `sigma`, `has_sigma` | модель неопределённостей (влияет на веса 1/σ²) |
| `spectrum` | спектр излучения |
| `weights_scheme` | схема весов (машинное имя) |
| `profile_id`, `source_path` | идентификация профиля |

---

## 6. Контракты прикладного слоя

| Операция | Что делает | Ошибка |
|----------|-----------|--------|
| `import_measurement` | читает файл измерения | `error` заполнено, профиль пуст |
| `prepare_profile` | фон, сглаживание, пики, ручные правки, маска | `error` заполнено |
| `calculate_theory` | теоретический паттерн | `implemented = false` + причина (модуль теории не готов) |
| `refine` | полнопрофильное уточнение + количественный анализ | `error` заполнено |
| `rank_candidates` | пробная подгонка кандидатов | `error` заполнено |

Исключения наружу не выходят: ошибка данных — это заполненное поле
`error` с конкретной причиной. Типы прикладного слоя — обёртки над типами
ядра: `xrd::Profile`, `xrd::RefineConfig`, `xrd::RefineResult`,
`xrd::CandidateEvaluation`, `xrd::Quantification`, `xrd::ReferencePhase`.
Единственный новый тип с данными — `xrd::PhaseModel`, тонкая обёртка над
`xrd::ReferencePhase` с подписью для интерфейса и отчёта.

---

## 7. Сборка и проверки

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
ctest --test-dir build --output-on-failure --no-tests=error
./build/core/xrdcore_tests
```

Готовые варианты: `cmake --preset release`, `cmake --preset debug`,
`cmake --preset qt-off`, `cmake --preset windows-mingw`; сборка и тесты
пресетов — `cmake --build --preset <имя>`, `ctest --preset <имя>`.

Состояние на 2026-12-04: сборка без предупреждений (`-Wall -Wextra
-Wpedantic`), `ctest` — 2 теста: `xrdcore_tests` (117 проверок) и
`xrdcore_engine_tests` (отдельная проверка движка). Все проходят. Цели с окном
Qt5 в этом окружении не собираются — Qt5 не установлен.

---

## 8. Открытые части и границы

* **Модуль теории не готов.** `core/include/xrd/theory.hpp` — контракт типов
  (`TheoryRequest`, `TheoryResult`), реализации `core/src/theory.cpp` пока
  нет: её пишет другой субагент. `calculate_theory()` возвращает признак
  «не реализовано» с причиной и не выдумывает значения. Точка подключения
  описана в шапке `theory.hpp`; список исходников подхватит файл сам, как
  только он появится.
* **Окно и мост не переведены на прикладной сервис.** `qt/src/core_bridge.cpp`
  и `core/src/cli.cpp` по-прежнему обращаются к функциям ядра напрямую.
  Перевод на `xrd::AnalysisService` — отдельная задача, и её файлы
  принадлежат другим исполнителям.
* **В песочнице нет Qt5**, поэтому окно здесь не собирается: настройка
  сообщает об этом предупреждением и собирает только ядро.
* **В `qt/src/core_bridge.hpp` есть свой `xrdqt::PhaseModel`** — та же
  идея, что и `xrd::PhaseModel`, но в слое окна. Объединение типов — за
  отдельной задачей (файл моста принадлежит другому исполнителю).
