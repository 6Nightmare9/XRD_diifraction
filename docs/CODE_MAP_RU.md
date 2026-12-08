# Карта кода xrdtoolkit 2.1: задача → файл → функция или класс → проверка

Таблица составлена по фактическим именам в репозитории (ветка `release/2.1-srw`).
Пути указаны от корня репозитория. Графа «проверка» — команда или тест,
который подтверждает поведение.

## 1. Импорт измерений и структур

| Задача | Файл | Функция или класс | Проверка |
|---|---|---|---|
| Разбор `.mdi` (STOE) | `core/src/profile.cpp` | `readMdiFile()` | `xrd-core profile --input data/measurements/SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi`; `core/tests/test_mdi_import.cpp` |
| Разбор текстового профиля | `core/src/profile.cpp` | `readTextProfile()` | `core/tests/test_profile.cpp`, `core/tests/test_unicode_paths.cpp` |
| Выбор формата по расширению | `core/src/profile.cpp` | `readProfileFile()` | `core/tests/test_mdi_import.cpp` |
| Разбор CIF (структура) | `core/src/cif.cpp` | `parseCif()` | `xrd-core cif --input data/cif/<файл>.cif --wavelength 1.54184 --phases-out phases.json` |
| Пути в UTF-8 → UTF-16 | `core/include/xrd/args.hpp` | `pathFromUtf8()`, `existingPath()` | `core/tests/test_unicode_paths.cpp` |
| Разбор аргументов Windows | `core/include/xrd/args.hpp` | `utf8Arguments()` | `core/tests/test_main.cpp`, `core/src/main.cpp` |

## 2. Фон, шум и пики

| Задача | Файл | Функция или класс | Проверка |
|---|---|---|---|
| Фон (полином, snip, вручную) | `core/src/background.cpp` | `computeBackground()`, `backgroundPolynomial()`, `backgroundSnip()`, `backgroundManual()` | `xrd-core background --input … --method snip`; `core/tests/test_background.cpp` |
| Шумоподавление (SG) | `core/src/denoise.cpp` | `denoiseSignal()`, `denoiseWindowPoints()`, `estimateNoiseSigma()` | `core/tests/test_denoise.cpp`, `core/tests/test_sampling_and_denoise.cpp` |
| Детекция пиков | `core/src/peaks.cpp` | `detectPeaks()`, `fitPolynomial()` | `xrd-core peaks --input …`; `core/tests/test_peaks.cpp` |
| Фильтр пиков по ширине в градусах | `core/src/peaks.cpp` | `filterByWidth()` | `core/tests/test_peaks.cpp` |

## 3. Теоретическая дифрактограмма и структурные интенсивности

| Задача | Файл | Функция или класс | Проверка |
|---|---|---|---|
| Теоретический профиль и отражения | `core/src/theory.cpp` | `calculateTheory()`, `reflectionAllowed()`, `zoneRule()` | `core/tests/test_theory_and_doublet.cpp` |
| Интенсивности по структуре (F | | | |
| `, тепловое рассеяние, LP) | `core/src/reference.cpp` | `scatteringFromStructure()`, `lorentzPolarization()`, `temperatureFactor()` | `core/tests/test_cif.cpp`, `core/tests/test_theory_and_doublet.cpp` |
| Эталонные линии фазы | `core/src/reference.cpp` | `phaseLines()` | `core/tests/test_multiphase_ranking.cpp` |
| Панель теории в окне | `qt/src/panels/theory_panel.cpp` | `TheoryPanel` (`onCalculate`, `onOverlay`, `addToCandidates`) | `acceptance/qt_fixes/qt_fixes_report.md`; `xrdtoolkit-qt --self-test` |

## 4. Уточнение, метрики, остаток

| Задача | Файл | Функция или класс | Проверка |
|---|---|---|---|
| Уточнение профиля (Le Bail / Pawley) | `core/src/engine.cpp` | `Engine`, `refinePattern()` | `xrd-core refine --input … --phases …`; `core/tests/test_refine_engine.cpp` |
| Остаток и метрики | `core/src/metrics.cpp`, `core/include/xrd/metrics.hpp` | `computeMetricsCore()`, `computeMetrics()` | `core/tests/test_metrics_contract.cpp` (SSE 20, χ² 8, χ²red 4, GOF 2, Rexp 0,04264) |
| Оптимизатор и сходимость | `core/src/engine.cpp` | `OptimizerInfo`, `history` | отчёт `refine`: `optimizer.status`, `optimizer.iterations` |
| Разностная кривая | `qt/src/plotpanel.cpp` | `PlotPanel::rebuildDifference()`, `setResidualVisible()` | `acceptance/qt_panels/` (снимок «Разностная кривая») |

## 5. Поиск и подбор фаз

| Задача | Файл | Функция или класс | Проверка |
|---|---|---|---|
| Пробная подгонка кандидатов | `core/src/ranking.cpp` | `rankCandidates()` | `core/tests/test_multiphase_ranking.cpp` |
| Ранжирование по состоянию измерения | `core/src/ranking.cpp` | `rankWithFitInput()`, `SequentialResult` | `core/tests/test_multiphase_ranking.cpp` |
| Правило решения и его формулировки | `core/src/ranking.cpp` | `decide()` (пороги `min_delta_rwp_percent_points`, `min_exclusive_matches`) | `core/tests/test_multiphase_ranking.cpp` |
| Добавление фазы и повторное ранжирование | `qt/src/core_bridge.cpp` | `Bridge::addPhaseAndRerank()` | `acceptance/qt_panels/` (снимок повторного ранжирования) |
| Количественный анализ (массовые доли) | `core/src/quantify.cpp` | `quantifyPhases()` | `core/tests/test_quantify.cpp`; смесь 70,28 % / 29,72 % |

## 6. Экспорт и отчёты

| Задача | Файл | Функция или класс | Проверка |
|---|---|---|---|
| Экспорт отчёта окна | `qt/src/core_bridge.cpp` | `exportReport()` | `acceptance/qt_fixes2/` (секция `profile`, таблица профиля в CSV) |
| JSON/CSV ядра | `core/src/json.cpp`, `core/src/csv.cpp` | `xrd::Json`, `xrd::readCsvRows()` | `core/tests/test_json.cpp`, `core/tests/test_csv.cpp` |
| Проект (сохранение/загрузка) | `qt/src/core_bridge.cpp` | `saveProject()`, `loadProject()` | `core/tests/test_model_io.cpp`, ручная проверка окна |

## 7. Сборка и упаковка

| Задача | Файл | Функция или класс | Проверка |
|---|---|---|---|
| Сборка Windows-ядра и тестов | `tools/build_core_binaries.sh` | цель CMake `xrd-core`, `xrdcore_tests` | `core/build-windows/xrdcore_tests.exe` под Wine |
| Сборка окна Windows (Qt5 + MSYS2) | `tools/build_qt_windows.sh` | `build_qt_windows.sh` | `windows_build/xrdtoolkit-qt.exe`; проверка символов |
| Проверка символов импорта | `tools/check_pe_symbols.py` | `import_symbols()`, `export_symbols()` | `python3 tools/check_pe_symbols.py dist/windows` |
| Упаковка Windows-поставки | `tools/package_windows.py` | `main()`, `build_manifest()` | `python3 tools/package_windows.py --zip` |
| Полный архив поставки | `tools/build_release.py` | `build()` | `python3 tools/build_release.py --out dist` |
| Проверка распакованной поставки | `tools/verify_distribution.py` | `main()`, `step_*()` | `python3 tools/verify_distribution.py --dist-dir windows <файл.mdi>` |
| Окончания строк | `tools/check_line_endings.py` | `check_repository()`, `check_archive()` | `python3 tools/check_line_endings.py --archive dist/xrdtoolkit-2.0.0-gui.zip` |
