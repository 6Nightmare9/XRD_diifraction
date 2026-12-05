# Ночная смена «delta»: разбор локального остатка SrW N5

Каталог содержит результаты ночной смены: воспроизведение исходного расчёта
SrW N5, локальный разбор расхождения ΔI = Iнабл − Iрасч и контролируемые
эксперименты с моделью. Отчёт — `docs/REPORT_SRW_RESIDUAL_RU.md`.

Исходные файлы не изменялись: `acceptance/srw_n5_final/`, `data/measurements/`
и `data/cif/` оставлены как есть. Все новые результаты — здесь и в `work/`.

## Что где

| Файл | Что это |
|---|---|
| `srw_n5_delta.csv` | 2θ, Iисходное, фон, Iрасч, ΔI, признак включения в метрики (плюс столбцы принятой модели «после») |
| `srw_n5_before_after.png` | общий график 5–95°: измерение, расчёт «до» и «после», остатки |
| `srw_n5_zoom_w32_36.png` | фрагмент 32–36°: исходные точки, расчёт до и после, несглаженный остаток, нулевая линия |
| `srw_n5_zoom_w55_58.png` | фрагмент 55–58° (те же оси, та же маска, тот же масштаб ΔI) |
| `srw_n5_zoom_w62_64.png` | фрагмент 62–64° (около 63°) — те же оси, та же маска, тот же масштаб ΔI |
| `reproduce.py` | шаг 1: воспроизведение исходного расчёта и сверка с эталоном |
| `step2_analysis.py` | шаг 2: локальный разбор остатка, числа и CSV |
| `experiments.py` | шаг 3: контролируемые эксперименты (по одной группе остатка за раз) |
| `experiments_spectrum.py` | шаг 3: эксперименты со спектром излучения (дублет Kα) |
| `experiments_combinations.py` | шаг 3: совместные комбинации принятых правок |
| `harness.py` | оснастка: запуск того же движка ядра (`xrd_refine_cli`) с любыми ключами `RefineConfig` |
| `residual_tools.py` | функции локального анализа: окна, группы остатка, параметры пиков |
| `stick_positions.py` | положения отражений принятых фаз по уточнённым решёткам |
| `reports/` | сводные отчёты в JSON: сверка шага 1, числа шага 2, результаты всех экспериментов шага 3 |
| `work/` | промежуточные файлы прогонов (входные файлы движка, выводы `xrd_refine_cli`, отчёты `xrd-core refine`). Каталог закрыт правилом `work/` в `.gitignore` и в репозиторий не попадает: все файлы восстанавливаются скриптами выше |

## Подготовка окружения

    apt-get update -qq
    apt-get install -y cmake qtbase5-dev qttools5-dev-tools libqt5charts5-dev \
        qtbase5-dev-tools xvfb x11-apps g++-mingw-w64-x86-64 python3-scipy \
        python3-tk wine64 zstd imagemagick xdotool

    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build -j2

Для Python-прогонов — системный `python3` (numpy 2.4.6, scipy 1.17.1) с
`PYTHONPATH=/workspace/wt_n_delta`; в виртуальном окружении смешаны две
версии scipy.

## Шаг 1. Воспроизведение исходного расчёта

    PYTHONPATH=$PWD python3 acceptance/night_delta/reproduce.py

Скрипт считает SHA-256 файла измерения, пересобирает список фаз из
`acceptance/radiation_sequential/sequential_search_mono.json` (тот же источник,
что и `tools/make_srw_summary.py`) и прогоняет четыре уточнения ядром:

    build/core/xrd-core refine \
      --input "data/measurements/SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi" \
      --phases acceptance/night_delta/work/phases.json \
      --method le_bail --weights unit [--refine-cell] [--doublet] \
      --out acceptance/night_delta/work/refine_<прогон>.json

Сверка с эталоном — в `reports/step1_reproduction.json`.

## Шаг 2. Локальный разбор остатка

    PYTHONPATH=$PWD python3 acceptance/night_delta/step2_analysis.py

Числа — в `reports/step2_local.json`, таблица — в `srw_n5_delta.csv`.

## Шаг 3. Контролируемые эксперименты

    PYTHONPATH=$PWD python3 acceptance/night_delta/experiments.py
    PYTHONPATH=$PWD python3 acceptance/night_delta/experiments_spectrum.py
    PYTHONPATH=$PWD python3 acceptance/night_delta/experiments_combinations.py

Эксперименты считает ТОТ ЖЕ движок ядра, что и команда `xrd-core refine`:
`build/core/engine/xrd_refine_cli` (core/tools/refine_cli.cpp) вызывает ту же
функцию `xrd::refinePattern`, но даёт доступ ко всем ключам `RefineConfig`
(ширина и её угловая зависимость, профиль, доля гауссовой компоненты, сдвиг
нуля, уточнение решёток, размера и деформации) и печатает найденные значения
(FWHM, mixing, size, strain) и список отражений с интенсивностями. Вторая
копия расчёта не создаётся.

Отчёты: `reports/step3_experiments.json`, `reports/step3_spectrum.json`,
`reports/step3_combinations.json`.

## Шаг 4. Графики

    PYTHONPATH=$PWD python3 acceptance/night_delta/make_plots.py

«До» — исходный монохроматический расчёт
`acceptance/srw_n5_final/refine_mono_refined_cell.json`.
«После» — принятая модель `work/refine_doublet_refined_cell.json`.

## Вспомогательные проверки

    PYTHONPATH=$PWD python3 acceptance/night_delta/check_harness.py
    PYTHONPATH=$PWD python3 acceptance/night_delta/match_peaks.py
    PYTHONPATH=$PWD python3 acceptance/night_delta/companion_check.py
    PYTHONPATH=$PWD python3 acceptance/night_delta/extra_line_candidates.py
    PYTHONPATH=$PWD python3 acceptance/night_delta/width_vs_angle.py
    PYTHONPATH=$PWD python3 acceptance/night_delta/doublet_check.py
    PYTHONPATH=$PWD python3 acceptance/night_delta/after_residual.py
    PYTHONPATH=$PWD python3 acceptance/night_delta/after_peaks.py
    PYTHONPATH=$PWD python3 acceptance/night_delta/stick_positions.py
    PYTHONPATH=$PWD python3 acceptance/night_delta/verify_artifacts.py

- `check_harness.py` — проверка оснастки: `xrd_refine_cli` даёт тот же
  результат, что `xrd-core refine`;
- `match_peaks.py` — сопоставление наблюдаемых пиков с отражениями модели
  (ищет лишние линии);
- `companion_check.py` — пары соседних максимумов с провалом между ними и
  отношение sinθ2/sinθ1 (проверка расщепления Cu Kα по всему диапазону);
- `extra_line_candidates.py` — перебор всех 58 CIF в `data/cif` в поисках
  отражения около 63,24°;
- `width_vs_angle.py` — FWHM наблюдаемых пиков по углу 2θ;
- `doublet_check.py` — моно против дублета в проблемных окнах;
- `after_residual.py` — остаток принятой модели: что осталось необъяснённым;
- `after_peaks.py` — параметры пиков эксперимента и принятой модели;
- `stick_positions.py` — положения отражений принятых фаз по уточнённым
  решёткам;
- `rank_unmatched.py` — режим ранжирования движка: несопоставленные линии;
- `verify_artifacts.py` — сверка `srw_n5_delta.csv` с эталонным расчётом
  (2θ, наблюдение, фон, расчёт, остаток — по каждому столбцу).

## Тесты ядра

Изменения в общем ядре (локальная статистика остатка) покрыты регрессионными
тестами:

    cmake --build build --target xrdcore_tests -j2
    ./build/core/xrdcore_tests --testdata=build/core/testdata
