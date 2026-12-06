# Итоговая проверка и поставка

Дата проверки: 2026-12-06. Интеграционная ветка: `feature/night-2026-12-06`.
Реввизия исходников в манифесте поставки: `0ce4530fce93d265e0635c89f745a814f40ff9331af89007169e6a3c68df0866`.

## 1. Что проверялось

| проверка | команда | результат |
|---|---|---|
| сборка ядра и окна с нуля | `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j2` | **PASS** |
| ctest | `ctest --test-dir build --output-on-failure` | **PASS** — 7/7 (100 %) |
| тесты ядра | `build/core/xrdcore_tests` | **PASS** — 241 тест, 0 провалов |
| Python-пакет | `PYTHONPATH=. python3 -m pytest tests legacy_mdi -q` | **PASS** — 983 теста |
| контрольный синтетический набор | `python3 acceptance/full_curve_ext/evaluate_ext.py --binary build/core/xrd-core --label final --config base --stability ci` | **PASS** — 93 случая, 53,7 с |
| разбор на уровне групп | `python3 tools/group_level_check.py --binary build/core/xrd-core` | **PASS** — 38 верных разделений, 13 пропущенных, 6 ложных |
| Windows-ядро и тесты (mingw-w64) | `cmake -S core -B core/build-windows -DCMAKE_TOOLCHAIN_FILE=cmake/toolchains/mingw-w64-x86_64.cmake` | **PASS** |
| Windows-окно (MSYS2 + Qt5 под Wine) | `tools/build_qt_windows.sh` | **PASS** |
| упаковка и манифест | `tools/package_windows.py`, `tools/build_release.py` | **PASS** |
| строгая проверка распакованной поставки | `python3 tools/verify_distribution.py --dist-dir <каталог> --runner wine --out acceptance <измерение>` | **PASS** — 8/8, код 0 |

## 2. Строгая проверка распакованного архива (подробно)

Отчёт: `acceptance/verify_report.txt`, `acceptance/verify_report.json`.

| пункт | результат |
|---|---|
| раскладка и манифест (xrd-core.exe, xrdtoolkit-qt.exe, xrdcore_tests.exe, manifest.json/txt, platforms/qwindows.dll, testdata/) | **PASS** |
| Unicode-пути | **PASS** |
| угловые сетки (4501 и 9001 точек) | **PASS** |
| метрики (численный эталон: SSE 20, χ² 8, χ²red 4, GOF 2, Rexp 0,04264014327112209) | **PASS** |
| смесь 70/30 (70,2798 % / 29,7202 %) | **PASS** |
| окно Qt (`--self-test`) | **PASS** |
| комплектные тесты ядра (241 тест, 0 провалов) | **PASS** |
| автономность тестов (запуск из любого рабочего каталога) | **PASS** |

Итог: **ПРОЙДЕНО**, код возврата 0.

## 3. Поставка

| файл | размер | SHA-256 |
|---|---|---|
| `dist/xrdtoolkit-2.1.0-windows.zip` | 34 175 029 Б | `ee0d612438d5c1a069406e1d0440c24040465ba07518299822dc59f93313f063` |
| `dist/xrdtoolkit-2.1.0-gui.zip` | 428 883 486 Б | `a9e2444279f4673a5739e452ea5b4c5c3c6fc292b7d89bf78d0cfef6c42fc4e7` |

Суммы продублированы в `dist/SHA256SUMS.txt`.

Состав `windows.zip`: `xrd-core.exe` (командная строка), `xrdtoolkit-qt.exe`
(окно), `xrdcore_tests.exe` (комплектные тесты ядра), DLL Qt5,
`platforms/qwindows.dll`, `testdata/`, `manifest.json`, `manifest.txt`.

## 4. Среда проверки

* ОС: Linux 5.10.134 (Debian 12, amd64), Python 3, numpy 2.4.6, scipy 1.17.1.
* Windows-бинарники собраны кросс-компилятором `g++-mingw-w64-x86-64` и
  MSYS2 (Qt5 5.15.x, g++ 16.2) под Wine 8.0.
* Проверка Windows-поставки выполнена под **Wine 8.0 + Xvfb**:
  `WINEPREFIX=/workspace/.wine WINEDEBUG=-all xvfb-run -a python3
  tools/verify_distribution.py --dist-dir <каталог> --runner wine --out acceptance
  <измерение>`.
* Измерение для проверки: `SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi`
  (4501 точка, 5–95°, шаг 0,02°, λ = 1,54184 Å).

## 5. Что осталось непроверенным

| пункт | статус | причина |
|---|---|---|
| нативный Windows 11 (окно, установка, шрифты, DPI) | **NOT RUN** | в среде нет Windows; проверки выполнены под Wine 8.0 + Xvfb |
| задача CI `windows-native` | **NOT RUN** | workflow лежит в `ci/windows-release.yml`; у токена нет области `workflow`, файл не помещён в `.github/workflows/` (инструкция — `ci/README.md`) |
| публикация релиза и слияние в `main` | **NOT RUN** | по условию цикла официальный релиз не публикуется, `main` не сливается |
| измерение с известной истиной на реальном образце | **NOT RUN** | весь количественный контроль — на синтетическом наборе |
| перенос порога выбора модели на реальные данные | **SKIPPED** | нужны измерения с известным составом |
| изолированное влияние сглаживания и сегментации на разбор групп | **PARTIAL** | влияние измерялось совместно, отдельно — нет |
| 60 FPS при программной отрисовке | **PARTIAL** | недостижимо без GPU; фактическая отзывчивость — в `docs/REPORT_DIR_D_RU.md` |

## 6. Команды воспроизведения

```bash
# сборка и тесты
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j2
ctest --test-dir build --output-on-failure
PYTHONPATH=. python3 -m pytest tests legacy_mdi -q

# контрольный синтетический набор
python3 tools/make_synthetic_set_ext.py
python3 acceptance/full_curve_ext/verify_truth.py
python3 acceptance/full_curve_ext/evaluate_ext.py --binary build/core/xrd-core \
    --label final --config base --stability ci
python3 tools/group_level_check.py --binary build/core/xrd-core

# комплект SrW
./build/core/xrd-core curve --input \
    "data/measurements/SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi" \
    --mode empirical --group-details \
    --out acceptance/srw_groups/srw_curve.json --csv acceptance/srw_groups/srw_curve.csv
python3 acceptance/srw_groups/plot_srw.py
python3 tools/run_sequential_search.py --binary build/core/xrd-core \
    --input "data/measurements/SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi" \
    --candidates acceptance/ranking_fix/srw_mono/steps/candidates_step0.json \
    --out-dir acceptance/srw_groups/rank_mono

# пересборка Windows-поставки и строгая проверка
sh /workspace/night_win.sh
```
