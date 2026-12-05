# BASELINE — исходная версия xrdtoolkit (этап 0 миграции на C++-ядро)

Документ фиксирует состояние Python-реализации xrdtoolkit на момент
**2026-12-02** и всё, что нужно, чтобы результаты C++-ядра можно было
сравнивать с эталоном.

Всё содержимое каталога `baseline/` создано скриптами из
`baseline/scripts/`; ни один файл пакета `xrdtoolkit/` и прочего дерева
проекта не изменялся.

---

## 1. Снимок исходной версии

| Параметр | Значение |
|---|---|
| Архив | `baseline/snapshot/xrdtoolkit-python-baseline-2026-12-02.tar.gz` |
| SHA-256 | `b386f43cdcade6c49831f2c85806eeef24f8588d45d9dddb1e3a82bbec2391d0` |
| Файлов в архиве | `198` |
| Размер, байт | `1792988` |
| Пофайловый манифест Python-части | `baseline/snapshot/PYTHON_BASELINE_SHA256SUMS.txt` |
| Сводка по архиву | `baseline/snapshot/SHA256SUMS.txt` |

Исключено из архива: `.venv/`, `results/`, `out/`, `dist/`,
`.pytest_cache/`, `__pycache__/`, сам каталог `baseline/`.

Снимок сделан скриптом `baseline/scripts/01_make_snapshot.sh` (идемпотентен:
тот же скрипт, запущенный позже, даёт тот же архив, если дерево не менялось).

> **Важно про состав архива.** Во время работы над этапом 0 в дереве проекта
> появились каталоги `core/` (новое C++-ядро) и `legacy_mdi/` (эталонный
> читатель .mdi) — их завёл параллельный поток работы над миграцией, они
> **не часть Python-базовой линии**, но попали в архив, потому что архив
> снимает *текущее дерево* с указанными исключениями. Изменчиваяя часть
> (`core/build/` — сборочные артефакты CMake) делает SHA архива привязанным
> к моменту снимка, а не к версии кода.
> Поэтому для сверки с C++-ядром договорённой опорой служит
> `PYTHON_BASELINE_SHA256SUMS.txt` — пофайловые хэши только Python-части
> (`xrdtoolkit/`, `data/`, `examples/`, `tests/`, `tools/`, `docs/`,
> `README.md`, `pyproject.toml`, `requirements.txt`). Пакет
> `xrdtoolkit/` за время работы над этапом 0 **не менялся**: самый свежий
> файл в нём датирован 2026-11-26 19:22 UTC.

---

## 2. Версия пакета

Из `xrdtoolkit/__init__.py`:

`@python
__version__ = "1.0.0"
SCHEMA_VERSION = "xrdtoolkit/1.0"
`@

* версия пакета: **1.0.0**
* версия схемы выходных файлов: **xrdtoolkit/1.0**
  (целевая схема C++-ядра описана в `docs/CONTRACTS_RU.md` как
  `xrdtoolkit/2` — это предмет следующих этапов, здесь зафиксирована
  только текущая)
* `pyproject.toml`: `name = "xrdtoolkit"`, `version = "1.0.0"`,
  `requires-python = ">=3.9"`

---

## 3. Окружение

| Параметр | Значение |
|---|---|
| Интерпретатор (путь) | `/workspace/xrd-toolkit/.venv/bin/python` → симлинк на `/usr/bin/python3` |
| Версия Python | **3.11.2** |
| numpy | **2.4.6** (`/usr/local/lib/python3.11/dist-packages`) |
| scipy | **1.17.1** (`/usr/local/lib/python3.11/dist-packages`) |
| matplotlib | **3.10.9** (`/usr/local/lib/python3.11/dist-packages`) |
| pytest | установлен в venv (`pytest>=7.0` из `[project.optional-dependencies].dev`) |
| Пакет | установлен в venv как **editable** (`__editable__.xrdtoolkit-1.0.0.pth`) |

Зависимости по `pyproject.toml` / `requirements.txt`:
`numpy>=1.21`, `scipy>=1.9`, `matplotlib>=3.5`;
необязательно — `PyYAML>=6.0` (YAML-конфиги; в контрольных прогонах
использовался JSON, PyYAML в venv нет).

### 3.1. Сбой окружения, который пришлось обойти (обязательно к воспроизведению)

В `.venv/pyvenv.cfg` стоит `include-system-site-packages = false`, но в
`.venv/lib/python3.11/site-packages/sandbox.pth` прописаны **два** пути
системных пакетов, и в `sys.path` они идут именно в таком порядке:

`@
/usr/lib/python3/dist-packages            <- numpy 1.24.2 (сборка Debian)
/usr/local/lib/python3.11/dist-packages   <- numpy 2.4.6, scipy 1.17.1
`@

Из-за этого подхватывается numpy 1.24.2, а scipy 1.17.1 требует
numpy >= 1.26.4, и **любой** запуск падает:

`@
ModuleNotFoundError: No module named 'numpy.exceptions'
  (scipy/_lib/_util.py, строка 22: from numpy.exceptions import AxisError)
`@

Обход (ничего вне `baseline/` не меняется) — переменная окружения,
ставящая согласованный набор пакетов первым:

`@sh
export PYTHONPATH=/usr/local/lib/python3.11/dist-packages
`@

Это зафиксировано в `baseline/scripts/00_env.sh`; все контрольные прогоны
и замеры выполнены именно так. **Для C++-ядра это неважно, но при сравнении
времени надо знать, что первый запуск процесса тянет ~1,5 с на импорт
numpy/scipy/matplotlib.**

---

## 4. Командные программы (CLI)

Объявлены в `pyproject.toml` (`[project.scripts]`):

| Программа | Точка входа | Есть в `.venv/bin` | Назначение |
|---|---|---|---|
| `xrd-preprocess` | `xrdtoolkit.cli_preprocess:main` | **да** | подготовка профиля: обрезка по 2θ, вычитание фона, сглаживание, поиск пиков, d по Брэггу, SNR |
| `xrd-refine` | `xrdtoolkit.cli_refine:main` | **да** | полнопрофильное разложение: `le_bail` и `pawley` |
| `xrd-analyze` | `xrdtoolkit.cli_analyze:main` | **да** | поиск фаз, количественный анализ, размер (Шеррер), микроискажения (Уильямсон–Холл), доля аморфной фазы |
| `xrd-gui` | `xrdtoolkit.gui.server:main` | **нет** | браузерный интерфейс (локальный сервер) |

> **Расхождение, зафиксированное в снимке:** консольный скрипт `xrd-gui`
> в `.venv/bin` **не установлен** (в venv попали только `xrd-preprocess`,
> `xrd-refine`, `xrd-analyze`), хотя он объявлен в `pyproject.toml`.
> Запуск возможен только как модуль: `python -m xrdtoolkit.gui` (точка входа
> `xrdtoolkit/gui/__main__.py` → `xrdtoolkit.gui.server:main`).
> Это дефект **установки**, а не кода: при `pip install` скрипт создаётся.
> Для C++-ядра: набор консольных программ должен остаться тем же
> (`xrd-preprocess`, `xrd-refine`, `xrd-analyze`, `xrd-gui`).

Отдельно существует нативное окно на tkinter: `python -m xrdtoolkit.desktop`
(в CLI-контур миграции не входит, но ядро расчёта у него то же —
`xrdtoolkit.pipeline`).

Все четыре программы считают результат **одним и тем же кодом**
(`xrdtoolkit.pipeline`), поэтому CLI, браузерное окно и нативное окно дают
совпадающие числа. Это зафиксировано как требование в
`docs/CONTRACTS_RU.md` и проверяется тестами.

---

## 5. Активный конфиг контрольных прогонов

Файл: `examples/config_example.json` — приведён **целиком**, как есть.

`@json
{
  "_comment": "Пример конфигурации xrdtoolkit. Значения здесь переопределяют умолчания; отдельные параметры можно переопределить в командной строке через --set KEY=VALUE (приоритет: CLI > конфиг > умолчания).",
  "wavelength_A": 1.5406,
  "wavelength_source": "Cu Kα1 = 1.5406 Å (демонстрационные данные)",

  "preprocess": {
    "two_theta_min_deg": 10.0,
    "two_theta_max_deg": 80.0,
    "background": {
      "method": "polynomial",
      "snip": {"iterations": 25, "window_deg": 1.0},
      "fft_savgol": {"cutoff": 0.05, "iterations": 8, "savgol_window_points": 21, "savgol_polyorder": 3},
      "polynomial": {"degree": 8, "iterations": 12, "exclude_sigma": 1.5},
      "manual": {"anchors": [], "interpolation": "linear"}
    },
    "smoothing": {"enabled": true, "method": "savgol", "window_points": 11, "polyorder": 3},
    "peaks": {
      "threshold_mode": "fraction",
      "min_height_fraction": 0.02,
      "min_prominence": 0.02,
      "min_distance_deg": 0.3,
      "fwhm_method": "half_height_local_base"
    }
  },

  "refine": {
    "method": "le_bail",
    "input": "smoothed",
    "plot_smoothing_points": 21,
    "background": {"mode": "auto", "method": "polynomial", "residual_degree": 1},
    "zero_shift": {"value": 0.0, "refine": true, "min": -0.1, "max": 0.1},
    "profile": {"model": "pseudo_voigt", "mixing": 0.5, "mixing_refine": false},
    "width": {
      "model": "williamson_hall",
      "size_nm": 60.0,
      "size_refine": true,
      "size_min": 5.0,
      "size_max": 1000.0,
      "strain": 0.0003,
      "strain_refine": true,
      "strain_min": 0.0,
      "strain_max": 0.005,
      "instrument": {"model": "constant", "fwhm_deg": 0.03}
    },
    "overlap_tolerance_deg": 0.15,
    "le_bail_inner_iterations": 8,
    "max_iterations": 200,
    "tolerance": 1e-8,
    "output_threshold": 0.2
  },

  "analyze": {
    "database": "data/reference_db.csv",
    "position_tolerance_deg": 0.06,
    "intensity_tolerance": 0.30,
    "min_score": 60.0,
    "min_matches": 3,
    "max_phases": 3,
    "min_unique_peaks": 2,
    "min_gain": 3.0,
    "strong_line_fraction": 0.20,
    "observed_significant_fraction": 0.02,
    "quant": {"mode": "rir", "measure": "auto", "scale_fit": "least_squares"},
    "scherrer": {"K": 0.9, "instrument": {"model": "constant", "fwhm_deg": 0.03}},
    "williamson_hall": {
      "enabled": true,
      "K": 0.9,
      "min_lines": 3,
      "min_r2": 0.90,
      "instrument": {"model": "constant", "fwhm_deg": 0.03}
    },
    "doc": {"enabled": false, "range_deg": null, "halo_fwhm_deg": 12.0}
  }
}
`@

Приоритеты: командная строка (`--set KEY=VALUE`) > файл конфига > умолчания.
В контрольных прогонах `--set` не использовался, `--config` всегда указывал
на `examples/config_example.json`.

---

## 6. Используемая база эталонов

Файл: `data/reference_db.csv`

* **65 строк данных** (+ строка заголовка = 66 строк в файле)
* **5 уникальных фаз**, все `source = SYNTHETIC-TEACHING` (учебные эталоны)

| phase_id | строк | система | центровка | пространственная группа | rir | d, Å | Imax |
|---|---|---|---|---|---|---|---|
| `SYN-NACL` | 11 | cubic | F | Fm-3m | 100 | 0,9970–3,2563 | 100 |
| `SYN-QZ` | 9 | cubic | F | F-43m | 46 | 0,7807–3,1229 | 100 |
| `SYN-CUB-BIG` | 22 | cubic | P | Pm-3m | 30 | 1,2500–7,5000 | 100 |
| `SYN-HEX` | 11 | hexagonal | P | P6/mmm | 25 | 0,8667–2,7713 | 100 |
| `SYN-CACO3` | 12 | hexagonal | P | R-3c (упрощённый) | *(пусто)* | 1,5011–3,7199 | 100 |

* `intensity_type = area_relative`, `relative_intensity` нормирован на 100
  внутри каждой фазы; `rir` — коэффициент рассеяния (между фазами).
* `SYN-CACO3` — намеренно без RIR: количественный анализ по этой фазе
  недоступен (в отчёте это должно быть сказано, а не подставлено число).
* `SYN-CUB-BIG` и `SYN-HEX` — «посторонние» фазы для проверки отбраковки.

Вторая база в репозитории — `data/reference_db_cod_sample.csv`
(182 строки, 6 фаз COD-1000017/1000041/1010928/1010942/1010981/1011172,
`rir_source = structure`). В контрольных прогонах **не использовалась** —
она нужна для проверки сборки базы COD, см. `baseline/known_issues.md`.

---

## 7. Контрольные прогоны

Сценарий: `examples/data/demo_mix_70_30.xy` (смесь 70/30) →
`xrd-preprocess` → `xrd-analyze --identify-only` → `xrd-refine` →
`xrd-analyze --refinement`. Те же четыре шага прогнаны для
`demo_single_nacl.xy` и `demo_mixed_amorphous.xy`.

Все результаты: `baseline/runs/<пример>/{pre,an_identify,refine,an_final}`
и копия `baseline/artifacts/<пример>/`. Скрипт —
`baseline/scripts/02_run_pipeline.sh`.

Ключевые числа (полностью — в `baseline/artifacts/`):

| величина | demo_mix_70_30 | demo_single_nacl | demo_mixed_amorphous |
|---|---|---|---|
| доля SYN-NACL, % | **70,4189** | **100,0** | **100,0** |
| доля SYN-QZ, % | **29,5811** | — | — |
| Rwp | 0,0202847509 | 0,0206084896 | 0,0210011925 |
| Rp | 0,0156565397 | 0,0159569393 | 0,0163756589 |
| Rexp | 0,0076324000 | 0,0076475699 | 0,0073161242 |
| GOF | 2,6577158960 | 2,6947762250 | 2,8705352467 |
| χ² | 49387,66886 | 50796,42322 | 57638,60835 |
| χ²red | 7,0634537841 | 7,2618189027 | 8,2399726024 |
| итераций | 7 | 4 | 5 |
| N точек / P параметров | 7001 / 9 | 7001 / 6 | 7001 / 6 |
| схема весов | poisson_from_sigma | poisson_from_sigma | poisson_from_sigma |
| размер по Шерреру, нм | 54,9381 / 55,4246 | 59,2219 | 69,4520 |
| микроискажение | 2,6650e-4 / 3,8422e-4 | 2,9910e-4 | 3,1966e-4 |

Ориентир по `examples/data/truth.json`: для `demo_mix_70_30` истинные доли
70 / 30 % — расхождение с расчётом **0,42 п.п.** по NaCl.

> Оговорка по `demo_mixed_amorphous`: по `truth.json` 40 % образца —
> аморфная фаза, но в активном конфиге `analyze.doc.enabled = false`,
> поэтому количественный анализ нормирует только кристаллические фазы и даёт
> 100 % по SYN-NACL. С оценкой `--doc` доля аморфной фазы получается
> **36,95 %** (проверено, см. `baseline/known_issues.md`, п. D4).

---

## 8. Замеры времени

Полные данные — `baseline/timings.json` (метод, машина, все запуски).

| измерение | холодный, с | повторный, с | медиана, с | пик RSS, МБ |
|---|---|---|---|---|
| чтение профиля | 0,604 | 0,597 | 0,604 | 38,2 |
| чтение CIF | 0,297 | 0,397 | 0,297 | 32,6 |
| индексирование базы | 0,281 | 0,241 | 0,248 | 32,2 |
| поиск фаз | 1,796 | 1,883 | 1,796 | 142,3 |
| полнопрофильное уточнение | 2,480 | 4,281 | 3,979 | 152,5 |
| полный пакет (3 файла) | 46,130 | 43,662 | 46,130 | 153,3 |

Метод: каждый замер — отдельный процесс; wall-clock вокруг запуска;
серия из 3 запусков, в отчёт идёт медиана; «холодный» — первый запуск серии;
память — `os.wait4()` → `ru_maxrss` дочернего процесса
(эквивалент `resource.getrusage(RUSAGE_CHILDREN).ru_maxrss` для конкретного
ребёнка). Кэш страниц ОС между запусками **не сбрасывается**.

Машина: 2 vCPU, общая сетевая файловая система, `loadavg` 3,25 / 1,92 / 0,86 —
разброс между повторами большой (например, «повторный» запуск уточнения
медленнее «холодного»). Для сравнения с C++-ядром мерить на той же машине
и в те же часы.

---

## 9. Что не удалось воспроизвести

* **Реального файла SrW N5 `.mdi` в системе нет.** На момент начала
  этапа 0 поиск `find / -name '*.mdi'` не дал результатов. Позже
  (2026-12-02 21:25 UTC) параллельный поток работы добавил
  `legacy_mdi/examples/SrW_N5_synthetic.mdi` — **синтетический** файл,
  сгенерированный `legacy_mdi/make_mdi.py`; его же
  `legacy_mdi/mdi_format.md` прямо говорит: «Реального файла .mdi в системе
  нет, поэтому канонический вид заголовка выбран так, чтобы он был
  однозначно разбираем… Канонический вид — это реконструкция, а не
  расшифровка реального файла». Сценарий с **настоящим** файлом STOE .mdi
  остаётся непроверенным.
* **Базы из пяти локальных CIF фазы SrCo₂Fe₁₆O₂₇ нет.** Поиск по всему
  дереву (`grep -rniE 'SrCo|Fe16O27'`) не нашёл ни одного совпадения.
  Локальные CIF в репозитории — `tests/data/cod_1000017.cif`,
  `cod_1000041.cif`, `cod_1010928.cif`, `cod_1010942.cif`,
  `cod_1010981.cif`, `cod_1011172.cif` (шесть файлов COD: Al₂O₃, NaCl,
  CaCO₃ и др.), и ни одного из них нет в `data/reference_db.csv`.
  Сценарий «база из пяти локальных CIF одной фазы SrCo₂Fe₁₆O₂₇»
  **не воспроизведён**; как эталон он не зафиксирован.
* **Базы POW COD (QualX, `*.sq`) в системе отсутствует.** Поэтому
  поведение `tools/build_rir_table_from_powcod.py` на настоящих базах
  POW COD не проверено — проверка выполнена на синтетических `.sq`
  (см. `baseline/known_issues.md`, п. B).

---

## 10. Состояние тестов

Команда: `.venv/bin/python -m pytest tests/ -q` (с `PYTHONPATH`, как в §3.1).

**Прогон не выполнялся** по условию задачи (оценка ~5 минут). Зафиксировано:
тесты собираются без ошибок — `pytest tests/ --collect-only -q` →
**736 тестов собрано за 3,58 с**, ошибок сбора нет. Состояние рабочей копии
тестов не менялось.

---

## 11. Состав каталога `baseline/`

`@
baseline/
├── BASELINE.md                 ← этот документ
├── BASELINE_MANIFEST.md        ← индекс: что где, какие числа эталонные
├── known_issues.md             ← проверенные дефекты и расхождения
├── known_issues_data.json      ← машинно-читаемые данные проверок
├── timings.json                ← замеры времени и памяти
├── snapshot/
│   ├── xrdtoolkit-python-baseline-2026-12-02.tar.gz
│   ├── SHA256SUMS.txt
│   └── PYTHON_BASELINE_SHA256SUMS.txt
├── artifacts/<пример>/         ← полные результаты контрольных прогонов
├── runs/<пример>/              ← то же самое (рабочий каталог) + logs/
├── probes/                     ← проверочные входы для known_issues
├── logs/                       ← консольные логи проверок и замеров
└── scripts/                    ← воспроизводимые скрипты этапа 0
`@
