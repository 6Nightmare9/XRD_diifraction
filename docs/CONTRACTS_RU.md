# Контракты данных xrdtoolkit (версия схемы `xrdtoolkit/2`)

Документ задаёт **единые форматы** для вычислительного ядра (C++), командной строки
и настольного окна. Ядро и окно обязаны читать и писать ровно эти структуры;
иначе числа в окне и в отчёте разойдутся.

Общие правила для всех структур:

* **Единицы зафиксированы в имени поля**: `_deg` — градусы 2θ, `_A` — ангстремы,
  `_A3` — кубические ангстремы, `_counts` — счётчики детектора, `_percent` — проценты.
  Метрики без единиц (`Rp`, `Rwp`) хранятся **долями** (`0.0203` = 2,03 %).
* **Недоступное значение — `null`**, рядом обязателен `reason` с конкретной
  причиной (строкой). Подставлять 0 или «на глаз» нельзя.
* **Происхождение** каждого измеренного или вычисленного поля: `source` —
  `detected` (найдено программой), `manual` (правка пользователя),
  `calculated` (вычислено), `imported` (из файла).
* Любой файл результата несёт `schema`, `created_utc`, `program`,
  `program_version` и `config` (полный действующий конфиг).

---

## 1. Профиль измерения (`profile`)

```json
{
  "schema": "xrdtoolkit/2",
  "kind": "profile",
  "sample_id": "SrW-N5",
  "source": {"path": "…/N5.mdi", "kind": "mdi", "header_lines": ["…"]},
  "n_points": 4501,
  "two_theta_deg": [5.0, 5.02, "…"],
  "intensity": [120.0, "…"],
  "sigma": null,
  "sigma_reason": "в файле отсутствуют неопределённости интенсивностей (σ)",
  "two_theta_range_deg": [5.0, 95.0],
  "step_deg": 0.02,
  "uniform": true,
  "wavelength": {"source": "header", "components": [
      {"wavelength_A": 1.54184, "intensity_ratio": 1.0, "role": "primary"}]},
  "tail": {"present": true, "raw": "-1 0 0", "meaning": "хвост файла, не данные"}
}
```

**Спектр излучения** (одночастотный или дублет) — массив компонент:

| поле | смысл |
|---|---|
| `wavelength_A` | длина волны компоненты, Å |
| `intensity_ratio` | отношение интегральных интенсивностей к основной компоненте (для Kα2 ≈ 0,5) |
| `role` | `primary` / `secondary` |
| `source` | `header` (из заголовка файла), `preset` (пресет Cu Kα1/Kα2), `user` |

Правила:

* `"Из заголовка"` — берётся **единственная** длина волны из файла; наличие
  `Monochromator: ON` **не** означает, что на детекторе одна линия.
* Пресет дублета по умолчанию: **1,5406 Å** и **1,5444 Å**, отношение
  `I(Kα2)/I(Kα1) ≈ 0,5`, обе редактируются.
* Старые конфиги с `wavelength_A` открываются как одночастотные:
  `{"components": [{"wavelength_A": <значение>, "intensity_ratio": 1.0}]}`.

## 2. Фон (`background`)

```json
{"kind": "background",
 "method": "polynomial|snip|fft_savgol|manual",
 "params": {"…": "параметры метода"},
 "anchors": [{"two_theta_deg": 12.4, "intensity": 95.0, "manual": true}],
 "spline": {"kind": "cubic|pchip|linear", "boundary": "clamp|extrapolate"},
 "applied": true,
 "source": "calculated|manual"}
```

* `anchors` — опорные точки ручного фона; между ними считается сплайн с
  **явно записанным** способом интерполяции и поведением на границах.
* `source` фиксирует, был фон посчитан программой или задан пользователем.
* Каждое вычитание фона использует **исходные** интенсивности профиля.

## 3. Пики (`peaks`)

```json
{"kind": "peaks",
 "peaks": [{"index": 0, "two_theta_deg": 27.3667, "intensity": 7166.4,
            "area": 148.2, "fwhm_deg": 0.1543,
            "d_A": 3.25621, "snr": 51.1,
            "source": "detected|manual",
            "fwhm_source": "detected|manual"}]}
```

* `fwhm_deg` — ширина **в градусах 2θ** (не в градусах θ).
* **Значимость пика** (`prominence`) считается по **дну склона**: от вершины
  идём влево и вправо, пока сигнал убывает; дно — самая низкая точка спуска,
  спуск заканчивается, как только сигнал начал расти. Значимость = высота
  вершины − max(дно слева, дно справа). Правило общее для Python-конвейера и
  ядра C++ (реализации обязаны давать одинаковые числа); отличие от
  `scipy.signal.peak_prominences` (там дно ищется по краям массива) зафиксировано
  намеренно: у scipy слабые шумовые пики получают завышенную значимость.
* **Локальный базис** для FWHM: сначала оценивается дно по склонам, затем
  берётся минимум сигнала в окне «границы половины высоты ± 3 точки», но не
  выше уровня «вершина − значимость»; половина высоты отсчитывается от этого
  базиса, границы — интерполяцией по пересечениям уровня с сигналом.
* Ручная правка сохраняет `source: "manual"`; при повторном поиске пиков
  ручные пики **не теряются**, а переиспользуются (см. ниже).
* `area` — интегральная площадь; для `detected` — измеренная, для `manual` —
  заданная пользователем.

## 4. Эталонная фаза (`reference`)

```json
{"kind": "reference",
 "phase_id": "SYN-NACL",
 "name": "…", "formula": "NaCl",
 "source": "reference_db:COD|SYNTHETIC|USER",
 "cell": {"a": 5.64, "b": 5.64, "c": 5.64, "alpha": 90, "beta": 90, "gamma": 90,
          "volume_A3": 179.4},
 "space_group": {"number": 225, "symbol": "F m -3 m"},
 "reflections": [{"hkl": [1,1,1], "two_theta_deg": 27.3667, "d_A": 3.25621,
                  "intensity": 100.0, "multiplicity": 8}],
 "rir": {"value": 100.0, "source": "powcod|structure|relative",
         "note": "I/Ic относительно корунда"}}
```

* `rir` — **коэффициент рассеяния** (межфазный, I/Ic к корунду). Относительные
  внутрифазовые интенсивности **никогда** не пишутся в `rir`; для них отдельное
  поле `intensity_type: "relative"`.
* `rir` может быть `null` с причиной (`"в базе нет коэффициента рассеяния"`).
* Эту же структуру получает и файл CIF: команда
  `xrd-core cif --input ФАЙЛ.cif --out ФАЙЛ.json` пишет `kind: "reference"`
  (контракт §4), а с `--phases-out` — ещё и список фаз в формате команд
  `refine` и `rank`.
* В блоке `scattering` файла CIF ядро пишет `mu_over_rho` (массовый
  коэффициент поглощения, см²/г, по таблице NIST XCOM) и
  `absorption_correction` = 1 / (1 + μ/ρ). Если формулу разобрать не удалось,
  `mu_over_rho` — `null`, а рядом `mu_over_rho_reason` с причиной.

## 5. Активные фазы и уточнение (`refinement`)

```json
{"kind": "refinement",
 "method": "le_bail|pawley",
 "input": {"kind": "smoothed|corrected", "column": "intensity_detection"},
 "weights_scheme": "unit|poisson|counts",
 "n_observations": 4501, "n_independent_parameters": 7,
 "metrics": {"Rp": 0.0157, "Rwp": 0.0203, "Rexp": null, "GOF": null,
             "chi2": null, "chi2_red": null, "SSE": 49387.67, "RMSE": 3.31},
 "metrics_reasons": {"Rexp": "Недоступно: в файле отсутствуют σ и подтверждённая модель неопределённостей",
                     "GOF": "Недоступно: …", "chi2": "Недоступно: …"},
 "optimizer": {"status": "converged|limit|failed", "n_iterations": 7,
               "n_function_evals": 8, "stop_reason": "xtol",
               "message": "…", "parameters_at_bounds": []},
 "cells": [{"phase_id": "SYN-NACL", "a": 5.63992, "status": "refined",
            "n_refined": 8, "uncertainties": {"a": null}}],
 "phases": [{"phase_id": "SYN-NACL", "w_percent": 70.42,
             "quant_method": "rir", "quant_status": "ok",
             "quant_reason": null, "rir": 100.0, "scale": 1.74879}],
 "quantification": {"mode": "rir", "measure": "area",
                    "scale_fit": "least_squares", "denominator": 0.017494,
                    "denominator_definition": "сумма включённых кристаллических фаз (с известным коэффициентом рассеяния)",
                    "basis": "Хилл—Хоуард: w_i ∝ S_i / RIR_i, где RIR — коэффициент рассеяния в соглашении I/Ic (корунд = 100)",
                    "complete": true, "rir_sources": ["structure"],
                    "notes": []}
}
```

Правила:

* `weights_scheme` для `.mdi` — **`unit`** (`wᵢ = 1`); тогда `Rwp` и
  `ΣwΔI²` считаются, а `χ²`, `χ²red`, `Rexp`, `GOF` — `null` с причиной.
* `stop_reason` — машинное имя (`xtol`, `ftol`, `gtol`, `max_iter`,
  `no_improvement`), `message` — исходный текст оптимизатора. Подпись в
  отчёте **не должна** подменять исходную причину: если локализованная причина
  и исходное сообщение расходятся (например `gtol` против `xtol`), показываются
  оба, а расхождение фиксируется отдельной строкой.
* `w_percent` может быть `null` с `quant_reason` — например
  `"в базе эталонов нет коэффициента рассеяния (I/Ic) для этой фазы"`.
* `w_percent` — массовая доля фазы в сумме включённых кристаллических фаз,
  `scale` — масштабный коэффициент фазы (МНК-подгонка уточнённых площадей
  отражений к эталонным интенсивностям). Формула: `w_i ∝ S_i / RIR_i`.
  Блок `quantification` описывает метод целиком: `measure` — что считалось
  масштабным коэффициентом (`area` — площади уточнения Le Bail), `complete` —
  у всех ли фаз известен коэффициент рассеяния, `rir_sources` — источники
  коэффициентов, `notes` — предупреждения (например, о разных источниках
  коэффициентов).

## 6. Оценка кандидата (`candidate`)

```json
{"kind": "candidate",
 "phase_id": "SYN-QZ", "name": "…", "formula": "…", "source": "…",
 "score": 71.7,
 "decision": "recommended|active|rejected|ambiguous",
 "decision_reason": "улучшение Rwp 4,1 п.п. при 3 новых объяснённых линиях",
 "trial": {"rwp_before": 0.167, "rwp_after": 0.126,
           "delta_rwp": 0.041, "delta_rwp_percent_points": 4.1,
           "n_newly_explained": 3, "n_matched": 8, "n_exclusive": 2},
 "unmatched_ref": [{"hkl": [2,0,0], "two_theta_deg": 31.7, "intensity": 60.0}],
 "unmatched_obs": [{"two_theta_deg": 40.12, "intensity": 120.0}],
 "status": "evaluated|excluded",
 "exclusion_reason": null}
```

Правила:

* Решение выносится **по улучшению совместной подгонки**, а не только по score
  совпадения линий; у каждого кандидата хранится `rwp_before`/`rwp_after` при
  **одинаковых** маске, диапазоне 2θ, модели фона, спектре и схеме весов.
* `decision: "ambiguous"` — улучшение ниже порога либо перераспределение
  интенсивности между перекрывающимися линиями; причина обязательна.
* Для отклонённых кандидатов `unmatched_ref` и `unmatched_obs` заполняются
  так же, как для рекомендованных.
* Если кандидат исключён **до** сопоставления, `status = "excluded"`,
  числовые поля — `null`, `exclusion_reason` — конкретная причина.

## 7. Совместимость

* Старый конфиг (`preprocess`, `refine`, `analyze`) читается без изменений;
  новые поля (`wavelength.components`, `background.anchors`, `peaks`) —
  **аддитивные**, старые файлы читаются с их отсутствием как с `null` + причина.
* Старые выходные файлы (`fit.csv`, `phases.csv`, `reflections.csv`,
  `matched_lines.csv`, `analysis.json`, `candidates.json`) сохраняют
  прежние названия колонок; новые колонки добавляются в конец и не ломают
  потребителей.
* Файл проекта образца (`project.json`, раздел 8) — **дополнительный** файл:
  его отсутствие не считается ошибкой, все результаты конвейера читаются
  как прежде.

## 8. Файл проекта образца (`project.json`)

Ручные правки в нативном окне (опорные точки фона, настройки сплайна,
ручные пики) хранятся в файле проекта образца рядом с результатом:

```
<каталог результата образца>/project.json
```

Файл создаётся при первом сохранении правки; если его нет, результаты
читаются как обычно. Формат:

```json
{
 "schema": "xrdtoolkit/2",
 "kind": "project",
 "sample_id": "demo-mix-70-30-04740e6f",
 "created_utc": "2026-12-02T21:30:00+00:00",
 "updated_utc": "2026-12-02T21:40:12+00:00",
 "background": {
  "method": "manual",
  "source": "manual",
  "anchors": [{"two_theta_deg": 24.975, "intensity": 444.1}],
  "spline": {"kind": "pchip", "boundary": "clamp"},
  "applied": true
 },
 "peaks": [{"index": 0, "two_theta_deg": 27.37, "intensity": 7141.3,
             "area": 512.7, "fwhm_deg": 0.401, "d_A": 3.25593,
             "snr": 51.1, "source": "manual", "fwhm_source": "manual"}]
}
```

Правила:

* `background.anchors` — опорные точки ручного фона в градусах 2θ и в
  интенсивностях; между ними фон считается сплайном `spline.kind`
  (`linear`, `pchip`, `cubic`) с поведением `spline.boundary` (`clamp` —
  крайнее значение держится, `extrapolate` — крайний отрезок продолжается).
* `background.source` — `manual`, если фон задан опорными точками, иначе
  `calculated` (фон посчитан программой).
* `peaks` — только **ручные** пики (`source = "manual"`,
  `fwhm_source = "manual"`): найденные программой пики не записываются —
  они пересчитываются и переиспользуются при следующем поиске.
* `fwhm_deg` — ширина в градусах 2θ (как и в разделе 3).
* Правка фона или пиков делает прежнее уточнение **устаревшим**: файл
  уточнения не переписывается, окно показывает предупреждение
  «уточнение устарело — пересчитайте».
