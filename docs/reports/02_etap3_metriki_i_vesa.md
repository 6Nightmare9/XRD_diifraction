# C_metrics — отчёт по этапу 3 (метрики качества уточнения)

Зона: `core/src/metrics.cpp`, `core/include/xrd/metrics.hpp`, `core/src/engine.cpp`,
`core/include/xrd/engine.hpp`, `core/src/cli.cpp`, `core/tests/test_metrics.cpp`,
`core/tests/test_engine.cpp`, новый `core/tests/test_metrics_contract.cpp`.

## 1. Главное: одна реализация определений метрик

Формулы метрик теперь определены ровно в одном месте — `core/include/xrd/metrics.hpp`,
функция `xrd::computeMetricsCore()`. Её вызывают и команда `metrics`,
и движок полнопрофильного уточнения (`Engine::run()`), поэтому отчёты не могут
разойтись. Реализация в заголовке (inline) — сознательно: `xrdcore_engine`
(движок) и `xrdcore` (команда `metrics`) не должны зависеть друг от друга,
иначе получился бы циклический линковочный граф.

Определения (N — число точек, P — число независимых параметров, wᵢ — вес точки,
σᵢ — стандартная неопределённость, ΔIᵢ = Iнабл,i − Iрасч,i):

| величина | формула |
|---|---|
| `SSE` | Σ ΔIᵢ² (без весов) |
| `RMSE` | √(SSE / N) |
| `weighted_SSE` | Σ wᵢ ΔIᵢ² (с весами фактического уточнения) |
| `Rp` | Σ\|ΔIᵢ\| / Σ\|Iнабл,i\| |
| `Rwp` | √(weighted_SSE / Σ wᵢ Iнабл,i²) |
| `χ²` | Σ (ΔIᵢ / σᵢ)² (при wᵢ = 1/σᵢ² совпадает с `weighted_SSE`) |
| `χ²red` | χ² / (N − P) |
| `Rexp` | √((N − P) / Σ wᵢ Iнабл,i²) |
| `GOF` | Rwp / Rexp |

**Изменение смысла поля `SSE`:** в старой `computeMetrics()` значение `SSE` было
взвешенной суммой (ΣwΔI²), в движке — невзвешенной. Теперь везде `SSE` — это
невзвешенная сумма (как в ТЗ), а взвешенная вынесена в новое аддитивное поле
`weighted_SSE`. Для единичных весов значения совпадают, для схемы 1/σ² различаются
(в отчёте CLI это видно: SSE = 20, weighted_SSE = 8 в численном эталоне).

**Исправлены определения, расходившиеся с ТЗ:**

* `Rexp` в движке считался как √((N−P)/N · Σw·σ² / Σw·I²) — теперь единая формула
  √((N−P)/Σw·I²) (для схем 1/σ² и 1/Var(I) это то же самое, но определение одно);
* `GOF` в `computeMetrics()` был равен `χ²red` — теперь `GOF = Rwp / Rexp`;
* `Rexp` в `computeMetrics()` считался как √((N−P)/χ²) — теперь по знаменателю Σw·I².

## 2. Сверка угловых сеток (п. 2 ТЗ)

Добавлена `xrd::checkAngleGrids()` (в `core/include/xrd/metrics.hpp`): сверяет угловые
координаты наблюдаемого профиля, расчётного профиля и отдельного файла σ.
Совпадения числа строк недостаточно: при расхождении возвращается индекс первой
расходящейся точки и её углы, а команда `metrics` завершается с кодом 1 и понятным
сообщением.

```
$ xrd-core metrics --observed observed.txt --calculated calculated_shift10.txt --params 1
Ошибка: угловые сетки профилей не совпадают — расхождение угловых сеток: точка 0 —
наблюдаемый угол 10.000000°, расчётный угол 20.000000° (расхождение 10.000000°,
допуск 0.000001°)
$ echo $?
1
```

Допуск настраивается ключом `--angle-tolerance` (по умолчанию 1e-06 ° 2θ).
При успешной сверке в отчёте появляется блок `angle_grids`
(`status`, `tolerance_deg`, `n_points`, `sigma_checked`).

## 3. Веса, σ и статистика (п. 3–5 ТЗ)

* Команда `metrics`: при известных σ веса уточнения = 1/σᵢ² (как в движке), иначе
  единичные. Схему можно задать явно: `--weights auto|unit|poisson_from_sigma`.
  Запрошенная схема без σ — ошибка, а не молчаливая подмена.
* Движок: при известных σ оптимизатор получает wᵢ = 1/σᵢ² (это было и раньше),
  при счётчиках — 1/Var(Iᵢ), иначе единичные. Фактическая схема весов теперь
  возвращается в результате (`RefineResult::weights_scheme`) и пишется в отчёт
  вместе с подписью; расхождение с запрошенной схемой объясняется в
  `weights_scheme_note`.
* **Важно (исправление пути данных):** команда `refine` теперь передаёт в движок
  столбец σ из входного файла. Раньше σ всегда передавался как `nullptr`, то есть
  столбец σ в данных не влиял ни на веса уточнения, ни на статистику.
* Проверяются: положительность и конечность σ, знаменатели Rp и Rwp (при нуле —
  `null` + причина), число степеней свободы N − P (при N ≤ P приведённые величины
  недоступны с причиной, а χ² как сумма остаётся доступной).

По умолчанию для SrW N5 (`.mdi` без σ) — единичные веса: `SSE`, `RMSE`, `Rp`, `Rwp`
с подписью схемы весов, а `χ²`, `χ²red`, `Rexp`, `GOF` — `null` с объяснением
отсутствия подтверждённой модели неопределённостей.

## 4. Оптимизатор (п. 6 ТЗ)

В `OptimizerInfo` добавлены (аддитивно): `stop_reason_label`, `label_matches_message`,
`label_discrepancy`, `stop_criterion`, `stop_value`, `stop_threshold`, `xtol`, `ftol`,
`gtol`. Движок фиксирует фактическое условие остановки (что измерялось и с каким
порогом) в момент остановки:

* `gtol` → `‖∇F‖∞ = … < gtol = …`;
* `xtol` → `‖Δx‖ = … < xtol·(xtol + ‖x‖) = …`;
* `ftol` → `|ΔF| = … < ftol·F = …`;
* `max_iter` → `число итераций N достигло предельного M`;
* `no_improvement` → `λ = … > 1e+14 (демпфирование исчерпано)`.

Соответствие подписей исходному сообщению движка проверяется функцией
`stopReasonMatchesMessage()`: для `xtol`/`ftol`/`gtol` в исходном сообщении должен
присутствовать тот же машинный токен. При расхождении показываются и подпись, и
исходное сообщение, а расхождение фиксируется в `label_discrepancy` (подпись
исходную причину не подменяет). Статус, `stop_reason`, `message`, `n_iterations`,
`n_function_evals` и `parameters_at_bounds` выводятся, как и раньше.

## 5. Численный тест (п. 7 ТЗ) — `core/tests/test_metrics_contract.cpp`

Все значения — из прямого запуска CLI на файлах с 3 точками
(`Iнабл = [10, 20, 30]`, `Iрасч = [8, 16, 30]`, `σ = [1, 2, 1]`, `P = 1`, одинаковые
угловые сетки 10/20/30°):

| величина | ожидается | получено |
|---|---|---|
| `SSE` | 20 | **20** |
| `weighted_SSE` | 8 | **8** |
| `RMSE` | √(20/3) = 2,581988897471611 | **2,581988897471611** |
| `Rp` | 6/60 = 0,1 | **0,1** |
| `χ²` | 8 | **8** |
| `χ²red` | 4 | **4** |
| `Rexp` | √(2/1100) = 0,04264 | **0,04264014327112209** |
| `GOF` | 2 | **2** |
| `Rwp` | √(8/1100) | **0,08528028654224418** |

Отдельные проверки (тесты `metrics_contract_*`):

* **идеальное совпадение**: `SSE = 0`, `RMSE = 0`, `Rp = 0`, `Rwp = 0`, `χ² = 0`,
  `χ²red = 0`, `GOF = 0`; `Rexp = 0,04264014327112209` (не зависит от невязок);
* **N ≤ P** (`P = 3`): `n_degrees_of_freedom = 0`, `χ²red`/`Rexp`/`GOF` — `null`,
  причины: «недоступно: число степеней свободы (N − P) не положительно: N=3, P=3»;
  `χ² = 8` остаётся доступным (это сумма, деления на N−P нет);
* **без σ**: единичные веса, `SSE = 20`, `RMSE = 2,581988897471611`, `Rp = 0,1`,
  `Rwp = 0,11952286093343936`, `weighted_SSE = 20`; `χ²`, `χ²red`, `Rexp`, `GOF` —
  `null` с причиной «недоступно: в файле отсутствуют неопределённости
  интенсивностей (σ)»;
* **неположительное σ** (σ = [1, 0, 1]): статистические величины недоступны,
  `SSE = 20` считается;
* **расчётная сетка сдвинута на 10°**: `checkAngleGrids` → `ok = false`,
  `index = 0`, наблюдаемый угол 10°, расчётный 20°, расхождение 10°, и текст ошибки
  содержит индекс и оба угла;
* **движок и команда считают одно и то же**: метрики `RefineResult` совпадают с
  `computeMetricsCore()` на тех же данных (Rwp, Rp, SSE, RMSE, χ², Rexp, GOF —
  с точностью 1e-9 и выше);
* **неоднородные σ меняют сам результат подгонки** (см. ниже).

### Неоднородные σ и результат подгонки

Pawley-подгонка с единственным свободным параметром (площадь группы) сверена с
аналитическим решением взвешенного МНК, вычисленным по профилю, который вернул
движок: уточнение попадает в оптимум своих весов (расхождение < 0,1 %).
Результаты двух уточнений одного и того же профиля (фон 20, линия 111 при 27,37°
площадью 120, «плечо» при 26,50° площадью 30; сетка 10–40° с шагом 0,02°):

| схема весов | площадь (оптимум МНК) | Rwp |
|---|---|---|
| σ = 1 везде | 120,3491385833 | 0,1797154997 |
| σ = 0,05 в вершине «плеча» (точка 825) | 125,0866896327 | 0,7149130274 |

Разница площадей **3,94 %** — смена весов действительно меняет результат подгонки,
а не только отчётные числа.

## 6. Изменённые файлы

| файл | что изменено |
|---|---|
| `core/include/xrd/metrics.hpp` | общая реализация метрик (`computeMetricsCore`), сверка угловых сеток (`checkAngleGrids`), новые поля `QualityMetrics` (`weighted_SSE`, `has_chi2_red`, `chi2_red_reason`, `n_degrees_of_freedom`, `weights_scheme`, `weights_scheme_label`, `sigma_reason`, `size_reason`, `weights_reason`, `Rp_reason`, `Rwp_reason`, `sum_weighted_observed_sq`) |
| `core/src/metrics.cpp` | публичная `computeMetrics()` — тонкая обёртка над общей реализацией |
| `core/include/xrd/engine.hpp` | `struct Metrics` теперь наследует `QualityMetrics` (поля и публичные имена сохранены); `OptimizerInfo` и `RefineResult` дополнены аддитивными полями |
| `core/src/engine.cpp` | метрики считаются общей функцией; веса/схема весов фиксируются и объясняются; условие остановки и сверка подписи с сообщением; пороги оптимизатора в отчёте |
| `core/src/cli.cpp` | команда `metrics`: сверка сеток, схема весов, новые поля и причины; команда `refine`: σ из файла → веса уточнения, фактическая схема весов, расширенный блок optimizer |
| `core/tests/test_metrics.cpp` | проверки разделения `SSE`/`weighted_SSE`, схемы весов, знаменателя Rwp |
| `core/tests/test_engine.cpp` | проверки блока оптимизатора (статус, условие остановки, согласованность подписи с сообщением, пороги) и схемы весов |
| `core/tests/test_metrics_contract.cpp` | **новый**: 8 контрактных тестов (численный эталон и его варианты) |
| `core/CMakeLists.txt` | одна строка: подключение `tests/test_metrics_contract.cpp` к цели `xrdcore_tests` |

**Выход за пределы зоны:** `core/CMakeLists.txt` не входил в список моих файлов, но
новый тест без регистрации в цели не собирается — добавлена ровно одна строка в
список исходников `xrdcore_tests`. Других чужих файлов не менял.

## 7. Проверки

```
$ cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j      # без ошибок и предупреждений
$ ./build/core/xrdcore_tests        → 103 теста, 0 провалов (было 93; +8 контрактных, +2 в существующих файлах)
$ ./build/core/engine/xrdcore_engine_tests → «Проверки движка уточнения пройдены»
$ cd build/core && ctest --output-on-failure → 100% tests passed, 0 failed out of 2
$ ./.venv/bin/python -m pytest tests/test_refine.py tests/test_cli.py tests/test_sigma_absent.py -q
                                  → 30 passed in 140.02s
```

Сборка Qt-цели (`xrdtoolkit-qt`) проходит без изменений: поля `xrd::Metrics`
доступны как раньше (наследование сохраняет все прежние имена).

Команды CLI, проверенные вручную на файлах из `/workspace/scratch`:

```
$ xrd-core metrics --observed cmetrics_observed.txt --calculated cmetrics_calculated.txt --params 1
    SSE 20, weighted_SSE 8, RMSE 2,581988897471611, Rp 0,1, Rwp 0,08528028654224418,
    chi2 8, chi2_red 4, Rexp 0,04264014327112209, GOF 2, weights_scheme poisson_from_sigma
$ xrd-core metrics --observed cmetrics_observed_nosigma.txt --calculated cmetrics_calculated.txt --params 1
    SSE 20, weighted_SSE 20, Rwp 0,11952286093343936, chi2/chi2_red/Rexp/GOF = null + причины,
    weights_scheme unit (подпись «единичные веса (wᵢ = 1)»)
$ xrd-core metrics … --params 3        (N = P)
    chi2 8, chi2_red/Rexp/GOF = null, причина «N=3, P=3»
$ xrd-core metrics --observed … --calculated … --sigma cmetrics_sigma.txt --params 1
    те же числа, что и при столбце σ в наблюдаемом файле; angle_grids.sigma_checked = true
$ xrd-core metrics --observed … --calculated … --weights unit
    Rwp 0,11952286093343936 (единичные веса), chi2 8 (по σ), Rexp 0,03779644730092272, GOF 3,1622776601683795
$ xrd-core metrics … --weights bogus    → ошибка, код 1
$ xrd-core refine --input legacy_mdi/examples/SrW_N5_synthetic.mdi --phases examples/models/model_nacl.json
    weights_scheme unit; SSE 135626232,31936926; RMSE 173,58705779504757;
    Rwp 0,30625553016661633; Rp 0,08935697730367284; chi2/chi2_red/Rexp/GOF = null + причины;
    optimizer: status converged, stop_reason ftol, n_iterations 7, n_function_evals 19,
               message «выполнено условие сходимости по изменению целевой функции (ftol)»,
               stop_criterion «|ΔF| = 0,193978 < ftol·F = 0,678131», parameters_at_bounds []
$ xrd-core refine --input <профиль со столбцом σ> --phases examples/models/model_nacl.json
    weights_scheme poisson_from_sigma; chi2 7572,666356829252 = weighted_SSE;
    chi2_red 1,081809479547036; Rexp 0,04195752907490075; GOF 1,0401007064448309 = Rwp/Rexp;
    Rwp 0,0436400556314838
$ xrd-core refine --weights poisson_from_sigma --input <файл без σ>  → ошибка, код 1
$ xrd-core profile --input cmetrics_srw_n5_replica.txt   → 4501 точка, 5–95°, шаг 0,02°, σ нет
```

Числа по реплике реального SrW N5 — в разделе 8.

## 8. Реальный файл SrW N5 (реплика)

Файл `SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi` (4501 точка, 2θ 5–95°,
шаг 0,02°, длина волны 1,54184 Å, столбца σ нет, хвост `-1 0 0`) **текущее ядро
прочитать не может** — импорт `.mdi` в формате этого прибора чинит субагент B:

```
$ xrd-core profile --input "…/SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi"
Ошибка: не удалось прочитать профиль — в теле файла не найдено ни одной интенсивности
(возможно, файл повреждён или это не .mdi)
```

Поэтому проверка на реальных данных выполнена на **реплике**: те же 4501 интенсивностей
файла, перенесённые без изменений в текстовый профиль с тем же угловым шагом
(5 + 0,02·i), хвост `-1 0 0` исключён. Реплика: `/workspace/scratch/cmetrics_srw_n5_replica.txt`
(вне репозитория — артефакт проверки, в поставку не входит). Ядро читает реплику так же,
как настоящий файл:

```
$ xrd-core profile --input cmetrics_srw_n5_replica.txt
    n_points 4501, two_theta_range_deg [5, 95], step_deg 0.02, uniform true, sigma null
    sigma_reason: «в файле отсутствует столбец неопределённостей (σ)»
```

Команда `metrics` по реплике реального образца (единичные веса по умолчанию):

```
$ xrd-core metrics --observed cmetrics_srw_n5_replica.txt --calculated cmetrics_srw_n5_replica.txt --params 0
    Rp 0, Rwp 0, SSE 0, RMSE 0, weighted_SSE 0, n_observations 4501, n_degrees_of_freedom 4501
    weights_scheme «unit», подпись «единичные веса (wᵢ = 1)»
    Rexp, GOF, chi2, chi2_red = null; причины:
      «недоступно: в файле отсутствуют неопределённости интенсивностей (σ)»
    angle_grids: status «совпадают», n_points 4501, sigma_checked false
```

Уточнение по реплике реального файла (`refine`, модель-заглушка SYN-NACL — CIF фазы
Co₃O₄/SrCo₂Fe₁₆O₂₇ в моей копии нет, поэтому Rwp и Rp здесь не физический результат
образца, а проверка работы метрик на реальных 4501 точках):

```
    Rp 0,45016426647211155, Rwp 0,7915655671006616
    SSE 28882943,327571947, RMSE 80,10621604639496, weighted_SSE 28882943,327571947
    weights_scheme «unit» (единичные веса), chi2/chi2_red/Rexp/GOF = null + причины
    optimizer: status converged, stop_reason gtol,
               message «выполнено условие сходимости по градиенту (gtol)»,
               stop_reason_label «сходимость по градиенту целевой функции (gtol)»,
               label_matches_message true, n_iterations 4, n_function_evals 9,
               stop_criterion «‖∇F‖∞ = 0 < gtol = 1e-08»,
               parameters_at_bounds ["SYN-NACL.fwhm_deg (max)"]
```

Этот прогон заодно проверил другую ветвь условия остановки (`gtol`, тогда как на
синтетическом SrW N5 — `ftol`): подпись и исходное сообщение движка совпадают в обоих
случаях.

**Честная оговорка:** числа выше получены на реплике реального файла (данные и сетка
— реальные, отличается только формат входа), потому что импорт `.mdi` этого прибора в
ядре ещё не работает. После интеграции импорта те же команды нужно повторить на
самом `.mdi`.

## 9. Совместимость

* Публичные сигнатуры `xrd::computeMetrics(...)` и `xrd::refinePattern(...)` не
  изменены; поля `xrd::QualityMetrics` и `xrd::Metrics` только дополнены.
  `struct Metrics` теперь наследует `QualityMetrics` — все прежние обращения
  (`metrics.Rwp`, `metrics.has_chi2`, `metrics.chi2_red`, `…_reason`) остаются
  рабочими.
* В JSON сохранены все прежние поля: `metrics` (`Rp`, `Rwp`, `SSE`, `RMSE`, `Rexp`,
  `GOF`, `chi2`, `chi2_red`), `metrics_reasons`, `weights_scheme`,
  `n_observations`, `n_independent_parameters`, `sigma_reason`, `config`;
  в `refinement` — `w_percent`, `quant_method`, `quant_status`, `quant_reason`,
  `rir_source`, `scale` и блок `quantification` (`mode`, `measure`, `scale_fit`,
  `denominator`, `denominator_definition`, `basis`, `complete`, `rir_sources`,
  `notes`) — проверено на реальном прогоне `refine` по SrW N5.
* Новые поля аддитивные: `weighted_SSE`, `n_degrees_of_freedom`,
  `weights_scheme_label`, `weights_scheme_requested`, `weights_scheme_note`,
  `angle_grids`, `optimizer.stop_reason_label`, `optimizer.label_matches_message`,
  `optimizer.label_discrepancy`, `optimizer.stop_criterion`,
  `optimizer.stop_value`, `optimizer.stop_threshold`, `optimizer.tolerances`,
  `metrics_reasons.chi2_red`, `metrics_reasons.Rp`, `metrics_reasons.Rwp`.

## 10. Что осталось непроверенным / что требует других зон

1. **Windows не проверялась** — сборка и тесты только в песочнице (Debian 12, Linux),
   как и требует ТЗ.
2. **`qt/src/core_bridge.cpp` (зона другого субагента)**: в `metricsText()` χ² и χ²red
   печатаются по признаку `metrics.has_chi2`. Новое поле `has_chi2_red`
   отделяет χ² от χ²red: при N ≤ P χ² = 8 доступно, а χ²red не определено —
   текущий код окна напечатает «χ²red = 0». Нужна правка в одну строку:
   печатать χ²red только при `metrics.has_chi2_red`, иначе «χ²red: недоступно — <причина>`.
   Файл я не менял (вне моей зоны).
3. **`core/src/profile.cpp` (зона другого субагента), замечание:** заголовок текстового
   профиля распознаётся только если первый столбец не разбирается как число.
   Заголовок `2theta intensity sigma` не распознаётся (`parseDouble` разбирает
   «2theta» как 2), и столбец σ молча теряется; работает `angle intensity sigma`
   или `#`-комментарий без разбора имён. Это не мой файл — не менял.
4. **Схема весов по запросу.** По ТЗ (п. 4) при известных σ оптимизатор обязан
   получить wᵢ = 1/σᵢ², поэтому наличие σ важнее запрошенной схемы:
   `--weights unit` вместе со столбцом σ не отключает веса 1/σ² — расхождение
   фиксируется в `weights_scheme_note`. Явно запрошенная схема
   `poisson_from_sigma` без столбца σ — ошибка (код 1).
   Для `RefineConfig::weights_scheme` учтено, что значение по умолчанию `unit`
   неотличимо от явно заданного; тест `sigma_weights_give_statistics`
   (`core/tests/test_refine_engine.cpp`, не мой файл) требует, чтобы σ давал
   статистические величины при `weights_scheme = "unit"` — это поведение
   сохранено.
5. **`χ²` при N ≤ P** оставлен доступным (это сумма, а не отношение). Если по
   общему контракту χ² должен быть `null` вместе с χ²red — это правится одной
   строкой в `computeMetricsCore` (ветка `degrees <= 0`).
6. **Контрактный документ** `docs/CONTRACTS_RU.md` (не мой файл) не обновлён: в нём
   ещё нет `weighted_SSE`, `n_degrees_of_freedom`, `weights_scheme_label`,
   `angle_grids`, `optimizer.stop_criterion` и расширенного списка причин.
   Пример в документе показывает `SSE: 49387.67` при единичных весах — это значение
   не изменилось.
7. **Проверка пути «файл → отчёт» для Python-окна** не выполнялась: окно использует
   собственные вычисления на Python, а не ядро; CLI-путь проверен полностью.
8. **Настоящий `.mdi` реального SrW N5 не прочитан ядром** (импорт этого формата
   чинит субагент B) — числа в разделе 8 получены на реплике с реальными
   интенсивностями и тем же угловым шагом. После интеграции импорта команды
   `profile`/`metrics`/`refine` нужно повторить на самом файле; код метрик при этом
   не меняется.
