# D_metrics — отчёт по этапу 4 (единый расчёт метрик и разностной кривой)

Зона: `core/include/xrd/metrics.hpp`, `core/src/metrics.cpp`, `core/src/engine.cpp`,
`core/include/xrd/engine.hpp`, `core/src/cli.cpp`, `core/tests/test_metrics_contract.cpp`,
`qt/src/core_bridge.cpp`, `qt/src/core_bridge.hpp`, `qt/src/plotpanel.cpp`,
`qt/src/plotpanel.hpp`, `qt/src/mainwindow.cpp`, `qt/CMakeLists.txt`,
новые `qt/tests/metrics_contract_gui.cpp` и `qt/tests/run_metrics_contract.sh`,
`docs/CONTRACTS_RU.md`, `docs/DEFECTS_RU.md`.

Ранжирование фаз и теорию не трогали: файлы ранжирования (`core/src/ranking.cpp`,
`core/include/xrd/ranking.hpp`) и теории (`core/src/theory.cpp`) не изменялись.

## 1. Что стало единым

Остаток и все метрики считаются по **одному и тому же набору точек** — это точки
профиля, переданные в уточнение (после маски и окна 2θ):

```
ΔIᵢ = Iнабл,i − Iрасч,i,   Iнабл,i = Iсигнал,i + Δфона,i,
                               Iрасч,i = Iмодель,i + Δфона,i
```

* `Δфона,i` — фон, вычтенный на этапе предобработки; в режиме «фон в модели» он
  равен нулю, и фон **входит в Icalc** аддитивно, а из Icalc не вычитается;
* `SSE`, `RMSE`, `Rp` считаются по тому же набору точек;
* шкала R-факторов (Iнабл = Iсигнал + Δфона) названа в отчёте явно:
  `metrics.r_factor_scale`;
* число точек, число независимых параметров и степени свободы —
  `point_set`, `metrics.n_observations`, `metrics.n_independent_parameters`,
  `metrics.n_degrees_of_freedom`.

Определения метрик по-прежнему живут в одном месте (`xrd/metrics.hpp`,
`computeMetricsCore`); окно и командная строка вызывают её через движок
(`xrd::ranking::fit` → `xrd::refinePattern`), поэтому расхождений быть не может.

## 2. Таблица «задача → файл → функция → проверка»

| Задача ТЗ | Файл | Функция | Проверка |
|---|---|---|---|
| 1. Единый набор точек, маска, веса, шкала | `core/include/xrd/metrics.hpp`, `core/src/engine.cpp` | `computeMetricsCore`, `Engine::run` | `metrics_contract_residual_and_metrics_same_points`; блок `point_set` в отчёте |
| 1. Фон в модели виден в отчёте | `core/src/engine.cpp`, `core/src/cli.cpp`, `qt/src/core_bridge.cpp` | `Engine::run`, `commandRefine`, `exportReport` | Блок `input` (`background_in_calculated`) в обоих отчётах |
| 2. GUI ↔ CLI: одинаковые остатки и метрики | `qt/src/core_bridge.cpp`, `core/src/cli.cpp` | `exportReport`, `commandRefine` | `qt/tests/metrics_contract_gui.cpp` (сверка 13 полей + причин) |
| 3. Веса, weighted_SSE, χ², χ²red, Rwp, Rexp, GOF, N/P/dof | `core/include/xrd/metrics.hpp` | `computeMetricsCore` | `metrics_contract_small_array_reference`, `metrics_contract_gof_equals_rwp_over_rexp` |
| 3. Явное различение схем весов и целевой функции | `core/src/engine.cpp`, `core/src/metrics.cpp` | `Engine::buildWeights`, `weightsNoteForReport` | Блок `objective` в отчёте; `metrics_contract_unit_weights_block_statistics` |
| 4. GOF = Rwp/Rexp и GOF² = χ²red | `core/include/xrd/metrics.hpp` | `computeMetricsCore` | `metrics_contract_gof_equals_rwp_over_rexp`, `metrics_contract_poisson_counts_weights_are_consistent` |
| 5. Для .mdi без σ — Rp и RMSE, χ² «Недоступно» | `qt/src/core_bridge.cpp`, `core/src/engine.cpp` | `metricsText`, `Engine::run` | Раздел 6 проверки окна; снимок окна |
| 5. Пуассоновская оценка — только по явному выбору | `core/src/cli.cpp`, `core/src/engine.cpp` | `refineConfig`, `Engine::buildWeights` | `--counts` / `--weights poisson_from_counts`; оговорка в `uncertainty.note` |
| 6. JSON: null + причина | `core/src/cli.cpp`, `qt/src/core_bridge.cpp` | `commandRefine`, `commandMetrics`, `exportReport` | `metrics_reasons` в обоих отчётах |
| 7. Общий график + отдельная разностная кривая с нулём | `qt/src/plotpanel.cpp`, `qt/src/mainwindow.cpp` | `PlotPanel::rebuildDifference`, `PlotPanel::rebuildPhases` | Снимок окна (offscreen) |
| 7. Смещение показа не меняет экспорт | `qt/src/core_bridge.cpp`, `qt/src/core_bridge.hpp` | `differenceCurveForDisplay` | Раздел 5 проверки окна: экспорт до/после совпадает |
| 8. Регрессионные тесты | `core/tests/test_metrics_contract.cpp`, `qt/tests/metrics_contract_gui.cpp` | — | 171 тест ядра, 0 провалов; ctest: 4/4 |

## 3. Исправления (дефект → правка → проверка)

| Дефект | Файл и функция | Правка | Команда проверки | До → после |
|---|---|---|---|---|
| Отчёт `refine` объявлял «corrected / intensity_detection» независимо от входа | `core/src/cli.cpp`, `commandRefine` | Блок `input` по факту + блок `point_set` | `xrd-core refine --input SrW…mdi --phases …` | «corrected / intensity_detection» → «raw / intensity», `background_in_calculated = true`, `point_set.n_selected = 4501` |
| Экспорт окна писал `observed` = исходное измерение | `qt/src/core_bridge.cpp`, `profileJsonBlock` | `observed` = профиль уточнения, `raw` = измерение, добавлены `background` и `background_offset` | `xrdtoolkit-qt-metrics-contract` (раздел 4) | `observed − calculated ≠ residual` → совпадает поточечно |
| В отчёте окна не хватало 6 полей метрик | `qt/src/core_bridge.cpp`, `exportReport` | Блок `metrics` приведён к виду CLI | `xrdtoolkit-qt-metrics-contract` (раздел 3) | 6 полей отсутствовали → блоки `metrics` и `metrics_reasons` совпадают с CLI поле в поле |
| χ² по σ при равных весах: GOF² = 10 ≠ χ²red = 4 | `core/include/xrd/metrics.hpp`, `computeMetricsCore` | Статистический блок только при весах 1/σᵢ²; χ² = взвешенная сумма | `xrd-core metrics --observed <с σ> --calculated <файл> --weights unit --params 1` | χ² = 8, Rexp = 0,03779644730092272, GOF = 3,1622776601683795 → все четыре `null` с причиной |
| Пуассоновская модель без объяснения | `core/src/engine.cpp`, `Engine::buildWeights` | Проверка целых счётов + оговорка в `objective.note` и `uncertainty.note` | `xrd-core refine --weights poisson_from_counts --input SrW…mdi` | без пояснений → «исходные интенсивности — целые счёты; … сглаживание, нормировка и вычитание оценённого фона её разрушают» |
| Нет окна 2θ в команде `refine` | `core/src/cli.cpp`, `commandRefine` | `--mask-from` / `--mask-to` (как в `rank` и в окне) | `xrd-core refine … --mask-from 20 --mask-to 60` | N = 4501 всегда → N = 2001 (точки вне окна не входят ни в подгонку, ни в метрики) |
| Разностная кривая без нуля, легенда съедала график | `qt/src/plotpanel.cpp`, `PlotPanel` | Своя ось, нулевая линия, симметричный диапазон, минимум 200 px, легенда скрыта | снимок окна `--screenshot` | подписи осей «…», нуля нет → нулевая линия, диапазон ±391,7 |
| Масштаб/смещение показа не отделены от экспорта | `qt/src/core_bridge.cpp`, `differenceCurveForDisplay` | Преобразование только при отрисовке | `xrdtoolkit-qt-metrics-contract` (раздел 5) | — (не было) → остаток и SSE в отчёте до и после смещения совпадают побитово |

## 4. Числа по реальному SrW N5

Файл `data/measurements/SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi`: 4501 точка,
2θ 5–95°, шаг 0,02°, λ = 1,54184 Å, столбца σ нет.

```
xrd-core refine --input <файл> --phases srw_phases.json \
    --background-method polynomial --background-degree 8 --weights unit --method le_bail
```

| величина | значение |
|---|---|
| Rp | 0,16971200932999286 |
| RMSE | 26,099517809191806 |
| Rwp | 0,25790107978288995 |
| SSE | 3066012,9192553135 |
| weighted_SSE (значение целевой функции) | 3066012,9192553135 |
| χ² | `null` — «Недоступно: файл не содержит σ — нужны стандартные неопределённости интенсивностей (σ) или пуассоновская модель счётчиков» |
| χ²red | `null` — та же причина |
| Rexp | `null` — та же причина |
| GOF | `null` — та же причина |
| точек в расчёте (N) | 4501 |
| независимых параметров (P) | 1 (уточняемая ширина пиков) |
| степеней свободы (N − P) | 4500 |
| схема весов | `unit` — «равные веса (wᵢ = 1)» |
| шкала R-факторов | «шкала измеренного профиля (фон включён в модель, то есть входит в Iрасч)» |

То же с уточнением ячейки (`--refine-cell`, как в окне): Rp = 0,16864318107067483,
Rwp = 0,21632156488520468, SSE = 2157085,1627114713, RMSE = 21,89168242330177,
P = 3, N − P = 4498.

С окном 2θ 20–60° (`--mask-from 20 --mask-to 60`): N = 2001, P = 1, N − P = 2000,
Rp = 0,1855983668187222, Rwp = 0,2749759471887602, SSE = 2618991,9995804178,
RMSE = 36,17791562542968.

С пуассоновскими весами (`--weights poisson_from_counts`, только по явному выбору):
`weighted_SSE = χ² = 14278,879581009389`, `χ²red = 3,1730843513354197`,
`Rexp = 0,12845568708777436`, `GOF = 1,781315343035988`; в отчёте — «исходные
интенсивности — целые счёты».

### GUI ↔ CLI ↔ JSON (одни и те же настройки)

```
xrd-core refine --input <файл> --phases srw_phases.json --out cli.json \
    --background-method polynomial --background-degree 8 --weights unit \
    --method le_bail --refine-cell
xrdtoolkit-qt-metrics-contract <файл> srw_phases.json cli.json <каталог>
```

| поле | CLI (JSON) | окно (JSON) | совпадает |
|---|---|---|---|
| Rp | 0,16864318107067483 | 0,16864318107067483 | да |
| Rwp | 0,21632156488520468 | 0,21632156488520468 | да |
| SSE | 2157085,1627114713 | 2157085,1627114713 | да |
| RMSE | 21,89168242330177 | 21,89168242330177 | да |
| weighted_SSE | 2157085,1627114713 | 2157085,1627114713 | да |
| Rexp / GOF / χ² / χ²red | `null` | `null` | да |
| n_observations | 4501 | 4501 | да |
| n_independent_parameters | 3 | 3 | да |
| n_degrees_of_freedom | 4498 | 4498 | да |
| weights_scheme | unit | unit | да |
| r_factor_scale | шкала измеренного профиля | то же | да |
| metrics_reasons (4 ключа) | — | — | да, текст верен |

Блоки `metrics` и `metrics_reasons` отчётов окна и CLI совпадают **поле в поле**
(сверка в `qt/tests/metrics_contract_gui.cpp`, раздел 3).

## 5. Проверка GOF = Rwp/Rexp и GOF² = χ²red

Численный эталон (σ = [1, 2, 1], P = 1, Iнабл = [10, 20, 30], Iрасч = [8, 16, 30]):

```
xrd-core metrics --observed <файл с σ> --calculated <файл> --params 1
```

| величина | значение | проверка тождества |
|---|---|---|
| SSE | 20 | — |
| weighted_SSE = χ² | 8 | — |
| χ²red | 4 | — |
| Rexp | 0,04264014327112209 | — |
| Rwp | 0,08528028654224418 | — |
| GOF | 2 | Rwp/Rexp = 0,08528028654224418 / 0,04264014327112209 = 2 (разница 0) |
| GOF² | 4 | GOF² = 4 = χ²red (разница 0) |

На реальном SrW N5 с пуассоновскими весами: GOF² = 3,1730843513354197 =
χ²red (разница 0,0), GOF = Rwp/Rexp = 1,781315343035988 (разница 0,0).

Синтетика с неоднородными σ (тест `metrics_contract_gof_equals_rwp_over_rexp`):
Σw·Iнабл² = 70,5, Rwp = √(10,25/70,5), Rexp = √(3/70,5), GOF = Rwp/Rexp, GOF² = χ²red.

## 6. Разностная кривая

* Показывается **отдельным графиком под основным** (как в Jana2006): своя ось 2θ,
  своя ось «ΔI, counts (пунктир — нуль)», **нулевая линия**, симметричный диапазон
  по остатку (±391,7 для SrW N5), минимальная высота панели 200 px. График виден
  по умолчанию и выключается пунктом меню «Вид → Разностная кривая».
* На общем графике: измеренный профиль, суммарный расчёт (фон + сумма отражений),
  штрихи отражений по фазам и пики.
* Экспортируется массив `profile.residual` — остаток в счётах, без смещения и
  масштаба; точки вне уточнения (маска) — `null`.
* Масштаб и вертикальное смещение показа применяются **только при отрисовке**
  (`xrdqt::differenceCurveForDisplay`): точка показывается как
  `ΔI·масштаб + смещение`, а в отчёте остаётся `ΔI`.
* Проверка: экспорт до смещения и после (масштаб 5, смещение 100) — массивы
  `residual` совпадают побитово, SSE совпадает; в остатке сохраняются знаки.

## 7. Что осталось неисправленным и почему

1. **Команда `metrics` и уточнение по-разному трактуют явную просьбу «равные веса».**
   В `metrics` (два произвольных профиля) схема задаётся пользователем; в
   уточнении веса определяет модель неопределённостей данных (при наличии σ —
   1/σᵢ²), и расхождение фиксируется в `weights_scheme_note`. Менять это нельзя
   без изменения контрольных чисел уточнения; вместо этого в отчёте показаны
   **фактическая** схема, её обоснование и значение целевой функции, а
   статистический блок при несовпадении весов с 1/σᵢ² недоступен с причиной.
2. **Число независимых параметров P** считается как число уточняемых параметров
   плюс число групп перекрытия (Pawley); для Le Bail интенсивности отражений в P
   не входят (они итеративно перераспределяются, а не оптимизируются). Другой
   согласованной схемы подсчёта P в проекте нет; она зафиксирована в
   `docs/CONTRACTS_RU.md` §5.3.
3. **σ отсутствуют в самом файле .mdi**, поэтому на реальном образце χ², χ²red,
   Rexp и GOF недоступны по определению. Получить их можно только пуассоновской
   моделью счётчиков — она включена по явному выбору и оговорена в отчёте.
4. **Окно в режиме Qt «Вычесть фон»** возвращает наблюдаемый профиль и модель к
   исходной шкале измерения для R-факторов, но сам остаток считается по
   сигналу без фона. Это осознанно (остаток должен показывать отклонение
   пиков, а не фона) и описано в `metrics.r_factor_scale` и
   `result.background_note`.
5. **Вид разностной кривой в окне** проверен снимком в режиме offscreen: без
   настоящего дисплея интерактивное поведение (перетаскивание, масштаб
   колесом) не проверялось.

## 8. Проверки

```
cmake -S . -B build/qt-off -DCMAKE_BUILD_TYPE=Release -DXRD_BUILD_QT=OFF
cmake --build build/qt-off -j
./build/qt-off/core/xrdcore_tests --testdata=build/qt-off/core/testdata
    → 171 тест, 0 провалов (было 166; +5 контрактных тестов этапа 4)

cmake -S . -B build/qt -DCMAKE_BUILD_TYPE=Release -DXRD_BUILD_QT=ON
cmake --build build/qt -j
ctest --test-dir build/qt --output-on-failure
    → 4/4 (xrdcore_tests, xrdcore_engine_tests, xrdtoolkit_qt_acceptance_state,
           xrdtoolkit_qt_metrics_contract)
```

Контрольные числа не изменились: численный эталон метрик (SSE = 20, χ² = 8,
χ²red = 4, GOF = 2, Rexp = 0,04264014327112209), смесь 70/30 (Rp = 0,03394232343512036,
Rwp = 0,03617015893276616, SSE = 4111800,7467149603, RMSE = 24,23460757591625,
доли 70,27977018771907 % и 29,72022981228093 %).
