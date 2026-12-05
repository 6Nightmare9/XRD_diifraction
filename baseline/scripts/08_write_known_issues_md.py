#!/usr/bin/env python3
"""Собирает baseline/known_issues.md.

Все утверждения в документе получены запуском
baseline/scripts/04_check_known_issues.py; машинно-читаемые данные лежат
в baseline/known_issues_data.json. Скрипт лишь оформляет их в текст.

Запускать из корня проекта:
    .venv/bin/python baseline/scripts/04_check_known_issues.py
    .venv/bin/python baseline/scripts/08_write_known_issues_md.py
"""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = json.loads((ROOT / "baseline" / "known_issues_data.json").read_text(encoding="utf-8"))

TEMPLATE = """# Известные ошибки старой версии xrdtoolkit (этап 0 миграции)

Все пункты проверены запуском; ниже для каждого приведены **команда**,
**её вывод** и **выводящий файл**. Ничего не утверждается «по чтению кода»
без запуска.

Машинно-читаемые данные проверок: @@baseline/known_issues_data.json@@.
Логи консоли: @@baseline/logs/@@ (подкаталог @@timings/@@ — замеры времени).

Проверочные входы: @@baseline/probes/@@ (создаются скриптом
@@baseline/scripts/03_make_probes.py@@).

**Итог:**

| пункт | вердикт | существенность |
|---|---|---|
| A — подпись причины остановки | **подтверждено** | средняя (текст отчёта) |
| B — относительные интенсивности в колонке @@rir@@ | **подтверждено частично** | высокая (количественный анализ), но поставляемая база не затронута |
| C — данные без столбца σ | **опровергнуто** (поведение корректно) | — |
| D1 — шкала fit.csv и R-факторов | **не дефект**, но обязательно к переносу соглашения | высокая (расхождение в 7–12 раз при неверной шкале) |
| D2 — аморфная фаза в количественном анализе | **подтверждено** | средняя |
| D3 — консольный скрипт @@xrd-gui@@ не установлен | **подтверждено** (дефект установки) | низкая |
| D4 — пустая @@obs_area@@ без причины | **подтверждено** | низкая |
| D5 — сходимость отчётных файлов | **подтверждено как корректное** | — |

---

## A. Локализованная причина остановки уточнения не совпадает с сообщением оптимизатора

### Что

В отчёте об уточнении поле @@stop_reason@@ содержит **свою** локализованную
подпись причины остановки, а поле @@message@@ — дословное сообщение
оптимизатора. Подпись строится по таблице соответствия кодов статуса
scipy, а таблица **сдвинута на единицу** относительно
@@scipy.optimize.least_squares@@.

Кандидат из задания («может указывать @@gtol@@, тогда как сообщение
оптимизатора — @@xtol@@») **подтверждается как реальный дефект**, но в
контрольных прогонах проявилась другая пара той же ошибки: подпись
«@@(xtol)@@» при сообщении «@@ftol@@». Это один и тот же сдвиг таблицы.

### Как проверить

@@@
export PYTHONPATH=/usr/local/lib/python3.11/dist-packages
.venv/bin/python baseline/scripts/04_check_known_issues.py
@@@

Либо напрямую (таблица соответствия):

@@@
.venv/bin/python -c "
from scipy.optimize._lsq.least_squares import TERMINATION_MESSAGES
from xrdtoolkit.refine import Engine
for s in sorted(TERMINATION_MESSAGES):
    class F: pass
    f=F(); f.status=s; f.message=TERMINATION_MESSAGES[s]
    print(s, '|', TERMINATION_MESSAGES[s], '|', Engine._stop_reason(f))
"
@@@

Выводящие файлы: @@baseline/known_issues_data.json@@ (раздел
@@a_stop_reason@@), @@baseline/artifacts/demo_mix_70_30/refine/*/refinement.json@@
(поля @@stop_reason@@, @@message@@), лог — @@baseline/logs/@@.

### Результат

Таблица в @@xrdtoolkit/refine.py@@ (@@_stop_reason@@) против реальных кодов
scipy 1.17.1 (@@scipy/optimize/_lsq/least_squares.py@@, @@TERMINATION_MESSAGES@@):

| status | сообщение scipy | подпись xrdtoolkit | совпадает |
|---|---|---|---|
| 0 | The maximum number of function evaluations is exceeded. | достигнуто предельное число вычислений целевой функции (max_nfev) | да |
| 1 | @@`gtol`@@ termination condition is satisfied. | выполнено условие сходимости по изменению целевой функции (ftol) | **нет** |
| 2 | @@`ftol`@@ termination condition is satisfied. | выполнено условие сходимости по изменению параметров (xtol) | **нет** |
| 3 | @@`xtol`@@ termination condition is satisfied. | выполнено условие сходимости по градиенту (gtol) | **нет** |
| 4 | Both @@`ftol`@@ and @@`xtol`@@ termination conditions are satisfied. | оптимизация остановлена по требованию обратного вызова | **нет** |
| -1 / -2 | Improper input parameters / callback StopIteration | причина остановки не определена | **нет** |

Фактические строки из отчёта (все три контрольных примера дают одно и то же):

@@@
message     : `ftol` termination condition is satisfied.
stop_reason : выполнено условие сходимости по изменению параметров (xtol): `ftol` termination condition is satisfied.
@@@

То есть подпись утверждает, что сработало условие по изменению параметров
(@@xtol@@), а оптимизатор сообщил о сходимости по целевой функции (@@ftol@@).
При статусе 3 проявится ровно та пара, что названа в задании: подпись
@@gtol@@ при сообщении scipy @@xtol@@ — и она **тоже неверна**, потому что
@@gtol@@ у scipy соответствует статусу 1.

### Влияние

* На численные результаты уточнения — **нулевого** влияния: подпись
  чисто текстовая, она не участвует ни в расчёте, ни в выборе модели.
* На воспроизводимость и на приёмку C++-ядра — существенное: это прямое
  расхождение между двумя источниками истины в одном файле отчёта.
* Для C++-ядра: таблица соответствия должна браться из документации scipy
  (или из самого scipy), а не быть сдвинутой; статус 4 у scipy — это
  «одновременно ftol и xtol», а не «обратный вызов».

---

## B. Конвертер POW COD: относительные интенсивности попадают в колонку @@rir@@

### Что

@@tools/build_rir_table_from_powcod.py@@ определяет колонку коэффициента
рассеяния по **имени** столбца. В списке псевдонимов есть
@@ic@@, @@i_ic@@, @@i_over_ic@@ — а именно так в базах QualX/POW COD
называют **относительные интенсивности внутри фазы** (сильнейшая линия = 100),
то есть ту самую величину, которую сам скрипт в докстринге называет
непригодной для коэффициента рассеяния.

### Как проверить

@@@
export PYTHONPATH=/usr/local/lib/python3.11/dist-packages
.venv/bin/python baseline/scripts/03_make_probes.py
.venv/bin/python tools/build_rir_table_from_powcod.py \
    --input baseline/probes/powcod/column_ic_other.sq \
    --out baseline/probes/powcod/rir_column_ic_other.csv \
    --report baseline/probes/powcod/report_column_ic_other.json
cat baseline/probes/powcod/rir_column_ic_other.csv

.venv/bin/python tools/build_reference_db_from_cod.py --cif-dir tests/data --offline \
    --rir-csv baseline/probes/powcod/rir_column_ic_other.csv \
    --out baseline/probes/cod_out/db_with_ic_other.csv
@@@

Выводящие файлы: @@baseline/probes/powcod/rir_*.csv@@,
@@baseline/probes/cod_out/db_with_ic_other.csv@@,
логи — @@baseline/logs/powcod_*.log@@, @@baseline/logs/cod_build_with_ic.log@@.

### Результат

1) Если относительные интенсивности лежат в колонке с нейтральным именем
(@@I@@), скрипт ведёт себя **правильно** — значение не подставляется:

@@@
baseline/probes/powcod/relative_only.sq: rir='' rir_source='relative'
примечание: в базе только относительные интенсивности (I/Ic); коэффициент
рассеяния из них не определяется — нужен абсолютный масштаб (|F|², Z, V)
@@@

2) Если те же относительные интенсивности лежат в колонке с именем
@@Ic@@ — скрипт принимает их за коэффициент рассеяния:

@@@
baseline/probes/powcod/column_ic.sq:        rir='100' rir_source='powcod'
baseline/probes/powcod/column_ic_other.sq: rir='100' rir_source='powcod'
@@@

3) Дальше по цепочке значение попадает в базу эталонов **с приоритетом над
расчётом по структуре** (для фазы COD-1000041 = NaCl):

@@@
с расчётом по структуре (без внешней таблицы): rir = 325.588  rir_source = structure
с внешней таблицей из колонки Ic:            rir = 100      rir_source = powcod
note: … расхождение с расчётом по структуре: ×0.31
@@@

4) **Поставляемая база @@data/reference_db_cod_sample.csv@@ смешения не
содержит**: у всех шести фаз @@rir_source = structure@@, и @@rir@@ ни у одной
фазы не совпадает с максимумом @@relative_intensity@@ (= 100 у всех):

| phase_id | rir | rir_source | max(relative_intensity) |
|---|---|---|---|
| COD-1000017 | 99,9661 | structure | 100,0 |
| COD-1000041 | 325,588 | structure | 100,0 |
| COD-1010928 | 148,33 | structure | 100,0 |
| COD-1010942 | 264,297 | structure | 100,0 |
| COD-1010981 | 350,559 | structure | 100,0 |
| COD-1011172 | 188,117 | structure | 100,0 |

### Влияние

* Подтверждено **частично**: механизм есть и он молчаливый — значение
  записывается в колонку @@rir@@ как «коэффициент рассеяния» без
  предупреждения о том, что величина нормирована внутри фазы.
* Для количественного анализа ошибка множительна: для COD-1000041
  коэффициент занижен в **3,26 раза** (100 вместо 325,588), т.е. доля фазы
  в смеси занижается втрое.
* Поставляемая база не затронута (все значения считаются по структуре), так
  что на контрольные прогоны это не влияет.
* Не проверено: настоящих баз POW COD (QualX, @@*.sq@@) в системе нет, так
  что подтверждено поведение **скрипта**, а не то, как именно назван столбец
  в реальных выпусках POW COD.
* Для C++-ядра: если сборка баз остаётся в зоне ответственности ядра,
  нужно различать «I/Ic внутри фазы» и «коэффициент рассеяния» явно
  (например, разными именами колонок), а не угадывать по имени столбца.

---

## C. Файлы без столбца σ: статистические величины недоступны

### Что

Проверяется, что для профиля без σ и без пометки «счётчики» величины
χ², χ²red, Rexp, GOF **не подставляются числами**, а помечаются как
недоступные **с указанием причины**.

### Как проверить

@@@
export PYTHONPATH=/usr/local/lib/python3.11/dist-packages
.venv/bin/python baseline/scripts/03_make_probes.py      # делает mix_nosigma.xy
W=baseline/probes/nosigma_run
.venv/bin/xrd-preprocess baseline/probes/mix_nosigma.xy --out $W/pre \
    --config examples/config_example.json
.venv/bin/xrd-analyze $W/pre --out $W/an_identify --config examples/config_example.json \
    --database data/reference_db.csv --identify-only
.venv/bin/xrd-refine $W/pre --out $W/refine --config examples/config_example.json \
    --phases $W/an_identify/mix-nosigma-bf50fb54/candidates.json
@@@

Выводящий файл: @@baseline/probes/nosigma_run/refine/*/refinement.json@@.

### Результат

Поведение **корректное — кандидат опровергнут**:

@@@
profile.csv: two_theta_deg,intensity_raw,background,intensity_corrected,intensity_detection
             (столбца intensity_sigma нет)

"weights_scheme": "unit",
"Rexp": null,
"GOF": null,
"chi2": null,
"chi2_red": null,
"chi2_reason": "Для χ² нужны стандартные неопределённости интенсивностей: в данных нет
                 столбца σ и они не помечены как счётчики (включите refine.counts
                 или добавьте столбец intensity_sigma)",
"unavailable_reason": "статистические веса отсутствуют (нет столбца σ и данные не помечены
                       как счётчики) — Rexp и GOF статистически не интерпретируемы"
"Rp": 0.015640516300352285,
"Rwp": 0.016640266984932827
@@@

В блоке @@input@@ тот же случай объясён явно:

@@@
"sigma_available": false,
"note": "уточнение выполнено по сглаженному профилю; столбца σ в данных нет,
         неопределённости пересчитывать не по чему — статистические величины
         (χ², χ²red, Rexp, GOF) недоступны, если данные не помечены как счётчики
         (refine.counts)"
@@@

### Влияние

* Дефекта нет: недоступные величины — @@null@@, рядом причины, как и требует
@@docs/CONTRACTS_RU.md@@.
* Для C++-ядра: это и есть требуемое поведение, его нужно воспроизвести
  дословно (те же ключи @@chi2_reason@@ / @@unavailable_reason@@), иначе
  проверка «значение или причина» начнёт расходиться.

---

## D. Прочие расхождения, найденные при сверке

### D1. fit.csv и R-факторы живут в разных шкалах (не дефект, но важно для сверки)

#### Что

@@fit.csv@@ записан в шкале «фон вычтен» (@@intensity_observed@@ — сглаженный
сигнал без фона), а R-факторы считаются в шкале «исходный сигнал»
(@@_r_factors@@ в @@xrdtoolkit/refine.py@@: @@y_obs = self.y + offset@@).
Из-за этого @@fit.csv@@ **сам по себе** не позволяет пересчитать Rp.

#### Как проверить

@@@
export PYTHONPATH=/usr/local/lib/python3.11/dist-packages
.venv/bin/python baseline/scripts/04_check_known_issues.py
@@@

Выводящий файл: @@baseline/known_issues_data.json@@ (раздел
@@d_cross_checks@@); сами отчёты — @@baseline/artifacts/*/refine/*/refinement.json@@.

#### Результат

| пример | Rp в отчёте | Rp из fit.csv (шкала «фон вычтен») | Rp из fit.csv + profile.csv (шкала исходного) | Rwp, восстановленный из fit.csv + profile.csv |
|---|---|---|---|---|
| demo_mix_70_30 | 0,01565654 | 0,15374889 (**+882,0 %**) | 0,01565653 (Δ 0,000038 %) | Δ 0,000003 % |
| demo_single_nacl | 0,01595694 | 0,13038015 (**+717,1 %**) | 0,01595691 (Δ 0,000201 %) | Δ 0,000001 % |
| demo_mixed_amorphous | 0,01637566 | 0,20641767 (**+1160,5 %**) | 0,01637565 (Δ 0,000033 %) | Δ 0,000001 % |

Веса для Rwp восстанавливаются как @@w = 1/(σ·g)²@@, где
@@g = input.noise_gain = 0,18023849667559144@@ — уточнение сглаженного
сигнала подавляет шум.

#### Влияние

* Расхождения в самих числах нет: R-факторы **полностью** воспроизводятся
  из выходных файлов (расхождение ≤ 0,0002 %) — это хорошая новость для
  приёмки C++-ядра.
* Но сама конвенция обязательна к переносу: если C++-ядро посчитает Rp в
  шкале @@fit.csv@@, число разойдётся в 7–12 раз, и это будет выглядеть
  как грубая ошибка ядра, а не как разница в соглашении.
* Рекомендация: зафиксировать в контракте явно, в какой шкале считаются
  R-факторы, и либо добавить в @@fit.csv@@ столбец исходного сигнала, либо
  документировать, что для пересчёта нужен ещё и @@profile.csv@@.

### D2. Аморфная фаза не попадает в количественный анализ при активном конфиге

#### Что

@@examples/data/demo_mixed_amorphous.xy@@ по @examples/data/truth.json@@
содержит **40 % аморфной фазы**. При активном конфиге
(@@examples/config_example.json@@, @@analyze.doc.enabled = false@@)
количественный анализ нормирует только кристаллические фазы и выдаёт
**100 % по SYN-NACL** — без единого слова об аморфной части.

#### Как проверить

@@@
export PYTHONPATH=/usr/local/lib/python3.11/dist-packages
.venv/bin/xrd-analyze baseline/runs/demo_mixed_amorphous/pre \
    --out baseline/probes/doc_run/an --config examples/config_example.json \
    --database data/reference_db.csv \
    --refinement baseline/runs/demo_mixed_amorphous/refine --doc
@@@

Выводящие файлы: @@baseline/runs/demo_mixed_amorphous/an_final/*/phases.csv@@
(без @@--doc@@) и @@baseline/probes/doc_run/an/*/analysis.json@@ (с @@--doc@@).

#### Результат

@@@
phases.csv (активный конфиг, без --doc):
SYN-NACL,…,w_percent = 100,quant_method = rir,quant_status = ok,doc_percent = (пусто)

analysis.json (тот же расчёт с --doc):
"doc": {"doc_percent": 36.948968426961635,
        "area_crystalline": 2636.5693085500006,
        "area_amorphous": 1545.0741043667201,
        "reason": null}
quantification: [{"phase_id": "SYN-NACL", "w_percent": 100.0, "status": "ok", "method": "rir"}]
@@@

Истина (@@truth.json@@): аморфной фазы 40 %.

#### Влияние

* Формально это не дефект: поведение задано конфигом и в CSV/JSON видно,
  что @@doc@@ не считался (@@doc_percent@@ пуст). Но **пользователь, не
  прочитавший конфиг, получит «образец состоит на 100 % из NaCl»** для
  образца, на 40 % состоящего из аморфной фазы.
* Для C++-ядра: либо доля аморфной фазы должна быть включена в
  количественный анализ по умолчанию, либо в отчёте должна явная строка
  «аморфная фаза не оценивалась» — сейчас её нет в @@phases.csv@@.

### D3. Консольный скрипт @@xrd-gui@@ не установлен в venv

#### Что

@@xrd-gui@@ объявлен в @@pyproject.toml@@ (@@[project.scripts]@@), но в
@@.venv/bin@@ есть только @@xrd-preprocess@@, @@xrd-refine@@, @@xrd-analyze@@.

#### Как проверить

@@@
ls .venv/bin | grep '^xrd'
.venv/bin/python -c "import xrdtoolkit.gui.server as s; print(s.main)"
@@@

#### Результат

@@@
xrd-analyze
xrd-preprocess
xrd-refine
xrdtoolkit.gui.server:main -> <function main at 0x7f75c3e79f80>
@@@

Запуск работает только как модуль: @@python -m xrdtoolkit.gui@@.

#### Влияние

Дефект **установки**, а не кода (при @@pip install@@ скрипт создаётся).
Для C++-ядра: набор консольных программ должен остаться прежним, и его
наличие надо проверять отдельным тестом.

### D4. matched_lines.csv: колонка @@obs_area@@ пуста без пояснения

#### Что

В режиме @@--identify-only@@ (уточнения ещё нет) колонка @@obs_area@@ в
@@matched_lines.csv@@ пустая **у всех строк** — площади линий приходят из
результатов уточнения (@@pipeline.py@@, @@line.obs_area = areas[key]@@).
В CSV при этом нет ни столбца с причиной, ни пояснения.

#### Как проверить

@@@
export PYTHONPATH=/usr/local/lib/python3.11/dist-packages
python3 -c "
import csv, glob
for stage in ('an_identify', 'an_final'):
    p = glob.glob(f'baseline/runs/demo_mix_70_30/{stage}/*/matched_lines.csv')[0]
    rows = list(csv.DictReader(open(p, encoding='utf-8')))
    empty = sum(1 for r in rows if not r['obs_area'].strip())
    print(stage, 'строк', len(rows), 'пустых obs_area', empty)
"
@@@

#### Результат

@@@
an_identify: строк 11, пустых obs_area 11
an_final:    строк 11, пустых obs_area 0
@@@

В @@analysis.json@@ этот случай объяснён (@@"refinement_used": null@@,
@@quantification.reason@@), но в самом CSV — нет.

#### Влияние

Мелкое, но по контракту из @@docs/CONTRACTS_RU.md@@ недоступное значение
должно сопровождаться причиной. Для C++-ядра: в CSV либо заполнять
@@obs_area@@ всегда, либо добавить пояснение в первую строку/отдельный
файл метаданных.

### D5. Что сошлось (проверено, расхождений нет)

Сверка выполнена скриптом @@baseline/scripts/04_check_known_issues.py@@
по всем трём контрольным примерам:

* @@fit.csv@@ — строк столько же, сколько @@n_observations@@ в отчёте (7001);
  @@residual = intensity_observed − intensity_calculated@@ выполняется с
  относительной погрешностью ≤ 9,4e-6 (ограничение — округление до 6
  значащих цифр при записи CSV);
* @@iterations.csv@@ — число строк совпадает с @@n_iterations@@ в отчёте
  (7 / 4 / 5);
* @@reflections.csv@@ — число строк совпадает с числом отражений в
  @@refinement.json@@ (13 / 8 / 8);
* @@phases.csv@@ ↔ @@candidates.json@@ — набор фаз совпадает, @@score@@
  совпадает с точностью 1e-3;
* ячейка: в @@candidates.json@@ — эталонная (@@a = 5,64@@), в
  @@refinement.json@@, @@analysis.json@@ и @@phases.csv@@ — уточнённая
  (@@a = 5,639917182307873@@, в CSV округлено до 5,63992) — расхождение
  ожидаемое, это два разных по смыслу числа;
* доли фаз в @analysis.json@@ суммируются в 100 % (70,4189 + 29,5811).

---

## Не дефект кода, но блокер запуска (зафиксировано для приёмки)

**Окружение.** Из-за @@.venv/lib/python3.11/site-packages/sandbox.pth@@, где
@@/usr/lib/python3/dist-packages@@ (numpy 1.24.2) стоит **перед**
@@/usr/local/lib/python3.11/dist-packages@@ (numpy 2.4.6, scipy 1.17.1),
любой запуск падает с
@@ModuleNotFoundError: No module named 'numpy.exceptions'@@.
Обход — @@PYTHONPATH=/usr/local/lib/python3.11/dist-packages@@
(см. @@baseline/BASELINE.md@@ §3.1 и @@baseline/scripts/00_env.sh@@).
На C++-ядро это не влияет, но при сравнении замеров времени надо учитывать
~1,5 с на импорт библиотек при первом запуске процесса.
"""


def main() -> int:
    text = TEMPLATE.replace("@@", chr(96))
    target = ROOT / "baseline" / "known_issues.md"
    target.write_text(text, encoding="utf-8")
    print(f"записан: {target} ({len(text)} символов)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
