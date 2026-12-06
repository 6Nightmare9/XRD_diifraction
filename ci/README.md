# Windows CI: сборка текущего коммита

`windows-release.yml` — описание CI для GitHub Actions: две задачи.

* **linux-distribution** — чистая пересборка с нуля (ядро и окно на Qt5),
  кросс-сборка ядра и тестов для Windows (MinGW-w64), упаковка Windows-архива
  `xrdtoolkit-2.1.0-windows.zip`, полный архив поставки
  `xrdtoolkit-2.1.0-gui.zip` и строгая проверка распакованного
  архива (`tools/verify_distribution.py --dist-dir --runner wine`).
  Шаг сборки окна для Windows через MSYS2 необязателен: если снимок MSYS2
  недоступен, упаковка использует проверенную раскладку `windows_build/`
  из репозитория (шаг «Упаковать Windows-поставку» проверяет её полноту и
  возвращает копию, если сборка окна оставила раскладку неполной).
* **windows-native** — нативная сборка ядра и тестов MinGW-w64 на
  `windows-2022`, запуск тестов ядра и строгая проверка того же
  архива, но уже на настоящей Windows (архив берётся из артефакта задачи
  `linux-distribution`).

Контрольные числа, которые CI проверяет явно (иначе задача падает):

| проверка | как проверяется | ожидается |
|---|---|---|
| тесты ядра `./build/core/xrdcore_tests` | разбор сводки «N тестов, M провалов»: M = 0, N ≥ 224 | 224 теста, 0 провалов |
| `ctest --test-dir build` | `grep` по строке сводки | 100 % tests passed, 0 tests failed out of 6 |
| `pytest -q tests legacy_mdi` | разбор строки «N passed»: N ≥ 983 | 983 passed |
| `tools/verify_distribution.py --dist-dir` | «Итог: ПРОЙДЕНО» + число шагов `[PASS]` = 8 | 8 шагов PASS, код 0 |

Число тестов ядра и Python проверяется как «не меньше ожидаемого», а не
равенством: направление C добавило в ядро ещё 6 тестов (после интеграции их
230), и жёсткое сравнение ломало бы сборку. Провалы при этом по-прежнему
не допускаются: провалов должно быть ровно ноль.

## Как включить

**Файл лежит в `ci/`, а не в `.github/workflows/`.** Причина: у токена
исполнителя нет области `workflow`, поэтому коммит, который кладёт или меняет
файл в `.github/workflows/`, GitHub отклоняет:
«refusing to allow a Personal Access Token to create or update workflow».
Ниже — точная последовательность включения; вариант 1 предпочтительнее.

1. **Через веб-интерфейс GitHub (работает обычным токеном).**
   1. Открыть репозиторий → «Add file» → «Create new file».
   2. В поле пути ввести `.github/workflows/windows-release.yml`
      (каталог `.github/workflows/` GitHub создаст сам).
   3. В содержимое вставить **ровно** текст файла `ci/windows-release.yml`
      из этого репозитория — без изменений отступов (YAML требует
      двух пробелов на уровень).
   4. «Commit changes» → в описании указать, что файл взят из `ci/`.
   5. Проверить: вкладка «Actions» → workflow «Windows-сборка и проверка»
      → «Run workflow».
2. **Через GitHub CLI или API (нужен токен с областью `workflow`).**
   1. Взять токен: classic PAT с правом `repo` **и** `workflow`, либо
      fine-grained token с разрешениями «Actions: read & write» и
      «Contents: read & write».
   2. Создать каталог и скопировать файл:
      ```bash
      mkdir -p .github/workflows
      cp ci/windows-release.yml .github/workflows/windows-release.yml
      git add .github/workflows/windows-release.yml
      git commit -m "CI: сборка и проверка Windows-поставки"
      git push
      ```
   3. Проверить, что workflow появился:
      `gh workflow list` (должна быть строка `windows-release.yml`).

После включения файл можно удалить из `ci/` — он нужен только как источник
для копирования. Оставить его в `ci/` полезно: в нём — то же описание,
которое проверяется синтаксически, и он не мешает GitHub Actions (задания
читаются только из `.github/workflows/`).

Проверка, что описание корректно:

```bash
python3 -c "import yaml; yaml.safe_load(open('ci/windows-release.yml'))"
```

Проверено на этой ревизии: файл разбирается (`yaml.safe_load` без ошибок),
обе задачи на месте (`linux-distribution`, `windows-native`), ключевые команды
шагов сверены с локальным прогоном (см. `docs/REPORT_FINAL_VERIFICATION_RU.md`).

## Что CI НЕ проверяет

* Интерактивную работу окна на настоящей Windows: задача `windows-native`
  запускает только самопроверку окна (`--self-test`), без мыши и клавиатуры.
* Сценарии, которые не описаны в `tools/verify_distribution.py`:
  печать отчёта из окна, сохранение и повторное открытие проекта вручную,
  перетаскивание файла мышью. Их проверяет приёмочный прогон на Windows
  вручную (`docs/WINDOWS_CHECK_RU.md`).
* Наблюдаемые группы и компоненты групп по общему контракту
  (`docs/CONTRACT_GROUPS_RU.md`): типы `ObservedGroup`/`GroupComponent` в этой
  сборке ядра ещё не реализованы, проверять их нечем.

