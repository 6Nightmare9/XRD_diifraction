# Отчёт субагента E (окно Qt5, импорт, фоновые задачи, отзывчивость)

Проект xrdtoolkit 2.0, этап 5 ТЗ. Рабочая копия: `/workspace/agents/E_desktop`
(изолированная копия репозитория; `/workspace/xrd-toolkit` и копии других
субагентов не трогались).

---

## 1. Что сделано

### 1.1. Модуль импорта — `qt/src/dragdrop.{hpp,cpp}` (новый)

Единое место, где перечислены поддерживаемые форматы. Список используют все
три сценария: диалог открытия, перетаскивание мышью и добавление каталога.

* `Importer::measurementExtensions()` → `.mdi .xy .dat .csv`;
* `Importer::referenceExtensions()` → `.cif`;
* `Importer::classify(path, kind)` — по расширению (регистр не важен);
* `Importer::dialogFilter(kind)` — фильтр диалога, собранный из тех же списков;
* `Importer::importPaths(paths, recursive)` — обрабатывает **все** переданные
  элементы (файлы и каталоги) и возвращает `ImportSummary` с результатом по
  каждому файлу:
  * измерение → читается профиль мостом, путь попадает в очередь измерений;
  * эталон (CIF) → фаза попадает в библиотеку эталонов; эталон с тем же
    `phase_id` **заменяет** прежнюю запись (библиотека дополняется, а не
    переполняется копиями);
  * неподдерживаемый формат → ошибка с указанием поддерживаемых расширений;
  * повторный импорт того же файла (сравнение канонических путей) →
    `duplicate = true`, в очереди и библиотеке ничего не меняется;
  * каталоги раскрываются (рекурсивно или только верхний уровень); пустой
    каталог даёт ошибку «в каталоге нет поддерживаемых файлов»;
  * каждый `ImportResult` несёт `path`, `kind`, `ok`, `duplicate` и
    `message` — сообщение с конкретной причиной (например, «в файле не
    найдено ни одной пары 2θ — интенсивность»).

Счётчики сводки: `measurements`, `references`, `errors`, `duplicates`
(дубликат считается отдельно от ошибок).

### 1.2. Фоновые задачи — `qt/src/worker.{hpp,cpp}` (новый)

* `ProgressSink` — канал отчёта: `cancelled()`, `report(percent, message)`;
  аддитивно — `fail(message)` (необязательный канал ошибки: у задачи есть
  способ сообщить о сбое; по умолчанию ничего не делает, поэтому реализация
  с двумя обязательными методами из ТЗ остаётся корректной).
* `TaskRunner` — задача выполняется в отдельном потоке:
  * `start(job)` возвращает номер поколения; если задача уже идёт, она
    отменяется и дожидается выхода (две задачи никогда не работают с мостом
    одновременно);
  * `cancel()` — кооперативная отмена: задача сама проверяет `sink.cancelled()`;
  * `busy()`, `generation()` — состояние исполнителя;
  * сигналы `progress(percent, message)` и `finished(generation, ok, error)`
    доставляются в потоке окна (queued-соединение), то есть безопасно
    обновлять виджеты;
  * при отмене `finished` приходит с `ok = false` и текстом «задача отменена»;
  * при исключении внутри задачи `ok = false`, текст — `what()`.

Счётчик поколений закрывает требование «старая задача не должна затирать
новую»: `finished` несёт номер поколения, интегратор сравнивает его с
`runner.generation()` и игнорирует устаревшие результаты.

### 1.3. Панель графика — `qt/src/plotpanel.{hpp,cpp}` (изменён)

Добавлено по ТЗ:

* `setResidualVisible(bool)` / `residualVisible()` — кривая
  **ΔI = Iнабл − Iрасч** отдельным рядом на собственной оси справа
  («ΔI, counts»); по умолчанию скрыта, на расчёт не влияет;
* `setDecimationEnabled(bool)` / `decimationEnabled()` — прореживание
  экранной кривой по правилу «минимум–максимум» внутри интервалов (огибающая
  пиков сохраняется). Цель — `max(1500, 2 пикселя)` точек; прореживание
  применяется **только** при отрисовке: расчёт ядра и экспорт отчёта работают
  с полным набором точек (`exportReport` берёт данные из `Sample`, а не из
  рядов графика);
* `displayedPointCount()` — сколько точек реально выведено (для отчёта).

Попутно исправлено в этом же файле (найдено при измерении отзывчивости):

1. **Ряды перестраивались по одной точке** (`append`), а QChart на каждом
   `append` пересчитывает оси — сложность квадратичная по числу точек.
   На профиле в 7000 точек перестроение графика **не завершалось за 45 с**.
   Теперь точки задаются одним `replace(QList<QPointF>)` — перестроение
   линейное, тот же профиль перестраивается за десятки миллисекунд.
2. **Фильтр мышиных событий стоял на самом виде графика, а события приходят
   в viewport** — правка фона и пиков мышью не срабатывала. Фильтр установлен
   и на `view_->viewport()`; `mapToValue` берёт координаты события, поэтому
   попадание по маркеру теперь точное (в измерении перетаскивается 20 из 20
   маркеров).
3. **Линии фаз соединялись наклонными линиями** (один ряд на все отражения).
   Между отражениями вставлен разрыв `NaN` — полоса фаз стала набором
   вертикальных отрезков.
4. **Сглаживание линий** включается автоматически: при числе точек на экране
   больше 1500 оно выключается (в программной отрисовке стоит в разы
   дороже, а на плотной кривой почти незаметно). Ручное управление:
   `setAntialiasingEnabled(bool)`, `setAntialiasingAuto()`.

### 1.4. Измерение отзывчивости

* `qt/tools/measure_fps.cpp` — новая цель `xrdtoolkit-qt-fps`: поднимает тот
  же `PlotPanel` над мостом, генерирует синтетический профиль, считает
  **реальные перерисовки** (счётчик событий Paint) и время шага при
  масштабировании резиновой лентой и при перетаскивании маркера пика;
  умеет снимать окно (`--screenshot`), включать прореживание (`--decimation`),
  отключать сглаживание (`--no-antialias`) и уточнять модель по CIF (`--cif`).
* `tools/measure_fps.py` — обёртка: поднимает свой X-сервер (Xvfb), если нет
  `DISPLAY`, прогоняет измерение N раз и печатает сводку (мин/медиана/макс и
  значение по лучшему кадру).

### 1.5. Самопроверка модулей

* `qt/tools/selftest_modules.cpp` — новая цель `xrdtoolkit-qt-selftest`
  (без дисплея, только `QCoreApplication`): проверяет форматы, импорт
  (включая повреждённый файл, два одноимённых файла из разных папок,
  дубликат и неподдерживаемый формат), прогресс, отмену и поколения.

### 1.6. Окно на Python/Tk

* `xrdtoolkit/desktop/app.py`: в `SUPPORTED` добавлено `.mdi` — файлы .mdi
  теперь попадают в очередь при добавлении каталога (диалог открытия .mdi
  принимал и раньше; конвейер `xrdtoolkit/io_profiles.py` .mdi читает).
  Сообщение «Нет файлов» теперь перечисляет ожидаемые расширения.

---

## 2. Изменённые и добавленные файлы

| Файл | Действие |
|---|---|
| `qt/src/dragdrop.hpp` | новый — публичный API импорта |
| `qt/src/dragdrop.cpp` | новый — реализация импорта |
| `qt/src/worker.hpp` | новый — публичный API фоновых задач |
| `qt/src/worker.cpp` | новый — реализация `TaskRunner` |
| `qt/src/plotpanel.hpp` | изменён — `setResidualVisible`, `residualVisible`, `setDecimationEnabled`, `decimationEnabled`, `setAntialiasingEnabled`, `antialiasingEnabled`, `setAntialiasingAuto`, `displayedPointCount` |
| `qt/src/plotpanel.cpp` | изменён — ряд остатка ΔI, прореживание, пакетная замена точек, фильтр мыши на viewport, разрывы линий фаз, адаптивное сглаживание |
| `qt/CMakeLists.txt` | изменён — новые источники в `xrdtoolkit-qt`, цели `xrdtoolkit-qt-selftest` и `xrdtoolkit-qt-fps` |
| `qt/tools/selftest_modules.cpp` | новый — самопроверка модулей |
| `qt/tools/measure_fps.cpp` | новый — измеритель отзывчивости |
| `tools/measure_fps.py` | новый — обёртка измерения со сводкой |
| `xrdtoolkit/desktop/app.py` | изменён — `.mdi` в фильтре добавления каталога |

Не тронуты (зона другого субагента): `qt/src/mainwindow.{hpp,cpp}`,
`qt/src/core_bridge.{hpp,cpp}`, `qt/src/main.cpp`, `core/`, `dist/`.
---

## 3. Проверки и числа

### 3.1. Сборка

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
```

Собраны `xrdtoolkit-qt`, `xrdtoolkit-qt-selftest`, `xrdtoolkit-qt-fps`,
`xrdcore`, `xrdcore_tests`. Предупреждения компилятора (`-Wall -Wextra
-Wpedantic`) в новых файлах отсутствуют.

### 3.2. Тесты ядра

```
cd build/core && ctest --output-on-failure
1/2 Test #1: xrdcore_tests ....................   Passed    0.60 sec
2/2 Test #2: xrdcore_engine_tests .............   Passed    0.04 sec
100% tests passed, 0 tests failed out of 2
```

### 3.3. Самопроверка модулей окна (`xrdtoolkit-qt-selftest`)

```
=== Самопроверка модулей окна (dragdrop, worker) ===

[1] Поддерживаемые форматы
  [ок]    расширений измерений: 4 (ожидается .mdi .xy .dat .csv), получено 4
  [ок]    расширений эталонов: 1 (ожидается .cif), получено 1
  [ок]    файл .mdi классифицирован как измерение
  [ок]    файл .CIF классифицирован как эталон (регистр не важен)
  [ок]    файл .txt не поддерживается (как и указано в контракте)
  [ок]    фильтр диалога измерений содержит *.mdi
  [ок]    фильтр диалога эталонов содержит *.cif

[2] Импорт файлов и каталогов
  файлов в сводке: 8
  измерений: 3, эталонов: 2, ошибок: 2, дубликатов: 1
    + измер. profile_a.xy — профиль загружен: 400 точек
    - измер. broken.xy — в файле не найдено ни одной пары «2θ — интенсивность»
    + измер. sample.xy — профиль загружен: 300 точек
    + измер. sample.xy — профиль загружен: 300 точек
    + эталон reference.cif — фаза reference: отражений 12
    = измер. profile_a.xy — файл уже импортирован
    - измер. notes.xyz — неподдерживаемый формат: .xyz (поддерживаются .mdi .xy .dat .csv, .cif)
    + эталон reference.cif — фаза reference: заменена в библиотеке
  [ок]    принято измерений: 3 (profile_a + два sample.xy из разных папок), получено 3
  [ок]    принято эталонов: 2 (два CIF с одинаковым именем фазы), получено 2
  [ок]    ошибок: 2 (повреждённый broken.xy и неподдерживаемый notes.xyz), получено 2
  [ок]    дубликатов: 1 (повторный profile_a), получено 1
  [ок]    в очереди измерений: 3 профиля, получено 3
  [ок]    в библиотеке эталонов: 1 фаза (второй CIF с тем же идентификатором заменил первый), получено 1
  [ок]    два одноимённых файла из разных папок приняты как разные файлы
  [ок]    для повреждённого файла указана причина ошибки
  [ок]    для неподдерживаемого формата указана причина
  [ок]    фаза из CIF записана в библиотеку под идентификатором reference, получено reference
  [ок]    повторный импорт того же файла помечен как дубликат
  [ок]    clear() очищает очередь и библиотеку

[3] Фоновые задачи: прогресс, отмена, поколения
  задача A: поколение 1, сообщений о прогрессе: 11, последний процент: 100, завершена: успешно
  [ок]    получено 11 сообщений о прогрессе (0…100 %), получено 11
  [ок]    последний процент равен 100
  [ок]    задача A завершилась успешно
  [ок]    счётчик поколений вырос до 1
  задача B: поколение 2, сообщений о прогрессе: 1, итог: отменена (задача отменена)
  [ок]    отменённая задача завершилась с ok = false
  [ок]    в сообщении об отмене указана причина: задача отменена
  задача C: поколение 3, задача D: поколение 4; завершения: 3 (отменена) и 4 (успешно)
  [ок]    каждое завершение несёт номер своего поколения
  [ок]    старая задача прервана, её результат нельзя принять за новый
  [ок]    новая задача выполнена успешно
  [ок]    текущее поколение равно номеру последней задачи (4)
  [ок]    после завершения задач исполнитель свободен

=== Итог: все проверки пройдены ===
```

Код возврата 0. Одиннадцать сообщений о прогрессе — это 0…100 % по 10 %.

### 3.4. Отзывчивость (цель 60 кадр/с)

Инструмент: `python tools/measure_fps.py --points 7000 --steps 30 --repeat 3`
(окно 1280x860, профиль 7000 точек, 30 шагов на каждое действие).

**Важно:** измерение сделано в Linux-песочнице — 2 ядра ЦП, программная
отрисовка под Xvfb, без GPU. В это время в песочнице параллельно собирались
другие субагенты (средняя нагрузка 4–8 при 2 ядрах), поэтому приведены и
медиана (занижена конкуренцией за ЦП), и значение по лучшему кадру
(наименее помеченный кадр — оценка без помех).

| Сценарий | Мин | Медиана | Макс | Лучший кадр |
|---|---|---|---|---|
| масштабирование (7000 точек, без прореживания) | 12.7 | 24.7 | 32.0 | **54.0** кадр/с |
| перетаскивание маркера (7000 точек, без прореживания) | 7.0 | 7.8 | 10.4 | **17.1** кадр/с |
| всё вместе (7000 точек, без прореживания) | 9.6 | 11.4 | 14.6 | — |
| масштабирование (7000 точек, с прореживанием) | 26.5 | 55.5 | 60.5 | **103.8** кадр/с |
| перетаскивание маркера (7000 точек, с прореживанием) | 10.3 | 19.6 | 22.4 | **43.7** кадр/с |

Размер профиля: **7000 точек**; с прореживанием на экране остаётся **2333
точки** (2 точки на пиксель, но не меньше 1500).

Что это значит по пунктам:

* цель 60 кадр/с в этой песочнице достигается при масштабировании с
  прореживанием (медиана 55.5, лучший кадр 103.8) и не достигается при
  перетаскивании маркера (медиана 19.6, лучший кадр 43.7): каждый сдвиг
  маркера перестраивает все ряды графика и перерисовывает сцену QChart
  целиком, а сцена в программной отрисовке без GPU — самая дорогая часть;
* **до исправлений** (ряды добавлялись по одной точке) профиль в 7000 точек
  вообще не перестраивался за 45 с — измерять отзывчивость было бессмысленно;
* на реальной рабочей станции с аппаратным ускорением отрисовка будет заметно
  быстрее, но проверить это здесь нельзя — цифры выше относятся только к
  Linux-песочнице.

### 3.5. Масштаб интерфейса 125 % и 150 %

Снимки окна (`QT_SCALE_FACTOR`, под Xvfb, профиль 7000 точек):

* `build/shots/win_1.0.png` — 1600x1000, эталон;
* `build/shots/win_1.25.png` — 1920x1400 (при 125 % окно 1280x860 занимает
  1600x1075 физических пикселей);
* `build/shots/win_1.5.png` — 2560x1800 (при 150 % окно занимает
  1920x1290 физических пикселей).

Что видно: при 125 % и 150 % компоновка не разваливается, подписи осей, меню
и поля сохраняют читаемость, линии графика и маркеры пиков на месте, ничего не
обрезано по границам окна. Замечания (относятся к `mainwindow.cpp`, файл
другого субагента, не менялся):

* подсказка под «I(Kα2)/I(Kα1)» («…линейка на петолке остаётся») обрезается
  снизу — `QLabel` не подстраивает высоту под увеличенный шрифт;
* заголовок колонки «Решение» в дереве кандидатов обрезается по ширине
  столбца.

Отдельно сняты графики панели: `build/shots/panel_residual.png` (кривая
ΔI = Iнабл − Iрасч на правой оси, полоса фаз из вертикальных отрезков) и
`build/shots/panel_decimation.png` (прореживание: огибающая пиков сохранена).

### 3.6. Python-часть

* `./.venv/bin/python -m pytest tests/test_desktop.py -q` → **32 passed in 280.56s**.
  Изменение в `app.py` — одна строка в множестве `SUPPORTED` и текст
  предупреждения.

---

## 4. Что осталось непроверенным

1. **Windows.** Всё проверено только в Linux-песочнице (Debian 12, Qt 5.15.8,
   GCC). Поведение `QChartView` и фильтров событий на Windows не проверялось.
2. **Реальная рабочая станция.** Частота кадров измерена в программной
   отрисовке под Xvfb без GPU; на целевом ПК с аппаратным ускорением и при
   меньшей загрузке ЦП значения будут выше. Утверждать конкретные числа для
   целевого ПК нельзя.
3. **Интеграция в `mainwindow.cpp` не выполнена** — это файл другого
   субагента. Пока `dropEvent` не переписан по рецепту ниже, окно по-прежнему
   берёт `urls.first()`, а новые модули не подключены к окну.
4. **Гранулярность отмены.** `Bridge::refine` и `Bridge::rank` — монолитные
   вызовы ядра без точек отмены внутри. Отмена кооперативная и срабатывает
   между этапами задачи (задача сама проверяет `sink.cancelled()`); внутри
   одного вызова ядра отмена не действует. Более мелкая отмена потребовала бы
   изменений в `core/` (не моя зона).
5. **Формат `.txt`.** По контракту ТЗ измерения — `.mdi .xy .dat .csv`;
   старый диалог окна принимал ещё и `.txt`. Теперь `.txt` попадёт в
   «неподдерживаемый формат», если его открыть через новый импорт. Если
   `.txt` нужно вернуть, достаточно добавить его в `kMeasurementExtensions`
   (`qt/src/dragdrop.cpp`) — фильтр диалога собирается из того же списка.
6. **Остаток образца после импорта.** Мост хранит один образец, поэтому после
   импорта группы в нём остаётся **последний** успешно загруженный профиль;
   остальные лежат только в очереди измерений. Показать другой файл должен
   интегратор (см. рецепт).
7. Остальной Python-набор тестов (`tests/`, кроме `test_desktop.py`) не
   прогонялся: правка в `xrdtoolkit/desktop/app.py` затрагивает только
   множество расширений и текст предупреждения, а `tests/test_desktop.py`
   (32 теста) прошёл полностью.
8. Не проверялось: работа `Importer` с очень большими каталогами (обход
   рекурсивный, список файлов не ограничен), поведение при символических
   ссылках и правах доступа (если канонический путь недоступен, сравнение
   идёт по абсолютному пути).

---

## 5. Точный рецепт интеграции в `qt/src/mainwindow.cpp`

Файл правит другой субагент, поэтому ниже — готовый код, который нужно
вставить. Публичные подписи `Bridge` не меняются.

### 5.1. `mainwindow.hpp`

```cpp
#include "dragdrop.hpp"
#include "worker.hpp"      // рядом с #include "core_bridge.hpp"

private:
    xrdqt::Importer* importer_ = nullptr;   // импорт файлов (очередь + библиотека)
    xrdqt::TaskRunner* runner_ = nullptr;   // фоновые задачи
```

### 5.2. Конструктор `MainWindow` (после `bridge_ = new Bridge();`)

```cpp
    importer_ = new xrdqt::Importer(*bridge_);
    runner_ = new xrdqt::TaskRunner(this);

    connect(runner_, &xrdqt::TaskRunner::progress, this,
            [this](int percent, const QString& message) {
                setStatus(tr("Фоновая задача: %1 % — %2").arg(percent).arg(message));
            });
    connect(runner_, &xrdqt::TaskRunner::finished, this,
            [this](quint64 generation, bool ok, const QString& error) {
                // Результат устаревшей задачи не трогает текущее состояние.
                if (generation != runner_->generation()) return;
                setBusy(false);
                if (!ok) {
                    setStatus(QString::fromStdString(error.toStdString()));
                    return;
                }
                refreshAll();
            });
```

В `setBusy` включайте и выключайте кнопки «Уточнить», «Оценить кандидатов» и
элементы, меняющие образец, фон и набор фаз: пока задача идёт, окно не должно
обращаться к мосту.

### 5.3. Диалоги открытия — один список форматов

```cpp
void MainWindow::onOpenProfile() {
    const QString path = QFileDialog::getOpenFileName(
        this, tr("Открыть профиль"), QString(),
        xrdqt::Importer::dialogFilter(xrdqt::ImportKind::Measurement));
    if (path.isEmpty()) return;
    openProfile(path);
}

void MainWindow::onOpenCif() {
    const QString path = QFileDialog::getOpenFileName(
        this, tr("Открыть структуру (CIF)"), QString(),
        xrdqt::Importer::dialogFilter(xrdqt::ImportKind::Reference));
    if (path.isEmpty()) return;
    openCif(path);
}
```

### 5.4. Перетаскивание: обрабатываем ВСЕ элементы

```cpp
void MainWindow::dragEnterEvent(QDragEnterEvent* event) {
    if (!event->mimeData()->hasUrls()) return;
    const QList<QUrl> urls = event->mimeData()->urls();
    for (int i = 0; i < urls.size(); ++i) {
        const QString local = urls.at(i).toLocalFile();
        if (local.isEmpty()) continue;
        xrdqt::ImportKind kind = xrdqt::ImportKind::Measurement;
        const QFileInfo info(local);
        // Каталог принимаем всегда: внутри могут лежать поддерживаемые файлы.
        if (info.isDir() ||
            xrdqt::Importer::classify(local.toStdString(), kind)) {
            event->acceptProposedAction();
            return;
        }
    }
}

void MainWindow::dropEvent(QDropEvent* event) {
    const QList<QUrl> urls = event->mimeData()->urls();
    std::vector<std::string> paths;
    for (const QUrl& url : urls) {
        const QString local = url.toLocalFile();
        if (!local.isEmpty()) paths.push_back(local.toStdString());
    }
    if (paths.empty()) return;
    event->acceptProposedAction();

    const xrdqt::ImportSummary summary = importer_->importPaths(paths, true);
    showImportSummary(summary);       // свой диалог с результатом по каждому файлу
    applyImportedReferences();        // библиотека эталонов → кандидаты
}
```

### 5.5. Показ результата импорта (по файлу) и перенос эталонов в кандидаты

```cpp
void MainWindow::showImportSummary(const xrdqt::ImportSummary& summary) {
    QString text;
    for (const xrdqt::ImportResult& result : summary.results) {
        const QString kind = (result.kind == xrdqt::ImportKind::Reference)
                                 ? tr("эталон") : tr("измерение");
        QString state;
        if (result.duplicate) {
            state = tr("дубликат");
        } else if (result.ok) {
            state = tr("принято");
        } else {
            state = tr("ошибка");
        }
        if (!text.isEmpty()) text += "\n";
        text += tr("%1 — %2 (%3): %4")
                    .arg(QString::fromStdString(result.path))
                    .arg(state)
                    .arg(kind)
                    .arg(QString::fromStdString(result.message));
    }
    text += tr("\n\nИтого: измерений %1, эталонов %2, ошибок %3, дубликатов %4")
                .arg(summary.measurements).arg(summary.references)
                .arg(summary.errors).arg(summary.duplicates);
    QMessageBox::information(this, tr("Импорт файлов"), text);
    setStatus(text);
}

void MainWindow::applyImportedReferences() {
    for (const xrdqt::PhaseModel& model : importer_->referenceLibrary()) {
        bool replaced = false;
        for (xrdqt::PhaseModel& existing : bridge_->sample.candidates_pool) {
            if (existing.phase.phase_id == model.phase.phase_id) {
                existing = model;
                replaced = true;
                break;
            }
        }
        if (!replaced) bridge_->sample.candidates_pool.push_back(model);
    }
    refreshCandidateList();
}
```

Если нужен список измерений в окне (в `mainwindow.hpp` уже есть
`QListWidget* file_list_`), заполняйте его так:

```cpp
    file_list_->clear();
    for (const std::string& path : importer_->measurementQueue()) {
        file_list_->addItem(QString::fromStdString(path));
    }
```

### 5.6. Тяжёлые операции — в фоне, с прогрессом и отменой

```cpp
void MainWindow::onEvaluateCandidates() {
    if (!bridge_->sample.loaded) { setStatus(tr("Сначала откройте профиль.")); return; }
    if (bridge_->sample.candidates_pool.empty()) {
        setStatus(tr("Откройте базу эталонов — список кандидатов будет отобран "
                     "по совпадению линий с пиками."));
        return;
    }
    setBusy(true);
    runner_->start([this](xrdqt::ProgressSink& sink) {
        // Тело задачи выполняется в отдельном потоке.
        // Здесь нельзя трогать виджеты и читать мост из потока окна.
        std::string error;
        sink.report(10, "Оценка кандидатов: пробная подгонка");
        if (sink.cancelled()) return;
        if (!bridge_->rank(bridge_->sample.radiation.components(), error)) {
            sink.fail(error);
            return;
        }
        sink.report(100, "Готово");
    });
}

void MainWindow::onRefine() {
    if (!bridge_->sample.loaded) { setStatus(tr("Сначала откройте профиль.")); return; }
    setBusy(true);
    runner_->start([this](xrdqt::ProgressSink& sink) {
        std::string error;
        sink.report(10, "Уточнение профиля");
        if (sink.cancelled()) return;
        if (!bridge_->refine(bridge_->sample.radiation.components(), error)) {
            sink.fail(error);
            return;
        }
        sink.report(100, "Готово");
    });
}
```

Кнопка отмены:

```cpp
    connect(cancel_button, &QPushButton::clicked, this, [this]() {
        runner_->cancel();
        setStatus(tr("Задача прерывается…"));
    });
```

**Важно о поколениях:** если пользователь успел поменять образец, фон или набор
фаз и запустить новую задачу, `TaskRunner::start` отменяет предыдущую и ждёт
её выхода; сигнал `finished` придёт с её номером поколения, а проверка
`generation != runner_->generation()` в обработчике не даст старому результату
затереть новый. Мост при этом трогает только поток задачи, окно — только после
сигнала `finished`.

### 5.7. Меню «Вид»: остаток ΔI и прореживание кривой

```cpp
    QAction* residual = view_menu->addAction(tr("Остаток ΔI = Iнабл − Iрасч"));
    residual->setCheckable(true);
    connect(residual, &QAction::toggled, this, [this](bool checked) {
        plot_->setResidualVisible(checked);
    });

    QAction* decimation = view_menu->addAction(tr("Прореживать экранную кривую"));
    decimation->setCheckable(true);
    connect(decimation, &QAction::toggled, this, [this](bool checked) {
        plot_->setDecimationEnabled(checked);   // расчёт и экспорт не меняются
    });
```

### 5.8. Освобождение памяти

`Importer` хранит ссылку на мост, а мост живёт до конца окна, поэтому в
`~MainWindow()` достаточно удалить `importer_` (мост удаляется там же):

```cpp
MainWindow::~MainWindow() {
    delete importer_;
    delete bridge_;
}
```

---

## 6. Файлы отчёта

* `/workspace/agents/E_desktop.diff` — изменения относительно базовой копии
  (`diff -ru base E_desktop --exclude=.venv --exclude=build --exclude=build_core
  --exclude=__pycache__`). Новые файлы (`dragdrop.*`, `worker.*`, `qt/tools/*`,
  `tools/measure_fps.py`) в diff попадают строками «Only in …» — их содержимое
  лежит в рабочей копии.
* `/workspace/agents/E_desktop_new_files.diff` — дополнительно: содержимое
  новых файлов обычным diff (`diff -ruN`), для удобства ревью.
* `/workspace/agents/E_desktop.md` — этот отчёт.
