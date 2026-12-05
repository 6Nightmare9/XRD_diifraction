# Исходный прогон xrdtoolkit 2.1 (объединённая ветка)

**Ветка:** `release/2.1-srw` (рабочее дерево), база — `release/2.1-windows` (`d6a2e4d`),
в неё влит `main` (`aad5c66`) с данными.
**Дата прогона:** 05.12.2026.

## 1. Источники и данные

| Что | Коммит / файл | Контрольная сумма или число |
|---|---|---|
| Код 2.1 | `origin/release/2.1-windows` = `d6a2e4d` | 17 коммитов впереди `main` |
| Данные | `origin/main` = `aad5c66` «Add SrW N5 measurement and CIF reference data» | 59 файлов: 58 CIF + 1 измерение |
| Измерение | `data/measurements/SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi` | 37 327 Б в репозитории (LF), 37 892 Б исходник (CRLF); после нормализации окончаний строк оба дают SHA-256 `b5406f2dfe57a0ab1fcda966ab350ea8677a0b85d803e582c779a2465592685c` — содержимое идентично |
| Структуры | `data/cif/*.cif` | 58 файлов (магнетит, гематит, шпинели, металлы, W-гексаферриты; `57_SrWCo2.cif` — SrCo₂Fe₁₆O₂₇, a = 5,89464 Å, c = 32,7411 Å) |

Измерение в репозитории — то же самое, что прислал пользователь: замены на синтетику не
было, SHA-256 сверены по содержимому.

## 2. Сборка

| Компонент | Инструмент | Версия |
|---|---|---|
| Ядро и окно (Linux) | g++ (Debian 12.2.0-14+deb12u1) | 12.2.0 |
| Ядро и окно (Windows) | mingw-w64-x86_64-gcc (MSYS2, под Wine) | 16.2.0-7 |
| Qt5 (Linux) | Debian qtbase5-dev, libqt5charts5-dev | 5.15.8 |
| Qt5 (Windows) | MSYS2 mingw-w64-x86_64-qt5-base | 5.15.19 |
| Сборка | CMake | 3.25.1 |

Конфигурация: `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release` (ядро + окно + тесты),
Windows: `cmake -S core -B core/build-windows -DCMAKE_TOOLCHAIN_FILE=cmake/toolchains/mingw-w64-x86_64.cmake
-DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON`.

**Собранные здесь бинарники:** `build/core/xrd-core`, `build/core/xrdcore_tests`,
`build/qt/xrdtoolkit-qt`, `core/build-windows/xrd-core.exe`,
`core/build-windows/xrdcore_tests.exe`, `windows_build/xrdtoolkit-qt.exe`.
**Готовые бинарники из репозитория:** `core/bin/xrd-core`, `core/bin/xrdcore_tests`,
`core/bin/xrd-core.exe`, `core/bin/xrdcore_tests.exe`, `windows_build/*` — они
взяты из предыдущей сборки 2.0 и в текущем прогоне не использовались; все числа
ниже получены на бинарниках, собранных заново из исходников текущей ветки.

## 3. Исходный прогон

| Проверка | Результат | Числа |
|---|---|---|
| Тесты ядра | PASS | 166 тестов, 0 провалов |
| CTest из корня | PASS | 3/3 (`xrdcore_tests`, `xrdcore_engine_tests`, `xrdtoolkit_qt_acceptance_state`) |
| Чтение реального `.mdi` | PASS | 4501 точка, 5–95°, шаг 0,02°, λ = 1,54184 Å (из заголовка), σ = null («файл не содержит столбца σ»), хвост «-1. 0. 0.» отделён |
| Импорт коллекции `data/cif` | **FAIL (2 из 58)** | 56 разобраны; `37_SrNi2Fe16O27_W.cif` и `38_SrMg2Fe16O27_W.cif` — параметры ячейки заданы внутри `loop_` (формат FullProf), разбор их не видит: «в CIF нет параметров ячейки» |

Команда импорта коллекции:

```
for f in data/cif/*.cif; do xrd-core cif --input "$f" --wavelength 1.54184 --phases-out /tmp/ph.json; done
```

## 4. Что позволяет и не позволяет среда

| Действие | Возможно в этой среде | Как |
|---|---|---|
| Сборка ядра и окна для Linux | да | CMake + g++ 12, Qt 5.15.8 |
| Кросс-сборка Windows-бинарников | да | mingw-w64 (Debian) для ядра и MSYS2 g++ 16.2 под Wine для окна на Qt5 |
| Запуск Windows-бинарников | да, под Wine 8.0 | `WINEPREFIX=… wine …` |
| Интерактивная работа с окном Qt | да, в виртуальном дисплее | Xvfb + xdotool + снимки `import`; это проверка под Linux-сборкой, а не на Windows |
| Самопроверка окна (`--self-test`) | да | `xrdtoolkit-qt --self-test <файл .mdi>` |
| Проверка распакованного Windows-архива | да | `verify_distribution.py --dist-dir … --runner wine` |
| **Нативный запуск на Windows** | **нет** | среды Windows нет; проверяет пользователь |
| **Вид окна на Windows** | **нет** | то же |
| PyCharm, `C:\Users\Nightmare\Desktop` | нет | доступа к машине пользователя нет |

## 5. Обнаруженные на исходном прогоне дефекты

1. **Импорт CIF с петлёй по фазам** (`core/src/cif.cpp`): два файла коллекции не читаются —
   см. раздел 3. Передано субагенту «import».
2. Остальные проверки предыдущего цикла (Unicode-пути, автономность тестов, `0xC0000139`,
   строгая проверка дистрибутива) на объединённой ветке проходят — см.
   `acceptance/verify_report.txt`.
