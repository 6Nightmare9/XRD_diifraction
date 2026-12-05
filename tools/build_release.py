"""Сборка архива поставки xrdtoolkit.

В архив попадают: исходный код пакета (включая нативное окно и браузерный
интерфейс), три CLI-программы, конфигурация, базы эталонов, демонстрационные
данные, генератор синтетики, офлайн-конвертер COD, инструкция, отчёт по базам
и лаунчеры для Windows и Linux/macOS.

Запуск:
    python tools/build_release.py --out dist
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

#: Пакет xrdtoolkit лежит в корне репозитория, а скрипт запускается из
#: любого каталога: корень добавляется в путь импорта, иначе
#: `from xrdtoolkit import __version__` не находит пакет.
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

# Модуль проверки окончаний строк лежит рядом; добавляем его каталог в путь,
# чтобы скрипт работал и при запуске из другого каталога.
TOOLS_DIR = Path(__file__).resolve().parent
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

import check_line_endings  # noqa: E402  (импорт после правки sys.path)

BAT_LAUNCHER = """@echo off
rem Запуск графического интерфейса xrdtoolkit (Windows).
rem Двойной щелчок по этому файлу — и откроется браузер с интерфейсом.
chcp 65001 >nul
setlocal
cd /d "%~dp0"

set "PY=python"
if exist "venv\\Scripts\\python.exe" set "PY=venv\\Scripts\\python.exe"
if exist ".venv\\Scripts\\python.exe" set "PY=.venv\\Scripts\\python.exe"

"%PY%" -c "import numpy, scipy, matplotlib" >nul 2>&1
if errorlevel 1 (
  echo Не найдены зависимости NumPy / SciPy / Matplotlib.
  echo Установите их один раз командой:
  echo     python -m pip install -r requirements.txt
  echo Затем запустите этот файл ещё раз.
  pause
  exit /b 1
)

if not exist "results" mkdir "results"
"%PY%" -m xrdtoolkit.gui --port 8765 --work-dir "%~dp0results"
echo.
echo Сервер остановлен. Нажмите любую клавишу, чтобы закрыть окно.
pause >nul
endlocal
"""

BAT_DESKTOP_LAUNCHER = """@echo off
rem Запуск нативного окна xrdtoolkit (Windows): всё в одном окне, без браузера.
chcp 65001 >nul
setlocal
cd /d "%~dp0"

set "PY=python"
if exist "venv\\Scripts\\python.exe" set "PY=venv\\Scripts\\python.exe"
if exist ".venv\\Scripts\\python.exe" set "PY=.venv\\Scripts\\python.exe"

"%PY%" -c "import numpy, scipy, matplotlib, tkinter" >nul 2>&1
if errorlevel 1 (
  echo Не найдены зависимости NumPy / SciPy / Matplotlib / tkinter.
  echo Установите их один раз командой:
  echo     python -m pip install -r requirements.txt
  echo Затем запустите этот файл ещё раз.
  pause
  exit /b 1
)

if not exist "results" mkdir "results"
"%PY%" -m xrdtoolkit.desktop --work-dir "%~dp0results"
endlocal
"""

QT_LAUNCHER = """@echo off
rem Запуск нативного окна xrdtoolkit на Qt5 (Windows): собранная поставка
rem windows_build\\xrdtoolkit-qt.exe со всеми DLL и платформенным плагином.
rem Python для этого окна не нужен.
chcp 65001 >nul
setlocal
cd /d "%~dp0"

if not exist "windows_build\\xrdtoolkit-qt.exe" (
  echo Не найден windows_build\\xrdtoolkit-qt.exe — соберите поставку:
  echo     QT_WIN=^<путь к Qt5 для Windows^> sh tools/build_qt_windows.sh
  pause
  exit /b 1
)

rem Путь указывается целиком: лаунчер работает и при запуске из другой
rem директории, и в каталоге с пробелами и кириллицей.
start "xrdtoolkit" "%~dp0windows_build\\xrdtoolkit-qt.exe" %*
endlocal
"""

SH_DESKTOP_LAUNCHER = """#!/bin/sh
# Запуск нативного окна xrdtoolkit (Linux / macOS).
cd "$(dirname "$0")" || exit 1

PY=python3
command -v "$PY" >/dev/null 2>&1 || PY=python

"$PY" -c "import numpy, scipy, matplotlib, tkinter" >/dev/null 2>&1 || {
  echo "Не найдены зависимости NumPy / SciPy / Matplotlib / tkinter."
  echo "Установите их один раз командой:"
  echo "    $PY -m pip install -r requirements.txt"
  exit 1
}

mkdir -p results
"$PY" -m xrdtoolkit.desktop --work-dir "$(pwd)/results"
"""

SH_LAUNCHER = """#!/bin/sh
# Запуск графического интерфейса xrdtoolkit (Linux / macOS).
cd "$(dirname "$0")" || exit 1

PY=python3
command -v "$PY" >/dev/null 2>&1 || PY=python

"$PY" -c "import numpy, scipy, matplotlib" >/dev/null 2>&1 || {
  echo "Не найдены зависимости NumPy / SciPy / Matplotlib."
  echo "Установите их один раз командой:"
  echo "    $PY -m pip install -r requirements.txt"
  exit 1
}

mkdir -p results
"$PY" -m xrdtoolkit.gui --port 8765 --work-dir "$(pwd)/results"
"""

DEPENDENCIES_NOTE = """# Зависимости

Графический интерфейс и три CLI-программы работают на Python 3.9+ и требуют:

| Пакет      | Версия   | Назначение                                  |
|------------|----------|---------------------------------------------|
| numpy      | >= 1.21  | массивы и численные операции                |
| scipy      | >= 1.9   | оптимизация (least_squares), сплайны, фильтры |
| matplotlib | >= 3.5   | графики PNG (работа без дисплея, Agg)        |

Нативное окно дополнительно требует `tkinter`: в официальных сборках Python
для Windows и macOS он входит в поставку; в Linux его может не быть, тогда
установите пакет `python3-tk` (`sudo apt install python3-tk`).

Опционально: `PyYAML` — если конфигурацию нужно хранить в YAML
(в поставке используется JSON, PyYAML не требуется).

## Установка

Один раз на компьютере:

```
python -m pip install -r requirements.txt
```

## Почему в архиве нет готовых библиотек

Архив собирается в офлайн-среде без доступа к сети, поэтому сторонние
пакеты (numpy, scipy, matplotlib) в него не вложены: их бинарные файлы
зависят от версии Python, разрядности и операционной системы. Установка
занимает одну команду и выполняется один раз.

Если Python не установлен — поставьте Python 3.9–3.12 с официального сайта
python.org (для Windows отметьте галочку «Add python.exe to PATH»).
"""

RELEASE_README = """# xrdtoolkit — поставка

Локальная обработка порошковых рентгеновских дифрактограмм: нативное окно на
кнопках, браузерный интерфейс с пакетной очередью drag-and-drop и три программы
командной строки — всё на одном расчётном ядре.

## Быстрый старт (Windows)

1. Установите Python 3.9+ (при установке отметьте «Add python.exe to PATH»).
2. Откройте командную строку в этом каталоге и выполните один раз:
   `python -m pip install -r requirements.txt`
3. Дважды щёлкните по файлу `start_desktop.bat` — откроется **нативное окно**
   (всё в одном окне, браузер не нужен).
4. Нажмите «Демо-данные», затем «Обработать», затем откройте вкладку
   «Результат».

Альтернатива — браузерный интерфейс: `start_gui.bat`.

## Быстрый старт (Linux / macOS)

```
python3 -m pip install -r requirements.txt
./start_desktop.sh          # нативное окно
./start_gui.sh              # браузерный интерфейс
```

## Что внутри

```
xrdtoolkit/            исходный код пакета (нативное окно, веб-интерфейс, ядро)
core/                  вычислительное ядро C++17 (исходники, тесты, бинарники)
core/bin/xrd-core      исполняемый файл ядра для Linux/macOS
core/bin/xrd-core.exe  исполняемый файл ядра для Windows (x86-64)
qt/bin/xrdtoolkit-qt   нативное окно на Qt5 (Linux)
data/reference_db.csv  учебная база эталонов (синтетические записи помечены)
data/reference_db_cod_sample.csv  демо-база из 6 реальных фаз COD (CC0)
examples/data/         демонстрационные дифрактограммы (.xy)
examples/config_example.json  конфигурация пакета
tools/                 генератор синтетики, сборщики базы эталонов, конвертеры COD и POW COD
docs/USER_GUIDE_RU.md  подробная инструкция исследователя
docs/CORE_ENGINE_RU.md  вычислительное ядро: сборка, команды, сверка с эталоном
docs/MIGRATION_RU.md   что изменилось в версии 2.0 и что осталось непроверенным
docs/DATABASES_RU.md   сравнение баз эталонов и офлайн-конвертер COD
docs/WINDOWS_CHECK_RU.md  как проверить поставку на Windows и что прислать обратно
docs/DEFECTS_RU.md     таблица дефектов: воспроизведение, исправление, тест, результат
docs/ACCEPTANCE_RU.md  отчёты приёмки: смесь 70/30 и реальный образец
windows_build/         Windows-поставка окна на Qt5: exe, DLL Qt5, платформенный плагин
windows.zip            готовая автономная Windows-поставка (тот же проверенный архив:
                      ядро, окно, тесты, DLL, плагин, testdata/, манифест)
start_qt.bat           лаунчер окна на Qt5 (Windows), Python не нужен
start_desktop.bat / start_desktop.sh  лаунчеры нативного окна на tkinter
start_gui.bat / start_gui.sh          лаунчеры браузерного интерфейса
acceptance/            машиночитаемые результаты приёмки и графики
tools/windows_check.py + tools/run_windows_check.bat  самопроверка поставки на Windows
results/               каталог результатов (создаётся при первом запуске)
```

## Нативное окно на Qt5

В поставке есть собранное окно `qt/bin/xrdtoolkit-qt` — это нативное
приложение на C++/Qt5 поверх того же вычислительного ядра: перетаскивание
`.mdi` в окно, выбор излучения (одночастотный режим, дублет Cu Kα1/Kα2 или
свой набор), расчёт и ручная правка фона, правка пиков, уточнение, оценка
кандидатов по пробной подгонке и экспорт отчёта.

Собрать его из исходников (нужны Qt5 Widgets и Qt5 Charts):

```
sudo apt-get install -y qtbase5-dev libqt5charts5-dev
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/qt/xrdtoolkit-qt
```

Под Windows окно на Qt5 поставляется собранным: каталог `windows_build/`
содержит `xrdtoolkit-qt.exe`, DLL Qt5 и зависимости, а также платформенный
плагин `platforms/qwindows.dll`. Запуск — `start_qt.bat` (Python не нужен).

Повторная сборка Windows-поставки (кросс-компиляция, mingw-w64 + Qt5 для Windows):

```
QT_WIN=<путь к Qt5 для Windows> sh tools/build_qt_windows.sh
```

Альтернативный вариант для Windows — окно на tkinter (`start_desktop.bat`).

## Проверка поставки на Windows

```
tools\\run_windows_check.bat "путь\\к\\образец.mdi"
```

Скрипт собирает ядро, запускает `ctest`, читает реальный `.mdi`, считает доли
фаз на смеси 70/30, выполняет самопроверку окна и запускает лаунчеры. Логи —
в `windows_check/report.txt` и `windows_check/report.json`; подробности —
в `docs/WINDOWS_CHECK_RU.md`.

Для запуска окна на Qt5 на машине нужны библиотеки Qt5:

```
sudo apt-get install -y libqt5widgets5 libqt5charts5
./qt/bin/xrdtoolkit-qt образец.mdi
```

## Вычислительное ядро

Расчёты выполняет ядро на C++17 (только стандартная библиотека, без внешних
зависимостей). Готовые файлы лежат в `core/bin`:

* `xrd-core` — Linux/macOS;
* `xrd-core.exe` — Windows x86-64.

Команды: `profile`, `background`, `peaks`, `metrics`, `refine` (полнопрофильное
уточнение Le Bail / Pawley) и `rank` (рекомендация фазы по пробной подгонке).
Каждая команда печатает JSON схемы `xrdtoolkit/2`:

```
core/bin/xrd-core profile --input образец.mdi
core/bin/xrd-core refine  --input образец.mdi --phases фазы.json
```

Пересобрать ядро из исходников (нужен CMake и компилятор C++17):

```
cd core
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

Подробности — в `docs/CORE_ENGINE_RU.md`.

## Программы командной строки

```
xrd-preprocess  подготовка профиля, фон, пики
xrd-refine      полнопрофильное разложение (Le Bail / Pawley)
xrd-analyze     поиск фаз, количественный анализ, размер и микроискажения
xrd-gui         браузерный графический интерфейс
```

Нативное окно: `python -m xrdtoolkit.desktop`.

В нативном окне есть вкладка «Расчёт по составу»: теоретический порошковый
паттерн по химической формуле, пространственной группе и параметрам ячейки
(либо по Z и плотности) — с таблицей линий, модельным графиком и выгрузкой
модели фазы в JSON для `xrd-refine`.

Подробности — в `docs/USER_GUIDE_RU.md`.
"""


class LineEndingError(RuntimeError):
    """Нарушение правил окончаний строк при сборке поставки."""

    def __init__(self, message: str, problems: list) -> None:
        super().__init__(message)
        self.problems = problems
        self.code = 1

    def report(self) -> None:
        """Печатает диагностическое сообщение со списком нарушений.

        Для каждого файла названы ожидаемое и фактическое окончание строки
        (см. tools/check_line_endings.py), поэтому по сообщению видно, что
        именно нужно исправить и в каком файле.
        """
        print(f"ОШИБКА: {self} (нарушений: {len(self.problems)}):", file=sys.stderr)
        for problem in self.problems:
            print(f"  {problem.format()}", file=sys.stderr)
        print("Подсказка: ожидаемое окончание строк задаёт .gitattributes, "
              "фактическое проверяет tools/check_line_endings.py; "
              "правила должны совпадать. Пересчитать индекс: "
              "git add --renormalize .", file=sys.stderr)


def archive_name(version: str) -> str:
    """Имя каталога и архива поставки: xrdtoolkit-<версия>-gui.

    Версия берётся из пакета (xrdtoolkit.__version__), поэтому имя архива
    всегда совпадает с версией в манифесте и в самом приложении.
    """
    return f"xrdtoolkit-{version}-gui"


def windows_archive_path(out_dir: Path, version: str) -> Path:
    """Путь к архиву Windows-поставки: xrdtoolkit-<версия>-windows.zip."""
    return out_dir / f"xrdtoolkit-{version}-windows.zip"


def _write_crlf(path: Path, text: str) -> None:
    """Записывает текст в формате CRLF (Windows-сценарии).

    Кодировка UTF-8 без BOM, окончания строк CRLF: так лаунчеры корректно
    выполняются в cmd.exe.
    """
    normalized = text.replace("\r\n", "\n").replace("\r", "\n").replace("\n", "\r\n")
    path.write_bytes(normalized.encode("utf-8"))


def _check_line_endings(paths: list[Path]) -> None:
    """Проверяет окончания строк у файлов; при нарушении прерывает сборку."""
    problems = []
    for path in paths:
        problems.extend(check_line_endings.check_file(path, path.name))
    if problems:
        raise LineEndingError(
            "нарушены правила окончаний строк в Windows-лаунчерах", problems)


def _check_archive_line_endings(archive_path: Path) -> None:
    """Проверяет окончания строк в записях готового архива."""
    problems, checked = check_line_endings.check_archive(archive_path)
    if problems:
        raise LineEndingError(
            "нарушены правила окончаний строк в архиве поставки", problems)
    print(f"Проверены окончания строк в архиве: {checked} записей.")


def _manifest_problems(layout_dir: Path, manifest_path: Path) -> list[str]:
    """Расхождения между манифестом Windows-поставки и её раскладкой.

    Манифест пишет tools/package_windows.py. Если он не совпадает с
    раскладкой, значит исполняемые файлы и DLL в архиве — из разных
    сборок; такой архив нельзя отдавать пользователю.
    """
    problems: list[str] = []
    if not manifest_path.is_file():
        return [f"нет манифеста Windows-поставки: {manifest_path}"]
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as error:
        return [f"манифест Windows-поставки не читается: {error}"]
    entries = list(manifest.get("files") or []) + list(manifest.get("testdata") or [])
    if not entries:
        problems.append("в манифесте нет ни одного файла")
    for entry in entries:
        relative = entry.get("path", "")
        target = layout_dir / relative
        if not target.is_file():
            problems.append(f"файл из манифеста отсутствует: {relative}")
            continue
        digest = hashlib.sha256(target.read_bytes()).hexdigest()
        if digest != entry.get("sha256"):
            problems.append(f"SHA-256 не совпадает для {relative}: "
                            f"{digest} ≠ {entry.get('sha256')}")
    return problems


def _add(archive: zipfile.ZipFile, source: Path, arcname: str) -> None:
    archive.write(source, arcname)


def build(out_dir: Path, version: str) -> Path:
    # Правила окончаний строк проверяются до упаковки: нарушение в
    # репозитории означает, что в архив попадёт негодный Windows-лаунчер.
    repo_problems, repo_checked = check_line_endings.check_repository(ROOT)
    if repo_problems:
        raise LineEndingError(
            "нарушены правила окончаний строк в репозитории", repo_problems)
    print(f"Проверены окончания строк в репозитории: {repo_checked} файлов.")

    out_dir.mkdir(parents=True, exist_ok=True)
    name = archive_name(version)
    archive_path = out_dir / f"{name}.zip"
    staging = out_dir / "_staging" / name
    if staging.exists():
        shutil.rmtree(staging)
    staging.mkdir(parents=True)

    # 1. исходный код пакета
    shutil.copytree(ROOT / "xrdtoolkit", staging / "xrdtoolkit",
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    # 2. данные и конфигурация
    (staging / "data").mkdir(exist_ok=True)
    shutil.copy2(ROOT / "data" / "reference_db.csv", staging / "data" / "reference_db.csv")
    cod_sample = ROOT / "data" / "reference_db_cod_sample.csv"
    if cod_sample.is_file():
        shutil.copy2(cod_sample, staging / "data" / "reference_db_cod_sample.csv")
    local_db = ROOT / "data" / "reference_db_local.csv"
    if local_db.is_file():
        shutil.copy2(local_db, staging / "data" / "reference_db_local.csv")
    shutil.copytree(ROOT / "examples", staging / "examples",
                    ignore=shutil.ignore_patterns("__pycache__"))
    # локальные файлы CIF (источник расширенной базы эталонов)
    cif_dir = ROOT / "tests" / "data"
    if cif_dir.is_dir():
        target = staging / "examples" / "cod_cif"
        target.mkdir(parents=True, exist_ok=True)
        for cif in sorted(cif_dir.glob("*.cif")):
            shutil.copy2(cif, target / cif.name)
    # 3. инструменты
    shutil.copytree(ROOT / "tools", staging / "tools",
                    ignore=shutil.ignore_patterns("__pycache__"))
    # 4. документация (включая снимки экрана графического интерфейса)
    if (ROOT / "docs").is_dir():
        shutil.copytree(ROOT / "docs", staging / "docs",
                        ignore=shutil.ignore_patterns("__pycache__"))
    # 4a. вычислительное ядро C++ (исходники и собранные бинарники)
    core = ROOT / "core"
    if core.is_dir():
        (staging / "core").mkdir(exist_ok=True)
        shutil.copytree(core / "include", staging / "core" / "include")
        shutil.copytree(core / "src", staging / "core" / "src")
        for extra_dir in ("tests", "tools", "engine", "engine_tests"):
            if (core / extra_dir).is_dir():
                shutil.copytree(core / extra_dir, staging / "core" / extra_dir)
        for extra in ("CMakeLists.txt", "README.md"):
            if (core / extra).is_file():
                shutil.copy2(core / extra, staging / "core" / extra)
        binaries = core / "bin"
        if binaries.is_dir():
            shutil.copytree(binaries, staging / "core" / "bin")
        # Ресурсы тестов: тот же единственный список core/tests/testdata.txt,
        # который читают CMake, упаковщик и сами тесты. В полном архиве они
        # лежат в core/testdata — рядом с core/bin/xrdcore_tests.exe тесты
        # находят их сами, без дерева исходников и без XRD_SOURCE_DIR.
        testdata_list = core / "tests" / "testdata.txt"
        if testdata_list.is_file():
            for number, line in enumerate(
                    testdata_list.read_text(encoding="utf-8").splitlines(), start=1):
                stripped = line.strip()
                if not stripped or stripped.startswith("#"):
                    continue
                if "|" not in stripped:
                    print(f"ОШИБКА: {testdata_list}:{number}: нет разделителя «|»",
                          file=sys.stderr)
                    raise SystemExit(1)
                source, target = (part.strip() for part in stripped.split("|", 1))
                source_path = ROOT / source
                if not source_path.is_file():
                    print(f"ОШИБКА: нет ресурса тестов {source_path}", file=sys.stderr)
                    raise SystemExit(1)
                destination = staging / "core" / "testdata" / target
                destination.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source_path, destination)
    # 4b. нативное окно на Qt5 (исходники и собранный бинарник)
    qt = ROOT / "qt"
    if qt.is_dir():
        (staging / "qt").mkdir(exist_ok=True)
        if (qt / "src").is_dir():
            shutil.copytree(qt / "src", staging / "qt" / "src")
        if (qt / "CMakeLists.txt").is_file():
            shutil.copy2(qt / "CMakeLists.txt", staging / "qt" / "CMakeLists.txt")
        if (qt / "bin").is_dir():
            shutil.copytree(qt / "bin", staging / "qt" / "bin")
    # 4b-2. Windows-поставка нативного окна на Qt5 (exe + DLL + платформенный плагин)
    windows_build = ROOT / "windows_build"
    windows_dist = out_dir / "windows"
    if (windows_build / "xrdtoolkit-qt.exe").is_file():
        shutil.copytree(windows_build, staging / "windows_build",
                        ignore=shutil.ignore_patterns("obj", "*.log"))
        # Манифест сборки Windows-поставки (tools/package_windows.py): версия,
        # архитектура, компилятор и SHA-256 каждого файла — он едет вместе
        # с поставкой, чтобы архив можно было проверить, не собирая заново.
        for manifest_name in ("manifest.json", "manifest.txt"):
            manifest = windows_dist / manifest_name
            if manifest.is_file():
                shutil.copy2(manifest, staging / "windows_build" / manifest_name)
        # Тот же самый проверенный архив Windows-поставки едет в полном
        # архиве: пользователь получает ровно ту сборку, которую прошла
        # приёмку tools/verify_distribution.py --dist-dir.
        # Архив Windows-поставки: версия в имени совпадает с версией полного
        # архива. Старое имя (dist/windows.zip) тоже принимается — так
        # находят раскладки, собранные до появления версии в имени.
        windows_zip = windows_archive_path(out_dir, version)
        if not windows_zip.is_file():
            legacy_zip = windows_dist.with_suffix(".zip")
            windows_zip = legacy_zip if legacy_zip.is_file() else windows_zip
        if windows_zip.is_file():
            shutil.copy2(windows_zip, staging / "windows.zip")
        # Согласованность: манифест должен описывать ровно эту раскладку.
        if windows_dist.is_dir():
            problems = _manifest_problems(windows_dist,
                                          windows_dist / "manifest.json")
            if problems:
                for problem in problems:
                    print(f"ОШИБКА: {problem}", file=sys.stderr)
                raise SystemExit(1)
    # 4b-3. отчёты приёмки (машиночитаемые результаты и графики)
    acceptance = ROOT / "acceptance"
    if acceptance.is_dir():
        shutil.copytree(acceptance, staging / "acceptance",
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    if (ROOT / "CMakeLists.txt").is_file():
        shutil.copy2(ROOT / "CMakeLists.txt", staging / "CMakeLists.txt")
    # 4c. спецификация формата .mdi и эталонный читатель
    if (ROOT / "legacy_mdi").is_dir():
        shutil.copytree(ROOT / "legacy_mdi", staging / "legacy_mdi",
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    # 4d. базовая версия: отчёт о снимке и известных ошибках
    baseline = ROOT / "baseline"
    if baseline.is_dir():
        (staging / "baseline").mkdir(exist_ok=True)
        for extra in ("BASELINE.md", "BASELINE_MANIFEST.md", "known_issues.md",
                      "timings.json"):
            if (baseline / extra).is_file():
                shutil.copy2(baseline / extra, staging / "baseline" / extra)
    shutil.copy2(ROOT / "README.md", staging / "README.md")
    for extra in ("requirements.txt", "pyproject.toml"):
        if (ROOT / extra).exists():
            shutil.copy2(ROOT / extra, staging / extra)
    # 5. лаунчеры и инструкция
    # Windows-лаунчеры записываются в формате CRLF: с LF cmd.exe спотыкается
    # о метки и блоки, и сборка Windows-поставки падает.
    _write_crlf(staging / "start_gui.bat", BAT_LAUNCHER)
    (staging / "start_gui.sh").write_text(SH_LAUNCHER, encoding="utf-8")
    (staging / "start_gui.sh").chmod(0o755)
    _write_crlf(staging / "start_desktop.bat", BAT_DESKTOP_LAUNCHER)
    (staging / "start_desktop.sh").write_text(SH_DESKTOP_LAUNCHER, encoding="utf-8")
    (staging / "start_desktop.sh").chmod(0o755)
    if (staging / "windows_build" / "xrdtoolkit-qt.exe").is_file():
        _write_crlf(staging / "start_qt.bat", QT_LAUNCHER)
    (staging / "ЗАВИСИМОСТИ.md").write_text(DEPENDENCIES_NOTE, encoding="utf-8")
    (staging / "ИНСТРУКЦИЯ.md").write_text(RELEASE_README, encoding="utf-8")

    # 5a. проверка окончаний строк в Windows-лаунчерах
    launchers = [staging / "start_gui.bat", staging / "start_desktop.bat"]
    if (staging / "start_qt.bat").is_file():
        launchers.append(staging / "start_qt.bat")
    _check_line_endings(launchers)

    with zipfile.ZipFile(archive_path, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(staging.rglob("*")):
            if path.is_dir():
                continue
            arcname = Path(name) / path.relative_to(staging)
            _add(archive, path, str(arcname))
    # 5b. проверка окончаний строк в готовом архиве
    try:
        _check_archive_line_endings(archive_path)
    except LineEndingError:
        archive_path.unlink(missing_ok=True)
        raise
    shutil.rmtree(out_dir / "_staging", ignore_errors=True)
    return archive_path


def manifest(archive_path: Path) -> list[tuple[str, int]]:
    with zipfile.ZipFile(archive_path) as archive:
        return [(info.filename, info.file_size) for info in archive.infolist()]


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Сборка архива поставки xrdtoolkit")
    parser.add_argument("--out", default="dist", help="каталог для архива")
    parser.add_argument("--version", default=None, help="версия в имени архива")
    args = parser.parse_args(argv)

    from xrdtoolkit import __version__

    version = args.version or __version__
    out_dir = Path(args.out)
    try:
        archive_path = build(out_dir, version)
    except LineEndingError as error:
        # Код возврата сохраняется: 1 — найдены нарушения окончаний строк.
        error.report()
        return error.code
    files = manifest(archive_path)
    digest = hashlib.sha256(archive_path.read_bytes()).hexdigest()
    print(f"Архив: {archive_path}")
    print(f"Размер: {archive_path.stat().st_size / 1024 / 1024:.2f} МБ")
    print(f"Файлов: {len(files)}")
    print(f"SHA-256: {digest}")
    print("\nСостав архива:")
    for name, size in files:
        print(f"  {size:>9}  {name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
