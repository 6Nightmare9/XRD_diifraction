"""Регрессионные проверки метаданных релиза 2.1.

Проверяются два пункта технического задания:

* (2.3) окончания строк: правила .gitattributes должны совпадать с
  требованиями упаковщика (tools/check_line_endings.py), а checkout
  на Windows (core.autocrlf=true) не должен ломать сборку архива —
  ровно тот дефект, из-за которого сборка падала до запуска приложения;
* (3) версия поставки 2.1.0 (везде одна и та же) и полный SHA исходников
  в манифесте Windows-поставки.

Тесты не требуют сети и работают с временными каталогами.
"""

from __future__ import annotations

import importlib.util
import sys
import json
import re
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools"

#: Согласованная версия релиза.
RELEASE_VERSION = "2.1.0"

#: Измерение пользователя: файл данных, который нельзя переписывать.
MEASUREMENT = (ROOT / "data" / "measurements"
               / "SrW_relax_Co3O4_X=2_1400\u00b0C_16h_241126_N5.mdi")

#: Правила .gitattributes, которые были до правки: только по расширениям.
OLD_GITATTRIBUTES = """\
*.bat text eol=crlf
*.cmd text eol=crlf
*.sh text eol=lf
*.py text eol=lf
*.cpp text eol=lf
*.hpp text eol=lf
*.md text eol=lf
*.json text eol=lf
"""


def load_tool(name: str):
    """Загружает модуль из tools/ (каталог tools не является пакетом).

    Модуль обязательно регистрируется в sys.modules: иначе декоратор
    @dataclass не находит класс в sys.modules и сборка тестов падает.
    """
    spec = importlib.util.spec_from_file_location(name, TOOLS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


check_line_endings = load_tool("check_line_endings")


def git(args: list[str], cwd: Path) -> str:
    """Выполняет команду git и возвращает её вывод."""
    proc = subprocess.run(["git", "-C", str(cwd), *args],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        raise AssertionError(
            f"git {' '.join(args)} вернул код {proc.returncode}: {proc.stderr}")
    return proc.stdout.strip()


# ---------------------------------------------------------------------------
# (2.3) Окончания строк и сборка архива
# ---------------------------------------------------------------------------

def _copy_checked_files(repo: Path) -> None:
    """Копирует в временный репозиторий файлы, которые проверяет упаковщик."""
    for path in check_line_endings.iter_repo_files(ROOT):
        target = repo / path.relative_to(ROOT)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, target)
    # Файлы, которые не проверяются, но должны остаться нетронутыми:
    # измерение пользователя, картинка и база SQLite.
    for extra in (MEASUREMENT,
                  ROOT / "acceptance" / "mixture_70_30.png",
                  ROOT / "baseline" / "probes" / "powcod" / "column_ic.sq"):
        if extra.is_file():
            target = repo / extra.relative_to(ROOT)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(extra, target)


def _make_temp_repo(tmp_path: Path, name: str, gitattributes: str) -> Path:
    """Готовит репозиторий с заданными правилами окончаний строк."""
    repo = tmp_path / name
    repo.mkdir(parents=True)
    git(["init", "-q"], repo)
    _copy_checked_files(repo)
    # Правила пишутся ПОСЛЕ копирования файлов: копия .gitattributes из
    # репозитория иначе перезаписала бы заданные и контрольный тест перестал
    # бы воспроизводить прежнее поведение.
    (repo / ".gitattributes").write_text(gitattributes, encoding="utf-8",
                                         newline="\n")
    # Файл пользователя с окончаниями строк CRLF: измерение приходит
    # с прибора, и переписывать его нельзя.
    user_data = repo / "user" / "measurement.mdi"
    user_data.parent.mkdir(parents=True, exist_ok=True)
    user_data.write_bytes(b"header CRLF\r\n1.0 2.0 3.0\r\n")
    git(["add", "-A"], repo)
    git(["-c", "user.name=Проверка", "-c", "user.email=proverka@example.invalid",
         "commit", "-qm", "состояние репозитория"], repo)
    return repo


def _windows_checkout(repo: Path) -> None:
    """Checkout как на Windows: core.autocrlf=true.

    Файлы перед checkout удаляются: иначе Git переиспользует их из индекса
    и не перепишет окончания строк по новым правилам.
    """
    git(["config", "core.autocrlf", "true"], repo)
    for path in sorted(repo.rglob("*")):
        if path.is_file() and ".git" not in path.parts:
            path.unlink()
    git(["checkout", "--force", "--", "."], repo)


def test_windows_checkout_matches_packager_expectations(tmp_path):
    """Чистый Windows-checkout даёт окончания строк, которых ждёт упаковщик.

    Именно этот дефект ломал сборку архива: CMakeLists.txt приходил
    с CRLF, а tools/build_release.py требовал LF и падал до запуска
    приложения.
    """
    repo = _make_temp_repo(tmp_path, "windows_checkout",
                           (ROOT / ".gitattributes").read_text(encoding="utf-8"))
    _windows_checkout(repo)

    # Файл без расширения — раньше под правила .gitattributes не попадал.
    assert b"\r\n" not in (repo / "CMakeLists.txt").read_bytes()
    assert b"\r\n" not in (repo / "tools" / "build_release.py").read_bytes()
    assert b"\r\n" not in (repo / "core" / "include" / "xrd"
                             / "version.hpp").read_bytes()

    # Windows-лаунчеры — CRLF (этого требует упаковщик).
    launcher = (repo / "tools" / "run_windows_check.bat").read_bytes()
    assert launcher.count(b"\n") == launcher.count(b"\r\n")
    assert launcher.count(b"\r\n") > 0

    # Упаковщик не упадёт: проверка не находит нарушений.
    problems, checked = check_line_endings.check_repository(repo)
    assert problems == [], [problem.format() for problem in problems][:10]
    assert checked > 0


def test_old_rules_break_windows_checkout(tmp_path):
    """Контроль: правила по расширениям ломают Windows-checkout.

    Проверка показывает, что тест выше ловит именно тот дефект:
    с прежними правилами .gitattributes файл без расширения приходит
    с CRLF, и упаковщик падает.
    """
    repo = _make_temp_repo(tmp_path, "old_rules", OLD_GITATTRIBUTES)
    _windows_checkout(repo)

    assert b"\r\n" in (repo / "CMakeLists.txt").read_bytes()
    problems, _ = check_line_endings.check_repository(repo)
    assert problems, "ожидались нарушения окончаний строк"
    assert any("CMakeLists.txt" in problem.source for problem in problems)


def test_measurement_file_survives_windows_checkout(tmp_path):
    """Файл измерений не переписывается: байты пользователя сохраняются."""
    repo = _make_temp_repo(tmp_path, "measurement",
                           (ROOT / ".gitattributes").read_text(encoding="utf-8"))
    _windows_checkout(repo)

    relative = MEASUREMENT.relative_to(ROOT)
    assert (repo / relative).read_bytes() == MEASUREMENT.read_bytes()

    # Измерение, пришедшее с CRLF, остаётся с CRLF — нормализация его не
    # касается (правило *.mdi -text).
    user_data = (repo / "user" / "measurement.mdi").read_bytes()
    assert user_data == b"header CRLF\r\n1.0 2.0 3.0\r\n"


def test_gitattributes_agrees_with_checker_rules():
    """Каждое правило проверки имеет такое же правило в .gitattributes."""
    for suffix in sorted(check_line_endings.CRLF_REQUIRED_SUFFIXES):
        output = git(["check-attr", "eol", "--", f"проверка{suffix}"], ROOT)
        assert output.endswith("eol: crlf"), output
    for suffix in sorted(check_line_endings.LF_ONLY_SUFFIXES):
        output = git(["check-attr", "eol", "--", f"проверка{suffix}"], ROOT)
        assert output.endswith("eol: lf"), output


def test_binary_and_data_files_are_not_normalized():
    """Двоичные файлы и данные пользователя не переписываются."""
    for name in ("картинка.png", "модуль.dll", "архив.zip", "база.sq",
                 "измерение.mdi"):
        output = git(["check-attr", "text", "--", name], ROOT)
        assert "text: unset" in output, output


def test_line_ending_diagnostics_name_expected_and_actual():
    """Диагностика называет и ожидаемое, и фактическое окончание строки."""
    # Байтовый литерал может содержать только ASCII: не-ASCII текст
    # кодируется явно (иначе Python 3.11 роняет сборку тестов).
    problems = check_line_endings.check_bytes("проверка.txt",
                                             "строка\r\n".encode("utf-8"))
    assert problems
    assert "ожидается окончание строки LF" in problems[0].message
    assert "CRLF" in problems[0].message

    problems = check_line_endings.check_bytes("проверка.bat",
                                             "строка\n".encode("utf-8"))
    assert problems
    assert "ожидается окончание строки CRLF" in problems[0].message
    assert "найдено LF" in problems[0].message


def test_repository_itself_passes_line_ending_check():
    """Рабочее дерево проходит ту же проверку, что и упаковщик."""
    problems, checked = check_line_endings.check_repository(ROOT)
    assert problems == [], [problem.format() for problem in problems][:10]
    assert checked > 0


# ---------------------------------------------------------------------------
# (3) Версия поставки и SHA исходников
# ---------------------------------------------------------------------------

def test_release_version_is_consistent():
    """Все источники версии называют одну и ту же версию 2.1.0."""
    import xrdtoolkit

    assert xrdtoolkit.__version__ == RELEASE_VERSION
    # Версия схемы выходных файлов не меняется.
    assert xrdtoolkit.SCHEMA_VERSION == "xrdtoolkit/2"

    pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert f'version = "{RELEASE_VERSION}"' in pyproject

    cmake = (ROOT / "CMakeLists.txt").read_text(encoding="utf-8")
    assert re.search(r"project\s*\(\s*xrdtoolkit\s+VERSION\s+"
                     + re.escape(RELEASE_VERSION), cmake)

    qt_cmake = (ROOT / "qt" / "CMakeLists.txt").read_text(encoding="utf-8")
    assert re.search(r"project\s*\(\s*xrdtoolkit_qt\s+VERSION\s+"
                     + re.escape(RELEASE_VERSION), qt_cmake)

    core_version = (ROOT / "core" / "include" / "xrd" / "version.hpp").read_text(
        encoding="utf-8")
    assert f'#define XRDCORE_VERSION_STR "{RELEASE_VERSION}"' in core_version

    # Версия окна: значение по умолчанию в заголовке и макрос от CMake.
    qt_version = (ROOT / "qt" / "src" / "version.hpp").read_text(encoding="utf-8")
    assert f'#define XRD_APP_VERSION "{RELEASE_VERSION}"' in qt_version
    assert 'XRD_APP_VERSION="${PROJECT_VERSION}"' in qt_cmake
    assert "XRD_APP_VERSION" in (ROOT / "qt" / "src" / "mainwindow.cpp").read_text(
        encoding="utf-8")


def test_windows_manifest_contains_full_sha(tmp_path):
    """Манифест Windows-поставки содержит полный SHA рабочего дерева."""
    package_windows = load_tool("package_windows")

    out = tmp_path / "windows"
    assert package_windows.main(["--out", str(out),
                                  "--skip-symbol-check"]) == 0

    manifest = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    revision = manifest["revision"]
    # Репозиторий может использовать SHA-1 или SHA-256 (формат объектов
    # задаётся при инициализации), поэтому принимаются оба длины.
    assert re.fullmatch(r"[0-9a-f]{40}|[0-9a-f]{64}", revision), revision

    head = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"],
                          capture_output=True, text=True).stdout.strip()
    assert revision == head

    # Тот же полный SHA — в текстовом манифесте.
    manifest_text = (out / "manifest.txt").read_text(encoding="utf-8")
    assert revision in manifest_text
    assert manifest.get("revision_short"), "короткий SHA тоже нужен"

    # Версия в манифесте совпадает с версией релиза и с именем архива.
    assert manifest["project"]["version"] == RELEASE_VERSION
    archive = package_windows.windows_archive_path(
        out, manifest["project"]["version"])
    assert archive.name == f"xrdtoolkit-{RELEASE_VERSION}-windows.zip"
    assert RELEASE_VERSION in archive.name


def test_full_archive_name_matches_version():
    """Имя полного архива совпадает с версией пакета и манифеста."""
    build_release = load_tool("build_release")
    import xrdtoolkit

    assert build_release.archive_name(RELEASE_VERSION) == (
        f"xrdtoolkit-{RELEASE_VERSION}-gui")
    assert build_release.archive_name(xrdtoolkit.__version__) == (
        f"xrdtoolkit-{xrdtoolkit.__version__}-gui")
