# Исходное состояние и воспроизведение падений (релиз 2.1, цикл 05–06.12.2026)

**База:** `release/2.1-srw` = `fa90f3a8872ebfa87ffaef49b118f80bbecd6b3bccac369cf5a7032a37256306`
(ветка обновлена, новых коммитов после `fa90f3a` нет). Рабочая ветка цикла —
`release/2.1-srw-fixes`.

## 1. Окружение

| Компонент | Версия |
|---|---|
| Python | 3.11.2 (Linux 5.10, x86-64) |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
| pytest | 9.2.0 |
| Компилятор C++ | g++ (Debian 12.2.0-14+deb12u1) 12.2.0; для Windows — mingw-w64 GCC (MSYS2) 16.2.0-7 |
| CMake | 3.25.1 |
| Qt5 | 5.15.8 (Linux), 5.15.19 (MSYS2, Windows) |
| Wine | 8.0 |

**Важно про NumPy:** `np.trapz` удалён в NumPy 2.0. В исполняемом коде проекта
это уже учтено (`xrdtoolkit/utils.py` — обёртка `trapezoid()`, `xrdtoolkit/crystal.py`
и `xrdtoolkit/analyze.py` — проверка `hasattr(np, "trapezoid")`), а в двух местах
тестов прямой вызов `np.trapz` остался.

## 2. Воспроизведение четырёх падений

Команда из ТЗ (Python 3.11, NumPy 2.4.6):

```
python -m pytest -q tests/test_cli.py::test_help_for_all_programs \
    tests/test_crystal.py::test_pseudo_voigt_unit_area_and_fwhm \
    tests/test_crystal.py::test_tch_unit_area_fwhm_and_difference \
    tests/test_gui.py::test_release_archive_first_run_in_path_with_spaces
```

| Тест | На Linux | На Windows 11 | Причина |
|---|---|---|---|
| `test_crystal.py::test_pseudo_voigt_unit_area_and_fwhm` | **FAIL** | **FAIL** | `np.trapz` удалён в NumPy 2.0 — `AttributeError` ещё до проверки площади профиля |
| `test_crystal.py::test_tch_unit_area_fwhm_and_difference` | **FAIL** | **FAIL** | то же |
| `test_cli.py::test_help_for_all_programs` | PASS | **FAIL** | фикстура `tests/conftest.py::run_cli()` подменяет окружение процесса на `{PYTHONPATH, PATH=/usr/bin:/bin, HOME=/tmp, MPLBACKEND}`: на Windows теряются `SystemRoot`, `PATHEXT` и кодовая страница, вывод идёт в ANSI, и справка падает с `UnicodeEncodeError` на символе «θ» |
| `test_gui.py::test_release_archive_first_run_in_path_with_spaces` | PASS | **FAIL** | на чистом Windows-checkout (`core.autocrlf=true`) файлы вроде `CMakeLists.txt` приходят с CRLF, а `tools/build_release.py` требует LF → упаковщик останавливается до запуска приложения. Причина — `.gitattributes` задаёт окончания строк только для части расширений |

Фактический вывод Linux-прогона (до правок):

```
FAILED tests/test_crystal.py::test_pseudo_voigt_unit_area_and_fwhm - AttributeError: module 'numpy' has no attribute 'trapz'
FAILED tests/test_crystal.py::test_tch_unit_area_fwhm_and_difference - AttributeError: module 'numpy' has no attribute 'trapz'
2 failed, 2 passed in 20.56s
```

Два Windows-дефекта воспроизведены по коду и по описанию симптома: оба возникают
из-за окружения и правил окончаний строк, а не из-за логики расчёта.

## 3. Исправления

| Ошибка | Причина | Файл и функция | Тест | Результат |
|---|---|---|---|---|
| Справка CLI падает на «θ» при перенаправлении вывода | кодировка вывода CLI зависела от кодовой страницы консоли; фикстура подменяла системное окружение | `xrdtoolkit/cli_common.py` — новая функция `configure_stdio()` (переводит `sys.stdout`/`sys.stderr` в UTF-8 с заменой); вызов в начале `main()` всех трёх программ (`cli_preprocess.py`, `cli_refine.py`, `cli_analyze.py`); `tests/conftest.py::run_cli()` — окружение берётся из `os.environ.copy()`, добавляются `PYTHONIOENCODING=utf-8` и `MPLBACKEND=Agg` | `tests/test_cli.py::test_cli_help_survives_output_redirection` (новый): запуск `--help` с перенаправлением вывода в файл **без** `PYTHONIOENCODING`, чтение файла как UTF-8, проверка «usage», кириллицы, «2θ» и «°» | три программы дают код 0 и читаемую справку; в тесте — кириллица, «2θ» и «°» сохраняются |
| `np.trapz` в тестах | функция удалена в NumPy 2.0 | `tests/test_crystal.py` — `np.trapz` → `trapezoid` из `xrdtoolkit.utils` (тот же общий помощник, что и в исполняемом коде; допуски и научный смысл проверок площади и FWHM не менялись) | `tests/test_crystal.py` (12 тестов) | 12 passed |

Прочие вызовы `np.trapz` в исполняемом коде проверены: `xrdtoolkit/analyze.py`
(`getattr(np, "trapezoid", None) or np.trapz` — короткое замыкание не evaluates
`np.trapz` при наличии `trapezoid`), `xrdtoolkit/crystal.py` (условное выражение) —
безопасны на NumPy 1.x и 2.x. Других прямых вызовов в исполняемом коде нет.

## 4. Что осталось за пределами этого документа

Окончания строк и сборка Python-архива (п. 2.3), версия 2.1.x и SHA исходников
в манифесте (п. 3), уточнение решёток фаз (п. 4) и сквозной прогон по SrW (п. 5) —
в отдельных отчётах `docs/REPORT_2_1_FIXES_RU.md`.
