@echo off
rem Проверка поставки xrdtoolkit на Windows: сборка, тесты, импорт .mdi, доли, окно, лаунчеры.
rem Логи пишутся в windows_check\\report.txt и windows_check\\report.json.
rem При ошибке код возврата сохраняется, сообщение остаётся на экране.
chcp 65001 >nul
setlocal
cd /d "%~dp0.."

set "PY=python"
if exist "venv\\Scripts\\python.exe" set "PY=venv\\Scripts\\python.exe"
if exist ".venv\\Scripts\\python.exe" set "PY=.venv\\Scripts\\python.exe"

if "%~1"=="" (
  echo Укажите путь к реальному файлу .mdi:
  echo     run_windows_check.bat "C:\\путь\\к\\файлу.mdi"
  exit /b 2
)

"%PY%" tools\\windows_check.py --mdi "%~1" %2 %3 %4 %5 %6
set "CODE=%ERRORLEVEL%"
echo.
if not "%CODE%"=="0" (
  echo Проверка завершилась с ошибкой, код %CODE%. Логи: windows_check\\report.txt
) else (
  echo Проверка пройдена. Логи: windows_check\\report.txt
)
exit /b %CODE%
