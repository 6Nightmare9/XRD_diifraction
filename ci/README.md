# Windows CI: сборка текущего коммита

`windows-release.yml` — описание CI для GitHub Actions: две задачи.

* **linux-distribution** — пересборка с нуля (ядро, окно на Qt5 через MSYS2 под
  Wine), упаковка Windows-архива, строгая проверка распакованного архива
  (`tools/verify_distribution.py --dist-dir --runner wine`) и выгрузка артефактов.
* **windows-native** — нативная сборка ядра и тестов MinGW-w64 на
  `windows-2022` и запуск 166 тестов и строгой проверки поставки.

## Как включить

Файл должен лежать в `.github/workflows/`. Добавить его в репозиторий можно
двумя способами:

1. **В браузере**: GitHub → «Add file» → «Create new file» → путь
   `.github/workflows/windows.yml`, содержимое — из `ci/windows-release.yml`.
2. **Локально**: скопировать файл в `.github/workflows/` и отправить коммит
   своим токеном или через GitHub Desktop/веб-интерфейс. Обычный
   персональный токен (PAT) без области `workflow` такую правку отклонит:
   «refusing to allow a Personal Access Token to create or update workflow». Для
   этой цели нужен токен с областью `workflow` либо classic PAT с правом
   `repo`.

Проверка, что описание корректно:

```
python -c "import yaml; yaml.safe_load(open('ci/windows-release.yml'))"
```
