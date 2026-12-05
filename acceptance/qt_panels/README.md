# Этап 3 — ручная проверка панелей Qt (под Wine)

Полный отчёт: [`docs/QT_PANELS_ACCEPTANCE_RU.md`](../../docs/QT_PANELS_ACCEPTANCE_RU.md).

* `screenshots/` — снимки **реально работающего окна** `xrdtoolkit-qt.exe`, сделанные через `import` (ImageMagick) по корневому окну Xvfb под **Wine 8.0**. Нативная Windows — `NOT RUN`.
* `gui_report.json`, `gui_report_report.csv` — экспорт отчёта из окна GUI (кнопка «Экспорт отчёта…»).
* `cli_phases.json`, `cli_cif.json`, `cli_refine.json`, `cli_rank.json` — выгрузки `core/bin/xrd-core.exe` для сверки с GUI.
* `SrW_N5_resample_0.01deg.mdi` — контрольный профиль 9001 точка, шаг 0,0100° (линейная передискретизация исходного SrW N5) для проверки пересчёта окна сглаживания на сетке 0,01°.
* `work/` — вспомогательные скрипты управления окном под Wine (`btn.sh` — щелчок, `setfield.sh` — ввод в поле, `grid.py`/`borders.py`/`hlines.py`/`vframes.py` — определение координат элементов по пикселям) и расчётные скрипты Python.

Ключевая находка этапа: **расчёт уточнения в GUI и CLI совпадает до 1e-9, а ранжирование — расходится** (GUI: ΔRwp 31,23 п.п., «неоднозначно»; CLI: ΔRwp 13,10 п.п., «recommended»), потому что `xrd-core rank` вычитает фон из данных и не включает фон в модель, а GUI считает пробную подгонку с фоном в модели. См. дефект **D5** в отчёте.
