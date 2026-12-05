"""Состояние сессии графического интерфейса.

Здесь живут: очередь файлов, параметры обработки, фоновая пакетная
обработка и сборка результатов для показа. Расчёт выполняет то же ядро
``xrdtoolkit.pipeline``, что и три CLI-программы, поэтому результаты
графического интерфейса и командной строки совпадают.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import threading
import traceback
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

from ..config import DEFAULT_CONFIG, build_config, deep_merge
from ..io_profiles import DATA_SUFFIXES, MDI_SUFFIXES, XRDML_SUFFIXES
from ..pipeline import run_analyze, run_preprocess, run_refine
from .. import spectrum as spectrum_module
from ..utils import common_root, make_sample_id, slugify, utc_now_iso

MODE_PEAKS = "peaks"
MODE_IDENTIFY = "identify"
MODE_REFINE = "refine"

MODE_LABELS = {
    MODE_PEAKS: "Найти пики",
    MODE_IDENTIFY: "Найти фазы по базе",
    MODE_REFINE: "Уточнить заданные фазы",
}

SUPPORTED_SUFFIXES = sorted(DATA_SUFFIXES | MDI_SUFFIXES | XRDML_SUFFIXES)

#: Сколько кандидатов оценивать при полной оценке (оценка долгая).
MAX_RANKED_CANDIDATES = 8

STATUS_READY = "ready"
STATUS_ERROR = "error"
STATUS_QUEUED = "queued"
STATUS_RUNNING = "running"
STATUS_DONE = "done"
STATUS_FAILED = "failed"


def package_root() -> Path:
    """Корень поставки: каталог, где лежат ``data/reference_db.csv`` и демо-данные."""
    here = Path(__file__).resolve()
    candidates = [here.parents[2], here.parents[1], Path.cwd()]
    for candidate in candidates:
        try:
            if (candidate / "data" / "reference_db.csv").exists():
                return candidate
        except OSError:  # pragma: no cover
            continue
    return here.parents[2]


def default_database() -> Path:
    root = package_root()
    for candidate in (root / "data" / "reference_db.csv",
                      Path.cwd() / "data" / "reference_db.csv"):
        if candidate.exists():
            return candidate
    return root / "data" / "reference_db.csv"


def package_config() -> Path | None:
    """Конфигурация пакета — база для графического интерфейса.

    Если в поставке есть ``examples/config_example.json``, интерфейс
    использует её, поэтому результаты GUI и CLI совпадают при одинаковых
    настройках.
    """
    root = package_root()
    for candidate in (root / "examples" / "config_example.json",
                      Path.cwd() / "examples" / "config_example.json"):
        if candidate.exists():
            return candidate
    return None


def demo_files() -> list[Path]:
    root = package_root()
    for candidate in (root / "examples" / "data", Path.cwd() / "examples" / "data"):
        if candidate.is_dir():
            return sorted(p for p in candidate.glob("*.xy"))
    return []


def file_fingerprint(path: Path) -> str:
    """Короткий отпечаток содержимого файла.

    Нужен, чтобы различить одноимённые файлы: браузер не передаёт полный
    путь перетащенного файла, поэтому показывается отпечаток содержимого.
    """
    digest = hashlib.sha1()
    try:
        stat = path.stat()
        digest.update(str(stat.st_size).encode("utf-8"))
        with path.open("rb") as fh:
            digest.update(fh.read(65536))
    except OSError:
        return "00000000"
    return digest.hexdigest()[:8]


@dataclass
class QueueItem:
    """Одна строка очереди."""

    id: str
    name: str
    source_path: str | None = None      # исходный путь на диске (если известен)
    stored_path: str | None = None      # сохранённая копия в каталоге сессии
    size: int = 0
    status: str = STATUS_READY
    message: str = ""
    needs_upload: bool = False          # сервер не видит файл — нужно передать содержимое
    fingerprint: str = ""               # короткий отпечаток содержимого
    sample_id: str | None = None
    result_dir: str | None = None
    stages: list[dict] = field(default_factory=list)
    results: dict = field(default_factory=dict)

    @property
    def usable(self) -> Path | None:
        if self.source_path and Path(self.source_path).exists():
            return Path(self.source_path)
        if self.stored_path and Path(self.stored_path).exists():
            return Path(self.stored_path)
        return None

    def as_dict(self) -> dict:
        return {
            "id": self.id,
            "name": self.name,
            "source_path": self.source_path,
            "stored_path": self.stored_path,
            "size": self.size,
            "status": self.status,
            "message": self.message,
            "needs_upload": self.needs_upload,
            "fingerprint": self.fingerprint,
            "sample_id": self.sample_id,
            "result_dir": self.result_dir,
            "stages": self.stages,
            "results": self.results,
        }


class Session:
    """Очередь, параметры и фоновая обработка одной сессии GUI."""

    def __init__(self, work_dir: Path | None = None, database: Path | None = None,
                 open_browser: bool = True) -> None:
        self.work_dir = Path(work_dir) if work_dir else package_root() / "results"
        self.work_dir.mkdir(parents=True, exist_ok=True)
        self.inputs_dir = self.work_dir / "inputs"
        self.configs_dir = self.work_dir / "configs"
        self.results_dir = self.work_dir / "results"
        for directory in (self.inputs_dir, self.configs_dir, self.results_dir):
            directory.mkdir(parents=True, exist_ok=True)
        self.database = Path(database) if database else default_database()
        self.open_browser = open_browser
        self._lock = threading.RLock()
        self._items: dict[str, QueueItem] = {}
        self._order: list[str] = []
        self._counter = 0
        self._executor = ThreadPoolExecutor(max_workers=1, thread_name_prefix="xrd-gui")
        self._running = False
        self._job_mode = MODE_IDENTIFY
        self._phase_model: str | None = None
        self.params: dict = self.default_params()

    # -- параметры ----------------------------------------------------------

    def default_params(self) -> dict:
        return {
            "mode": MODE_IDENTIFY,
            "two_theta_min": float(DEFAULT_CONFIG["preprocess"]["two_theta_min_deg"]),
            "two_theta_max": float(DEFAULT_CONFIG["preprocess"]["two_theta_max_deg"]),
            "wavelength": float(DEFAULT_CONFIG["wavelength_A"]),
            "wavelength_unit": "Å",
            "wavelength_source": "по умолчанию: Cu Kα1 = 1.5406 Å",
            "spectrum_mode": spectrum_module.MODE_SINGLE,
            "wavelength2": float(spectrum_module.CU_KA2_A),
            "spectrum_ratio": float(spectrum_module.KA2_RATIO),
            "spectrum_source": spectrum_module.SOURCE_USER,
            "background_method": DEFAULT_CONFIG["preprocess"]["background"]["method"],
            "peak_threshold_mode": "fraction",
            "peak_threshold_value": 0.02,
            "phase_model_path": "",
            "source_folder": "",
            "database_path": str(self.database),
            "advanced": {},
        }

    def set_params(self, payload: dict) -> dict:
        with self._lock:
            current = dict(self.params)
            for key, value in (payload or {}).items():
                if key not in current:
                    continue
                if key == "advanced":
                    current[key] = value if isinstance(value, dict) else {}
                elif key == "wavelength":
                    try:
                        current[key] = float(value)
                    except (TypeError, ValueError):
                        pass
                elif key in ("two_theta_min", "two_theta_max", "peak_threshold_value",
                             "wavelength2", "spectrum_ratio"):
                    try:
                        current[key] = float(value)
                    except (TypeError, ValueError):
                        pass
                else:
                    current[key] = value
            self.params = current
        return self.params

    @staticmethod
    def _float_param(value, fallback: float) -> float:
        """Число из параметров сессии (строки тоже допускаются)."""
        try:
            return float(str(value).strip().replace(",", "."))
        except (TypeError, ValueError):
            return float(fallback)

    def build_config(self) -> dict:
        """Итоговая конфигурация: умолчания ← конфиг пакета ← параметры GUI."""
        p = self.params
        base = package_config()
        cfg = build_config(config_path=base)
        cfg["wavelength_A"] = float(p["wavelength"])
        cfg["wavelength_source"] = p.get("wavelength_source") or "задано в графическом интерфейсе"
        # --- спектр излучения (контракт §1) ---------------------------------
        # В конфигурацию пишутся и прежнее поле wavelength_A (длина волны
        # основной компоненты), и новый раздел wavelength.components.
        components = spectrum_module.components_for_mode(
            str(p.get("spectrum_mode") or spectrum_module.MODE_SINGLE),
            float(p["wavelength"]),
            self._float_param(p.get("wavelength2"), spectrum_module.CU_KA2_A),
            self._float_param(p.get("spectrum_ratio"), spectrum_module.KA2_RATIO),
            str(p.get("spectrum_source") or spectrum_module.SOURCE_USER),
        )
        spectrum_module.apply_to_config(cfg, components)
        pre = cfg["preprocess"]
        pre["two_theta_min_deg"] = float(p["two_theta_min"])
        pre["two_theta_max_deg"] = float(p["two_theta_max"])
        pre.setdefault("background", {})["method"] = str(p["background_method"])
        peaks = pre.setdefault("peaks", {})
        if str(p["peak_threshold_mode"]) == "absolute":
            peaks["threshold_mode"] = "absolute"
            peaks["min_height"] = float(p["peak_threshold_value"])
        else:
            peaks["threshold_mode"] = "fraction"
            peaks["min_height_fraction"] = float(p["peak_threshold_value"])
        advanced = p.get("advanced") or {}
        if advanced:
            cfg = deep_merge(cfg, advanced)
        if p.get("database_path"):
            cfg.setdefault("analyze", {})["database"] = str(p["database_path"])
        return cfg

    # -- очередь ------------------------------------------------------------

    def _next_id(self) -> str:
        self._counter += 1
        return f"f{self._counter:04d}"

    def add_items(self, entries: list[dict], source_folder: str | None = None) -> list[dict]:
        """Добавляет файлы в очередь (каждый файл — отдельная строка).

        ``source_folder`` — папка с исходными файлами: если браузер не
        сообщает полный путь перетащенного файла, сервер ищет одноимённый
        файл в этой папке и использует настоящий путь (тогда идентификатор
        образца совпадает с идентификатором CLI для тех же данных).
        """
        added = []
        folder = str(source_folder or self.params.get("source_folder") or "").strip()
        with self._lock:
            for entry in entries or []:
                name = str(entry.get("name") or "файл").strip()
                path = entry.get("path")
                item = QueueItem(id=self._next_id(), name=name,
                                  source_path=str(path) if path else None)
                if item.usable is None and folder:
                    candidate = Path(folder) / Path(name).name
                    if candidate.is_file():
                        item.source_path = str(candidate)
                self._validate(item)
                self._items[item.id] = item
                self._order.append(item.id)
                added.append(item.as_dict())
        return added

    def _validate(self, item: QueueItem) -> None:
        """Проверяет файл и записывает в строку конкретную причину ошибки."""
        item.needs_upload = False
        suffix = Path(item.name).suffix.lower()
        if suffix not in SUPPORTED_SUFFIXES:
            item.status = STATUS_ERROR
            item.message = (
                f"неподдерживаемый формат «{suffix or 'без расширения'}»: "
                f"ожидаются {', '.join(SUPPORTED_SUFFIXES)}"
            )
            return
        source = item.usable
        if source is None:
            item.status = STATUS_ERROR
            item.message = ("файл недоступен серверу: путь не найден, "
                            "ожидается передача содержимого файла")
            item.needs_upload = True
            return
        try:
            size = source.stat().st_size
        except OSError as exc:
            item.status = STATUS_ERROR
            item.message = f"не удалось прочитать файл: {exc}"
            item.needs_upload = True
            return
        item.size = size
        item.fingerprint = file_fingerprint(source)
        if size == 0:
            item.status = STATUS_ERROR
            item.message = "файл пуст (0 байт)"
            return
        item.status = STATUS_READY
        item.message = "готов к обработке"

    def attach_upload(self, item_id: str, name: str, payload: bytes) -> dict:
        """Сохраняет загруженное содержимое файла в каталоге сессии."""
        with self._lock:
            item = self._items.get(item_id)
            if item is None:
                return {"ok": False, "error": f"элемент очереди {item_id} не найден"}
            safe = slugify(Path(name).stem) or "sample"
            suffix = Path(name).suffix.lower()
            target = self.inputs_dir / f"{item.id}_{safe}{suffix}"
            target.write_bytes(payload)
            item.stored_path = str(target)
            item.name = Path(name).name
            self._validate(item)
            return {"ok": True, "item": item.as_dict()}

    def remove_item(self, item_id: str) -> bool:
        with self._lock:
            if item_id not in self._items:
                return False
            self._items.pop(item_id, None)
            self._order = [i for i in self._order if i != item_id]
            return True

    def clear(self) -> None:
        with self._lock:
            self._items.clear()
            self._order.clear()

    def queue(self) -> list[QueueItem]:
        with self._lock:
            return [self._items[i] for i in self._order if i in self._items]

    def preview_sample_ids(self) -> dict[str, str]:
        """Идентификаторы образцов, какими они станут при обработке.

        Считаются по тому же правилу, что и при реальной обработке
        (:func:`xrdtoolkit.utils.make_sample_id` от общего корня очереди), —
        чтобы пользователь видел имя каталога результатов заранее.
        """
        items = self.queue()
        paths = [p for p in (i.usable for i in items) if p is not None]
        root = common_root(paths) if paths else self.inputs_dir
        used: set[str] = set()
        out: dict[str, str] = {}
        for item in items:
            source = item.usable
            if source is None:
                continue
            sample_id = make_sample_id(source, root)
            if sample_id in used:
                sample_id = f"{sample_id}-{item.id}"
            used.add(sample_id)
            out[item.id] = sample_id
        return out

    # -- обработка ----------------------------------------------------------

    def start(self, mode: str | None = None, phase_model: str | None = None) -> dict:
        """Запускает пакетную обработку очереди в фоне."""
        with self._lock:
            if self._running:
                return {"ok": False, "error": "обработка уже выполняется"}
            pending = [i for i in self.queue()
                       if i.status in (STATUS_READY, STATUS_FAILED, STATUS_ERROR)
                       and i.usable is not None]
            if not pending:
                return {"ok": False, "error": "в очереди нет пригодных файлов"}
            selected_mode = str(mode or self.params.get("mode") or MODE_IDENTIFY)
            if selected_mode not in MODE_LABELS:
                return {"ok": False, "error": f"неизвестный режим «{selected_mode}»"}
            model_path = phase_model if phase_model is not None else self.params.get("phase_model_path")
            if selected_mode == MODE_REFINE and not model_path:
                return {
                    "ok": False,
                    "error": ("для режима «Уточнить заданные фазы» нужен JSON с моделью фаз "
                              "(укажите файл в расширенных настройках)"),
                }
            self._running = True
            self._job_mode = selected_mode
            self._phase_model = model_path or None
            for item in pending:
                item.status = STATUS_QUEUED
                item.message = "ожидает обработки"
                item.stages = []
                item.results = {}
            snapshot = list(pending)
        self._executor.submit(self._run_batch, snapshot)
        return {"ok": True, "queued": len(snapshot), "mode": selected_mode}

    def _run_batch(self, items: list[QueueItem]) -> None:
        try:
            self._process_items(items, self._job_mode, self._phase_model)
        finally:
            with self._lock:
                self._running = False

    def process_next(self, mode: str | None = None,
                     phase_model: str | None = None,
                     item_id: str | None = None) -> dict:
        """Обрабатывает один файл очереди в вызывающем потоке.

        Нужен нативному окну: расчёты выполняются в главном потоке (шаг за
        шагом, между шагами окно перерисовывается), поэтому объекты Tk не
        собираются мусором в рабочем потоке — это приводит к аварийному
        завершению интерпретатора.

        ``item_id`` — конкретный файл очереди; если не задан, берётся первый
        пригодный.
        """
        with self._lock:
            if self._running:
                return {"ok": False, "error": "обработка уже выполняется"}
            pending = [i for i in self.queue()
                       if i.status in (STATUS_READY, STATUS_FAILED, STATUS_ERROR)
                       and i.usable is not None]
            if item_id is not None:
                pending = [i for i in pending if i.id == item_id]
            if not pending:
                return {"ok": False, "error": "в очереди нет пригодных файлов",
                        "finished": True}
            selected_mode = str(mode or self.params.get("mode") or MODE_IDENTIFY)
            if selected_mode not in MODE_LABELS:
                return {"ok": False, "error": f"неизвестный режим «{selected_mode}»"}
            model_path = phase_model if phase_model is not None else self.params.get("phase_model_path")
            if selected_mode == MODE_REFINE and not model_path:
                return {
                    "ok": False,
                    "error": ("для режима «Уточнить заданные фазы» нужен JSON с моделью фаз "
                              "(укажите файл в расширенных настройках)"),
                }
            self._running = True
            self._job_mode = selected_mode
            self._phase_model = model_path or None
            item = pending[0]
            item.status = STATUS_QUEUED
            item.message = "ожидает обработки"
            item.stages = []
            item.results = {}
        try:
            self._process_items([item], selected_mode, model_path)
        finally:
            with self._lock:
                self._running = False
        return {"ok": True, "item": item.id, "status": item.status,
                "message": item.message}

    def _process_items(self, items: list[QueueItem], mode: str,
                       phase_model: str | None) -> None:
        cfg = self.build_config()
        # единый корень для идентификаторов — как в CLI для всего пакета
        paths = [p for p in (i.usable for i in items) if p is not None]
        root = common_root(paths) if paths else self.inputs_dir
        for item in items:
            source = item.usable
            if source is None:
                with self._lock:
                    item.status = STATUS_FAILED
                    item.message = "файл недоступен: путь не найден"
                continue
            sample_id = make_sample_id(source, root)
            if any(other.id != item.id and other.sample_id == sample_id
                   for other in self.queue()):
                sample_id = f"{sample_id}-{item.id}"
            result_dir = self.results_dir / sample_id
            with self._lock:
                item.sample_id = sample_id
                item.result_dir = str(result_dir)
                item.status = STATUS_RUNNING
                item.message = "обработка…"
            try:
                results = self._process_item(item, source, sample_id, result_dir,
                                             cfg, mode, phase_model)
            except Exception as exc:  # ошибка одного файла не останавливает пакет
                with self._lock:
                    item.status = STATUS_FAILED
                    item.message = f"{type(exc).__name__}: {exc}"
                    item.stages.append({
                        "name": "Ошибка",
                        "status": "error",
                        "message": f"{type(exc).__name__}: {exc}",
                        "timestamp_utc": utc_now_iso(),
                    })
                    item.results = {"error": item.message,
                                    "traceback": traceback.format_exc(limit=3)}
            else:
                with self._lock:
                    item.status = STATUS_DONE
                    item.message = "готово"
                    item.results = results

    def _stage(self, item: QueueItem, name: str, status: str = "ok",
               message: str = "") -> None:
        with self._lock:
            item.stages.append({
                "name": name,
                "status": status,
                "message": message,
                "timestamp_utc": utc_now_iso(),
            })

    def _process_item(self, item: QueueItem, source: Path, sample_id: str,
                      result_dir: Path, cfg: dict, mode: str,
                      phase_model: str | None) -> dict:
        """Выполняет конвейер выбранного режима для одного образца."""
        # каталог образца очищается: результаты текущего режима не должны
        # смешиваться с файлами предыдущего запуска
        if result_dir.exists():
            shutil.rmtree(result_dir, ignore_errors=True)
        result_dir.mkdir(parents=True, exist_ok=True)
        pre_dir = result_dir / "pre"
        ident_dir = result_dir / "ident"
        ref_dir = result_dir / "ref"
        an_dir = result_dir / "an"

        # --- 1. подготовка профиля -----------------------------------------
        self._stage(item, "Подготовка профиля", "running")
        pre = run_preprocess(source, pre_dir, cfg, plot=True)
        self._stage(item, "Подготовка профиля", "ok",
                    f"пиков: {pre['n_peaks']}, фон: {pre['background_method']}")

        results: dict[str, Any] = {
            "sample_id": sample_id,
            "mode": mode,
            "mode_label": MODE_LABELS.get(mode, mode),
            "preprocess": pre,
            "directories": {
                "sample": str(result_dir),
                "pre": str(pre_dir),
                "ident": str(ident_dir),
                "ref": str(ref_dir),
                "an": str(an_dir),
            },
        }

        if mode == MODE_PEAKS:
            self._stage(item, "Итог", "ok", "режим «Найти пики»: профиль и пики готовы")
            results["peaks"] = self._read_peaks(pre_dir)
            return results

        # --- 2. поиск фаз по базе эталонов ---------------------------------
        self._stage(item, "Поиск фаз по базе", "running")
        ident = run_analyze(
            pre_dir, ident_dir, cfg,
            database=Path(cfg.get("analyze", {}).get("database", self.database)),
            identify_only=True, plot=True, sample_id=sample_id,
        )
        self._stage(item, "Поиск фаз по базе", "ok",
                    f"найдено фаз: {ident['n_phases']}")
        results["identify"] = ident
        results["phases"] = ident.get("phases", [])

        if mode == MODE_IDENTIFY:
            # кандидаты этого образца уходят в уточнение этого же образца
            candidates = ident_dir / "candidates.json"
            model_source = candidates
            if not candidates.exists():
                self._stage(item, "Уточнение модели", "skipped",
                            "кандидаты не сохранены — уточнение невозможно")
                return results
        else:
            model_source = Path(phase_model) if phase_model else None
            if model_source is None or not model_source.exists():
                raise FileNotFoundError(
                    f"файл модели фаз не найден: {model_source} — "
                    "укажите корректный путь в расширенных настройках"
                )

        # --- 3. уточнение ---------------------------------------------------
        self._stage(item, "Уточнение модели", "running")
        refine = run_refine(pre_dir, ref_dir, cfg, phases_path=model_source,
                            plot=True, kind="profile")
        self._stage(item, "Уточнение модели", "ok",
                    f"{refine['method']}, итераций: {refine['n_iterations']}, "
                    f"Rwp={refine['r_factors']['Rwp']:.4f}")
        results["refinement"] = refine

        # --- 4. итоговый анализ --------------------------------------------
        self._stage(item, "Итоговый анализ", "running")
        analysis = run_analyze(
            pre_dir, an_dir, cfg,
            database=Path(cfg.get("analyze", {}).get("database", self.database)),
            refinement=ref_dir / "refinement.json",
            identify_only=False, plot=True, sample_id=sample_id,
        )
        self._stage(item, "Итоговый анализ", "ok",
                    f"фаз: {analysis['n_phases']}")
        results["analysis"] = analysis
        results["phases"] = analysis.get("phases", [])
        return results

    # -- фазы образца: модель, добавление и пересчёт ----------------------

    #: Файл модели фаз образца (рядом с результатом).
    ACTIVE_PHASES_FILE = "phases_active.json"
    #: Файл решения по кандидатам (оценка по пробной подгонке).
    RANKED_CANDIDATES_FILE = "candidates_ranked.json"

    def _sample_dirs(self, item: QueueItem) -> dict[str, Path]:
        root = Path(item.result_dir or "")
        return {
            "sample": root,
            "pre": root / "pre",
            "ident": root / "ident",
            "ref": root / "ref",
            "an": root / "an",
        }

    def reference_phase_models(self) -> dict[str, dict]:
        """Модели фаз из базы эталонов: phase_id → модель для уточнения."""
        from ..database import load_reference_db, phase_to_model
        from ..pipeline import default_cell_refine

        path = Path(self.params.get("database_path") or self.database)
        if not path.exists():
            return {}
        models: dict[str, dict] = {}
        for phase in load_reference_db(path):
            model = phase_to_model(phase)
            model["cell_refine"] = default_cell_refine(phase)
            model["rir"] = phase.rir
            models[phase.phase_id] = model
        return models

    def active_phase_model(self, item_id: str) -> list[dict]:
        """Текущая модель фаз образца.

        По умолчанию — фазы, принятые поиском по базе; после добавления
        фаз пользователем — модель из файла phases_active.json.
        """
        with self._lock:
            item = self._items.get(item_id)
            result_dir = Path(item.result_dir) if (item and item.result_dir) else None
        if result_dir is None:
            return []
        path = result_dir / self.ACTIVE_PHASES_FILE
        if path.exists():
            try:
                payload = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                payload = {}
            phases = payload.get("phases") or []
            if phases:
                return [dict(phase) for phase in phases]
        candidates = result_dir / "ident" / "candidates.json"
        if candidates.exists():
            try:
                payload = json.loads(candidates.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                return []
            return [dict(phase) for phase in (payload.get("candidates") or [])]
        return []

    def candidate_phase_models(self, item_id: str) -> list[dict]:
        """Модели кандидатов образца (для оценки по пробной подгонке)."""
        with self._lock:
            item = self._items.get(item_id)
            result_dir = Path(item.result_dir) if (item and item.result_dir) else None
        if result_dir is None:
            return []
        available = self.reference_phase_models()
        models: list[dict] = []
        seen: set[str] = set()
        for name in ("an/candidates.json", "ident/candidates.json"):
            path = result_dir / name
            if not path.exists():
                continue
            try:
                payload = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            for entry in list(payload.get("candidates") or []) + list(
                    payload.get("alternatives") or []):
                phase_id = str(entry.get("phase_id") or "")
                if not phase_id or phase_id in seen:
                    continue
                model = available.get(phase_id)
                if model is None:
                    model = {key: value for key, value in entry.items()
                             if key in ("phase_id", "name", "crystal_system", "cell",
                                        "hkl", "reference_intensities", "centering",
                                        "extinction", "source", "cell_refine")}
                if not model.get("hkl"):
                    continue
                models.append(dict(model))
                seen.add(phase_id)
        return models

    def _ranking_profile(self, item_id: str) -> tuple[list[float], list[float]]:
        """Профиль образца, на котором выполняется пробная подгонка.

        Берётся тот же сигнал, что и при уточнении (с вычтенным фоном,
        со сглаживанием или без — по refine.input).
        """
        from ..utils import read_csv_rows

        with self._lock:
            item = self._items.get(item_id)
            result_dir = Path(item.result_dir) if (item and item.result_dir) else None
        if result_dir is None:
            return [], []
        path = result_dir / "pre" / "profile.csv"
        if not path.exists():
            return [], []
        input_kind = str((self.params.get("advanced", {}) or {})
                         .get("refine", {}).get("input", "smoothed")).lower()
        column = "intensity_detection" if input_kind == "smoothed" else "intensity_corrected"
        x: list[float] = []
        y: list[float] = []
        for row in read_csv_rows(path):
            try:
                x.append(float(row.get("two_theta_deg")))
                value = row.get(column)
                if value in (None, ""):
                    value = row.get("intensity_corrected")
                y.append(float(value))
            except (TypeError, ValueError):
                continue
        return x, y

    def rank_sample_candidates(
        self,
        item_id: str,
        phase_ids: Sequence[str] | None = None,
    ) -> dict:
        """Оценка кандидатов по пробной подгонке (контракт §6)."""
        from .. import ranking

        with self._lock:
            item = self._items.get(item_id)
            result_dir = Path(item.result_dir) if (item and item.result_dir) else None
        if result_dir is None or not result_dir.exists():
            return {"ok": False, "error": "результаты образца не найдены"}
        x, y = self._ranking_profile(item_id)
        if not x:
            return {"ok": False, "error": "профиль образца не найден (pre/profile.csv)"}
        active = self.active_phase_model(item_id)
        candidates = []
        for model in self.candidate_phase_models(item_id):
            if phase_ids is not None and model.get("phase_id") not in set(phase_ids):
                continue
            candidates.append(model)
        if not candidates:
            return {"ok": False, "error": "нет кандидатов для оценки"}
        limited = False
        if phase_ids is None and len(candidates) > MAX_RANKED_CANDIDATES:
            # полная оценка всех кандидатов долгая: ограничиваем число
            candidates = candidates[:MAX_RANKED_CANDIDATES]
            limited = True
        cfg = self.build_config()
        components = spectrum_module.components_from_config(cfg)
        work = result_dir / "rank"
        try:
            report = ranking.rank_candidates(
                x, y, active, candidates, cfg,
                spectrum_module.to_json(components),
                work_dir=work,
            )
        except Exception as error:  # pragma: no cover - защита интерфейса
            return {"ok": False, "error": f"оценка не выполнена: {error}"}
        payload = {
            "schema": "xrdtoolkit/2",
            "kind": "candidates",
            "created_utc": utc_now_iso(),
            "engine": report["engine"],
            "engine_note": report["engine_note"],
            "limited": limited,
            "candidates": [item.as_dict() for item in report["candidates"]],
        }
        try:
            (result_dir / self.RANKED_CANDIDATES_FILE).write_text(
                json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
        except OSError:  # pragma: no cover - каталог недоступен
            pass
        return {"ok": True, **payload}

    def refit_with_phases(self, item_id: str, phase_ids: Sequence[str]) -> dict:
        """Добавляет фазы в модель образца и заново выполняет уточнение.

        Модель фаз сохраняется рядом с результатом (phases_active.json),
        затем уточнение и итоговый анализ выполняются заново — с новым
        набором фаз в области интегрирования.
        """
        with self._lock:
            item = self._items.get(item_id)
            if item is None:
                return {"ok": False, "error": f"элемент очереди {item_id} не найден"}
            result_dir = Path(item.result_dir) if item.result_dir else None
            sample_id = item.sample_id
        if result_dir is None or not result_dir.exists():
            return {"ok": False,
                    "error": "каталог результатов образца не найден — сначала обработайте файл"}
        dirs = self._sample_dirs(item)
        if not (dirs["pre"] / "profile.csv").exists():
            return {"ok": False, "error": "профиль образца не найден (pre/profile.csv)"}

        active = self.active_phase_model(item_id)
        known = {str(phase.get("phase_id")) for phase in active}
        available = self.reference_phase_models()
        added: list[str] = []
        for phase_id in phase_ids or []:
            phase_id = str(phase_id)
            if phase_id in known:
                continue
            model = available.get(phase_id)
            if model is None:
                return {"ok": False,
                        "error": f"фаза {phase_id} не найдена в базе эталонов"}
            active.append(dict(model))
            known.add(phase_id)
            added.append(phase_id)
        if not added:
            return {"ok": False,
                    "error": "указанные фазы уже входят в активный набор образца"}

        model_path = result_dir / self.ACTIVE_PHASES_FILE
        payload = {
            "schema": "xrdtoolkit/2",
            "kind": "phase_model",
            "sample_id": sample_id or result_dir.name,
            "created_utc": utc_now_iso(),
            "updated_utc": utc_now_iso(),
            "phases": active,
        }
        try:
            model_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2),
                                  encoding="utf-8")
        except OSError as error:
            return {"ok": False, "error": f"не удалось сохранить модель фаз: {error}"}

        cfg = self.build_config()
        cfg.setdefault("analyze", {})["candidates"] = sorted(known)
        database = Path(cfg.get("analyze", {}).get("database", self.database))
        try:
            refine = run_refine(dirs["pre"], dirs["ref"], cfg, phases_path=model_path,
                                plot=True, kind="profile")
            analysis = run_analyze(
                dirs["pre"], dirs["an"], cfg, database=database,
                refinement=dirs["ref"] / "refinement.json", identify_only=False,
                plot=True, sample_id=sample_id, pinned_phases=sorted(known),
            )
        except Exception as error:
            return {"ok": False, "error": f"уточнение не выполнено: {error}"}
        with self._lock:
            item.results = {
                **(item.results or {}),
                "refinement": refine,
                "analysis": analysis,
                "phases": analysis.get("phases", []),
                "active_phases": [str(phase.get("phase_id")) for phase in active],
            }
        return {
            "ok": True,
            "added": added,
            "active": sorted(known),
            "rwp": refine.get("r_factors", {}).get("Rwp"),
            "n_phases": analysis.get("n_phases"),
        }

    def _read_peaks(self, pre_dir: Path) -> list[dict]:
        from ..utils import read_csv_rows

        path = pre_dir / "peaks.csv"
        if not path.exists():
            return []
        return read_csv_rows(path)

    # -- состояние для интерфейса ------------------------------------------

    def state(self) -> dict:
        with self._lock:
            items = [i.as_dict() for i in self.queue()]
            done = sum(1 for i in items if i["status"] == STATUS_DONE)
            failed = sum(1 for i in items if i["status"] == STATUS_FAILED)
            ready = sum(1 for i in items if i["status"] in (STATUS_READY, STATUS_QUEUED))
            running = sum(1 for i in items if i["status"] == STATUS_RUNNING)
            return {
                "items": items,
                "total": len(items),
                "done": done,
                "failed": failed,
                "ready": ready,
                "running": running,
                "busy": self._running,
                "progress_text": f"Готово {done} из {len(items)}",
                "params": self.params,
                "effective": self.build_config(),
                "base_config": str(package_config() or ""),
                "mode_labels": MODE_LABELS,
                "supported_suffixes": SUPPORTED_SUFFIXES,
                "work_dir": str(self.work_dir),
                "database": str(self.database),
                "database_exists": self.database.exists(),
                "configs": self.list_configs(),
            }

    def sample_detail(self, item_id: str) -> dict | None:
        with self._lock:
            item = self._items.get(item_id)
            if item is None:
                return None
            detail = item.as_dict()
        detail["report"] = self._collect_report(item)
        return detail

    def _collect_report(self, item: QueueItem) -> dict:
        """Собирает сводку результата: R-факторы, χ², фазы, графики, сходимость."""
        report: dict[str, Any] = {
            "metrics": [],
            "phases": [],
            "plots": [],
            "files": [],
            "notes": [],
            "difference_curve": None,
        }
        result_dir = Path(item.result_dir) if item.result_dir else None
        if result_dir is None or not result_dir.exists():
            report["notes"].append("Результаты ещё не получены.")
            return report

        refinement_json = result_dir / "ref" / "refinement.json"
        if refinement_json.exists():
            data = json.loads(refinement_json.read_text(encoding="utf-8"))
            rf = data.get("r_factors", {}) or {}
            report["metrics"] = self._metric_rows(rf)
            report["convergence"] = {
                "converged": data.get("converged"),
                "status": data.get("refinement_status"),
                "n_iterations": data.get("n_iterations"),
                "stop_reason": data.get("stop_reason"),
                "message": data.get("message"),
                "objective_chi2": data.get("objective_chi2"),
                "iterations_recorded": data.get("iterations_recorded"),
                "method": data.get("method"),
                "weights_scheme": data.get("weights_scheme"),
                "n_observations": data.get("n_observations"),
                "n_independent_parameters": data.get("n_independent_parameters"),
                "input": data.get("input"),
            }
            jana = result_dir / "ref" / "refinement_jana.png"
            if jana.exists():
                report["difference_curve"] = {
                    "path": str(jana),
                    "title": "Эксперимент + расчёт и разностная кривая ΔI = Iнабл − Iрасч",
                }
            report["plots"].append({"kind": "jana", "path": str(jana),
                                    "title": "Разностная кривая (стиль Jana2006)"})
            plain = result_dir / "ref" / "refinement.png"
            report["plots"].append({"kind": "refinement", "path": str(plain),
                                    "title": "Профиль, расчёт и остаток"})
            for name, title in (("refinement.json", "Отчёт уточнения"),
                                ("fit.csv", "Наблюдаемый, расчётный сигнал и остаток"),
                                ("reflections.csv", "Отражения по фазам"),
                                ("iterations.csv", "Журнал итераций уточнения")):
                path = result_dir / "ref" / name
                if path.exists():
                    report["files"].append({"name": name, "path": str(path),
                                            "title": title})
        else:
            report["notes"].append(
                "Уточнение не выполнялось (или результат уточнения недоступен): "
                "R-факторы, χ² и разностная кривая не могут быть показаны."
            )

        phases_csv = result_dir / "an" / "phases.csv"
        if not phases_csv.exists():
            phases_csv = result_dir / "ident" / "phases.csv"
        if phases_csv.exists():
            from ..utils import read_csv_rows

            report["phases"] = read_csv_rows(phases_csv)
            report["phases_csv"] = str(phases_csv)
        else:
            report["notes"].append("Файл phases.csv не найден: состав фаз неизвестен.")

        for name, title in (("profile_background.png", "Профиль и фон"),
                            ("peaks.png", "Найденные пики")):
            path = result_dir / "pre" / name
            if path.exists():
                report["plots"].append({"kind": "pre", "path": str(path), "title": title})
        return report

    def _metric_rows(self, rf: dict) -> list[dict]:
        """Строки метрик с пояснением и конкретной причиной недоступности."""
        unavailable = rf.get("unavailable_reason")
        chi2_reason = rf.get("chi2_reason")
        n = rf.get("n_observations")
        p = rf.get("n_independent_parameters")
        rows = [
            {
                "key": "Rp",
                "title": "Rp — профильный R-фактор",
                "value": rf.get("Rp"),
                "percent": True,
                "unit": "%",
                "hint": ("Rp = Σ|yнабл − yрасч| / Σ|yнабл| — средневзвешенная по модулю "
                         "невязка; чувствителен к интенсивным, но не к слабым отклонениям."),
                "reason": unavailable if rf.get("Rp") is None else None,
            },
            {
                "key": "Rwp",
                "title": "Rwp — взвешенный профильный R-фактор",
                "value": rf.get("Rwp"),
                "percent": True,
                "unit": "%",
                "hint": ("Rwp = √(Σw(yнабл − yрасч)² / Σw·yнабл²) — основной критерий "
                         "качества полнопрофильного уточнения; вычисляется в шкале "
                         "исходного сигнала (фон возвращён)."),
                "reason": unavailable if rf.get("Rwp") is None else None,
            },
            {
                "key": "Rexp",
                "title": "Rexp — ожидаемый R-фактор",
                "value": rf.get("Rexp"),
                "percent": True,
                "unit": "%",
                "hint": ("Rexp² = ((N−P)/N)·Σ(wσ²)/Σ(w·yнабл²) — ожидаемое расхождение "
                         "по чисто статистическим причинам; требует неопределённостей "
                         "интенсивностей."),
                "reason": unavailable if rf.get("Rexp") is None else None,
            },
            {
                "key": "GOF",
                "title": "GOF = Rwp / Rexp",
                "value": rf.get("GOF"),
                "percent": False,
                "unit": "",
                "hint": ("GOF ≈ 1 — согласие модели и данных в пределах статистики "
                         "счёта; заметно больше 1 — модель систематически хуже данных."),
                "reason": unavailable if rf.get("GOF") is None else None,
            },
            {
                "key": "chi2",
                "title": "χ² — взвешенная сумма квадратов невязок",
                "value": rf.get("chi2"),
                "percent": False,
                "unit": "",
                "hint": ("χ² = Σw(yнабл − yрасч)² в шкале исходного сигнала. "
                         "Статистически интерпретируется только при наличии "
                         "неопределённостей интенсивностей."),
                "reason": chi2_reason,
            },
            {
                "key": "chi2_red",
                "title": "χ²red = χ² / (N − P)",
                "value": rf.get("chi2_red"),
                "percent": False,
                "unit": "",
                "hint": ("Приведённое χ² — среднее нормированное квадратичное "
                         "отклонение на одну степень свободы; ≈ 1 означает согласие "
                         "в пределах статистики."),
                "reason": chi2_reason,
            },
        ]
        for row in rows:
            row["n_observations"] = n
            row["n_independent_parameters"] = p
        return rows

    # -- конфигурации пакета -------------------------------------------------

    def list_configs(self) -> list[dict]:
        out = []
        if not self.configs_dir.exists():
            return out
        for path in sorted(self.configs_dir.glob("*.json")):
            out.append({"name": path.stem, "path": str(path),
                        "modified": path.stat().st_mtime})
        return out

    def save_config(self, name: str) -> dict:
        safe = slugify(name) or "config"
        path = self.configs_dir / f"{safe}.json"
        payload = {
            "name": name,
            "saved_utc": utc_now_iso(),
            "params": self.params,
            "effective_config": self.build_config(),
        }
        path.write_text(json.dumps(payload, ensure_ascii=False, indent=2),
                        encoding="utf-8")
        return {"ok": True, "path": str(path), "name": safe}

    def load_config(self, name: str) -> dict:
        safe = slugify(name) or "config"
        path = self.configs_dir / f"{safe}.json"
        if not path.exists():
            return {"ok": False, "error": f"файл конфигурации не найден: {path}"}
        data = json.loads(path.read_text(encoding="utf-8"))
        params = data.get("params") or {}
        self.set_params(params)
        return {"ok": True, "params": self.params}

    # -- вспомогательное ----------------------------------------------------

    def open_result_folder(self, item_id: str) -> dict:
        with self._lock:
            item = self._items.get(item_id)
            path = Path(item.result_dir) if item and item.result_dir else None
        if path is None or not path.exists():
            return {"ok": False, "error": "каталог результатов ещё не создан"}
        try:
            if sys.platform.startswith("win"):
                os.startfile(str(path))  # noqa: S606
            elif sys.platform == "darwin":
                subprocess.Popen(["open", str(path)])  # noqa: S607
            else:
                subprocess.Popen(["xdg-open", str(path)])  # noqa: S607
        except Exception as exc:
            return {"ok": False, "error": f"не удалось открыть папку ({exc})",
                    "path": str(path)}
        return {"ok": True, "path": str(path)}

    def add_demo_files(self) -> list[dict]:
        """Добавляет демонстрационные данные (только по явной команде пользователя)."""
        files = demo_files()
        if not files:
            return []
        entries = [{"name": p.name, "path": str(p)} for p in files]
        return self.add_items(entries)

    def shutdown(self) -> None:
        self._executor.shutdown(wait=False)
