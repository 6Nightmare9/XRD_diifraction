"""Вкладка «Расчёт по составу» нативного окна.

Пользователь задаёт химическую формулу, номер пространственной группы и
параметры ячейки (либо ``Z`` и плотность) — программа считает теоретический
порошковый паттерн: межплоскостные расстояния, положения 2θ, кратности
отражений и оценку интенсивностей.

Расчёт выполняется в главном потоке (для обычной ячейки это десятки
миллисекунд), результат показывается таблицей, графиком и пояснениями;
при необходимости модель фазы сохраняется в JSON для ``xrd-refine``.
"""

from __future__ import annotations

import csv
import json
import tempfile
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

from ..cif import read_cif, structure_from_cif
from ..theory import (cell_from_volume, theoretical_pattern,
                      theoretical_pattern_from_cif, volume_from_density)
from ..symmetry import crystal_system_of, settings_for

#: Поля ячейки для каждой кристаллической системы.
CELL_FIELDS = {
    "triclinic": ("a", "b", "c", "alpha", "beta", "gamma"),
    "monoclinic": ("a", "b", "c", "beta"),
    "orthorhombic": ("a", "b", "c"),
    "tetragonal": ("a", "c"),
    "hexagonal": ("a", "c"),
    "rhombohedral": ("a", "alpha"),
    "cubic": ("a",),
}

SYSTEM_LABELS = {
    "triclinic": "триклинальная",
    "monoclinic": "моноклинная",
    "orthorhombic": "ортогональная",
    "tetragonal": "тетрагональная",
    "hexagonal": "гексагональная",
    "rhombohedral": "ромбоэдрическая",
    "cubic": "кубическая",
}

FIELD_LABELS = {
    "a": "a, Å", "b": "b, Å", "c": "c, Å",
    "alpha": "α, °", "beta": "β, °", "gamma": "γ, °",
}


def _format_hkl(hkl) -> str:
    """Запись индексов: «1 0 2» или «(1 0 −2)»."""
    parts = [str(int(v)) for v in hkl]
    if all(int(v) >= 0 for v in hkl):
        return " ".join(parts)
    return "(" + " ".join(parts) + ")"


class TheoryTab(ttk.Frame):
    """Расчёт теоретического паттерна по химическому составу."""

    def __init__(self, master, on_model_saved=None) -> None:
        super().__init__(master, padding=10)
        self.on_model_saved = on_model_saved
        self.result = None
        self._photo: tk.PhotoImage | None = None
        self._plot_dir = Path(tempfile.mkdtemp(prefix="xrdtoolkit-theory-"))

        self.formula_var = tk.StringVar(value="SiO2")
        self.group_var = tk.StringVar(value="152")
        self.setting_var = tk.StringVar(value="")
        self.cif_var = tk.StringVar(value="")
        self.cell_vars = {key: tk.StringVar(value="") for key in CELL_FIELDS["triclinic"]}
        self.cell_vars["a"].set("4.913")
        self.cell_vars["c"].set("5.405")
        self.z_var = tk.StringVar(value="3")
        self.density_var = tk.StringVar(value="2.65")
        self.use_density_var = tk.BooleanVar(value=False)
        self.wavelength_var = tk.StringVar(value="1.5406")
        self.two_min_var = tk.StringVar(value="5")
        self.two_max_var = tk.StringVar(value="80")
        self.d_min_var = tk.StringVar(value="0.8")
        self.summary_var = tk.StringVar(value="Введите состав и нажмите «Рассчитать».")
        self.hint_var = tk.StringVar(value="")

        self._build()
        self._on_group_change()

    # -- построение ---------------------------------------------------------

    def _build(self) -> None:
        top = ttk.Frame(self)
        top.pack(fill="x")

        form = ttk.LabelFrame(top, text="Исходные данные", padding=8)
        form.pack(fill="x")

        ttk.Label(form, text="Формула").grid(row=0, column=0, sticky="w")
        ttk.Entry(form, textvariable=self.formula_var, width=18).grid(
            row=0, column=1, sticky="w", padx=(6, 14))
        ttk.Label(form, text="Пространственная группа").grid(row=0, column=2, sticky="w")
        self.group_box = ttk.Combobox(form, textvariable=self.group_var, width=8,
                                      values=[str(i) for i in range(1, 231)])
        self.group_box.grid(row=0, column=3, sticky="w", padx=(6, 14))
        self.group_box.bind("<<ComboboxSelected>>", lambda _e: self._on_group_change())
        self.group_box.bind("<KeyRelease>", lambda _e: self._on_group_change())
        ttk.Label(form, text="Установка").grid(row=0, column=4, sticky="w")
        self.setting_box = ttk.Combobox(form, textvariable=self.setting_var, width=34,
                                        state="readonly")
        self.setting_box.grid(row=0, column=5, sticky="w", padx=(6, 0))
        self.setting_box.bind("<<ComboboxSelected>>", lambda _e: self._on_setting_change())

        ttk.Label(form, text="Структура (CIF)").grid(row=1, column=0, sticky="w", pady=(10, 0))
        ttk.Entry(form, textvariable=self.cif_var, width=46).grid(
            row=1, column=1, columnspan=4, sticky="w", padx=(6, 8), pady=(10, 0))
        ttk.Button(form, text="Загрузить…", command=self._load_cif).grid(
            row=1, column=5, sticky="w", pady=(10, 0))
        ttk.Button(form, text="Очистить", command=self._clear_cif).grid(
            row=1, column=6, sticky="w", padx=(6, 0), pady=(10, 0))

        ttk.Label(form, text="Параметры ячейки").grid(row=2, column=0, sticky="w", pady=(10, 0))
        self.cell_entries: dict[str, ttk.Entry] = {}
        for index, key in enumerate(("a", "b", "c", "alpha", "beta", "gamma")):
            ttk.Label(form, text=FIELD_LABELS[key]).grid(row=2, column=index * 2 + 1,
                                                         sticky="w", pady=(10, 0),
                                                         padx=(6 if index else 0, 0))
            entry = ttk.Entry(form, textvariable=self.cell_vars[key], width=9)
            entry.grid(row=2, column=index * 2 + 2, sticky="w", pady=(10, 0), padx=(2, 10))
            self.cell_entries[key] = entry

        ttk.Label(form, text="Z").grid(row=3, column=0, sticky="w", pady=(10, 0))
        ttk.Entry(form, textvariable=self.z_var, width=9).grid(
            row=3, column=1, sticky="w", padx=(6, 14), pady=(10, 0))
        ttk.Label(form, text="Плотность, г/см³").grid(row=3, column=2, sticky="w")
        ttk.Entry(form, textvariable=self.density_var, width=9).grid(
            row=3, column=3, sticky="w", padx=(6, 14), pady=(10, 0))
        ttk.Checkbutton(form, text="ячейку из Z и плотности", variable=self.use_density_var,
                        command=self._on_density_toggle).grid(row=3, column=4, columnspan=2,
                                                             sticky="w", pady=(10, 0))

        ttk.Label(form, text="λ, Å").grid(row=4, column=0, sticky="w", pady=(10, 0))
        ttk.Entry(form, textvariable=self.wavelength_var, width=9).grid(
            row=4, column=1, sticky="w", padx=(6, 14), pady=(10, 0))
        ttk.Label(form, text="2θ от, °").grid(row=4, column=2, sticky="w")
        ttk.Entry(form, textvariable=self.two_min_var, width=9).grid(
            row=4, column=3, sticky="w", padx=(6, 14), pady=(10, 0))
        ttk.Label(form, text="2θ до, °").grid(row=4, column=4, sticky="w")
        ttk.Entry(form, textvariable=self.two_max_var, width=9).grid(
            row=4, column=5, sticky="w", padx=(6, 14), pady=(10, 0))
        ttk.Label(form, text="d min, Å").grid(row=4, column=6, sticky="w")
        ttk.Entry(form, textvariable=self.d_min_var, width=9).grid(
            row=4, column=7, sticky="w", padx=(6, 0), pady=(10, 0))

        buttons = ttk.Frame(top)
        buttons.pack(fill="x", pady=(8, 0))
        ttk.Button(buttons, text="Рассчитать", command=self.calculate).pack(side="left")
        ttk.Button(buttons, text="Сохранить модель фазы…",
                   command=self.save_phase_model).pack(side="left", padx=(8, 0))
        ttk.Button(buttons, text="Экспорт в CSV…", command=self.export_csv).pack(
            side="left", padx=(8, 0))
        ttk.Label(buttons, textvariable=self.summary_var, style="Status.TLabel").pack(
            side="left", padx=(16, 0))

        ttk.Label(self, textvariable=self.hint_var, style="Hint.TLabel").pack(
            anchor="w", pady=(6, 0))

        table_frame = ttk.LabelFrame(self, text="Линии теоретического паттерна", padding=6)
        table_frame.pack(fill="both", expand=True, pady=(8, 0))
        self.tree = ttk.Treeview(table_frame, columns=("hkl", "d", "two_theta", "mult", "intensity"),
                                 show="headings", height=6)
        self.tree.heading("hkl", text="hkl")
        self.tree.heading("d", text="d, Å")
        self.tree.heading("two_theta", text="2θ, °")
        self.tree.heading("mult", text="Кратность")
        self.tree.heading("intensity", text="I, %")
        self.tree.column("hkl", width=130, stretch=False, anchor="center")
        self.tree.column("d", width=110, stretch=False, anchor="e")
        self.tree.column("two_theta", width=100, stretch=False, anchor="e")
        self.tree.column("mult", width=90, stretch=False, anchor="e")
        self.tree.column("intensity", width=90, stretch=False, anchor="e")
        scroll = ttk.Scrollbar(table_frame, orient="vertical", command=self.tree.yview)
        self.tree.configure(yscrollcommand=scroll.set)
        self.tree.pack(side="left", fill="both", expand=True)
        scroll.pack(side="left", fill="y")

        notes_frame = ttk.LabelFrame(self, text="Условия и ограничения расчёта", padding=6)
        notes_frame.pack(fill="both", expand=True, pady=(8, 0))
        self.notes_text = tk.Text(notes_frame, height=5, wrap="word")
        self.notes_text.pack(fill="both", expand=True)
        self.notes_text.configure(state="disabled")

        plot_frame = ttk.LabelFrame(self, text="Модельный график", padding=6)
        plot_frame.pack(fill="both", expand=True, pady=(8, 0))
        self.canvas = tk.Canvas(plot_frame, height=170, background="white")
        self.canvas.pack(fill="both", expand=True)

    # -- реакция на поля -----------------------------------------------------

    def _on_group_change(self) -> None:
        try:
            number = int(self.group_var.get().strip())
        except ValueError:
            self.setting_box["values"] = ()
            self.setting_var.set("")
            return
        try:
            items = settings_for(number)
        except ValueError:
            return
        self.setting_box["values"] = tuple(item.label for item in items)
        if not self.setting_var.get() or self.setting_var.get() not in self.setting_box["values"]:
            self.setting_var.set(items[0].label)
        self._on_setting_change()

    def _on_setting_change(self) -> None:
        try:
            number = int(self.group_var.get().strip())
            items = settings_for(number)
        except ValueError:
            return
        label = self.setting_var.get()
        setting = 0
        for index, item in enumerate(items):
            if item.label == label:
                setting = index
                break
        system = crystal_system_of(number)
        if 143 <= number <= 167 and not items[setting].is_rhombohedral_axes:
            system = "hexagonal"
        elif 143 <= number <= 167:
            system = "rhombohedral"
        needed = CELL_FIELDS.get(system, CELL_FIELDS["triclinic"])
        for key, entry in self.cell_entries.items():
            entry.configure(state="normal" if key in needed else "disabled")
        self._system = system
        self.hint_var.set(
            f"Группа {number} ({items[setting].label}): "
            f"{SYSTEM_LABELS.get(system, system)} система, "
            f"нужны параметры: {', '.join(FIELD_LABELS[key] for key in needed)}")

    def _on_density_toggle(self) -> None:
        """При включении «ячейку из Z и плотности» лишние поля выключаются.

        Для кубической системы ячейка определяется объёмом целиком; для
        тетрагональной, гексагональной и ромбоэдрической нужен ещё параметр
        ``a`` (для ромбоэдрической — и угол ``α``), поэтому эти поля
        остаются доступными.
        """
        system = getattr(self, "_system", "cubic")
        needed = ("a",) if system in ("tetragonal", "hexagonal") else ()
        if system == "rhombohedral":
            needed = ("a", "alpha")
        for key, entry in self.cell_entries.items():
            if entry.cget("state") != "normal":
                continue
            if self.use_density_var.get() and key not in needed:
                entry.configure(state="disabled")
            else:
                entry.configure(state="normal")

    # -- расчёт --------------------------------------------------------------

    def _number(self, var, default=None):
        text = str(var.get() or "").strip().replace(",", ".")
        if not text:
            return default
        try:
            return float(text)
        except ValueError:
            raise ValueError(f"не удалось разобрать число «{text}»") from None

    def _load_cif(self) -> None:
        """Выбирает файл CIF и подставляет его состав, группу и ячейку."""
        path = filedialog.askopenfilename(
            title="Выберите файл CIF",
            filetypes=[("Файлы CIF", "*.cif"), ("Все файлы", "*.*")])
        if not path:
            return
        try:
            structure = structure_from_cif(read_cif(Path(path)), source=str(path))
        except Exception as error:  # noqa: BLE001 — файл может быть любым
            messagebox.showerror("CIF не прочитан", str(error))
            return
        if not structure.atoms:
            messagebox.showerror("CIF не прочитан", "в файле нет атомных позиций")
            return
        self.cif_var.set(str(path))
        if structure.formula:
            self.formula_var.set(structure.formula)
        if structure.space_group_number:
            self.group_var.set(str(structure.space_group_number))
            self._on_group_change()
        for key, value in structure.cell.items():
            if value is not None and key in self.cell_vars:
                self.cell_vars[key].set(f"{value:g}")
        self.hint_var.set(
            "Загружена структура: интенсивности будут рассчитаны по координатам "
            "атомов, а не оценены по модели «средней структуры».")

    def _clear_cif(self) -> None:
        self.cif_var.set("")
        self.hint_var.set("")

    def _collect(self) -> dict:
        wavelength = self._number(self.wavelength_var, 1.5406) or 1.5406
        two_min = self._number(self.two_min_var, 5.0) or 5.0
        two_max = self._number(self.two_max_var, 80.0) or 80.0
        d_min = self._number(self.d_min_var, 0.8) or 0.8
        cif_path = self.cif_var.get().strip()
        if cif_path:
            if not Path(cif_path).is_file():
                raise ValueError(f"файл CIF не найден: {cif_path}")
            return {
                "cif": cif_path,
                "formula": self.formula_var.get().strip(),
                "number": 0,
                "setting": 0,
                "cell": {},
                "z": 0.0,
                "density": None,
                "wavelength": wavelength,
                "d_min": d_min,
                "two_min": two_min,
                "two_max": two_max,
            }
        formula = self.formula_var.get().strip()
        if not formula:
            raise ValueError("задайте химическую формулу")
        number = int(self.group_var.get().strip())
        items = settings_for(number)
        label = self.setting_var.get()
        setting = next((i for i, item in enumerate(items) if item.label == label), 0)

        system = getattr(self, "_system", crystal_system_of(number))
        fields = CELL_FIELDS.get(system, CELL_FIELDS["triclinic"])
        from_density = bool(self.use_density_var.get())
        if from_density:
            # по объёму ячейка определяется не всегда: для тетрагональной,
            # гексагональной и ромбоэдрической нужен ещё параметр «a»
            needed = ("a",) if system in ("tetragonal", "hexagonal") else ()
            if system == "rhombohedral":
                needed = ("a", "alpha")
        else:
            needed = fields
        cell: dict = {}
        for key in fields:
            value = self._number(self.cell_vars[key])
            if value is None:
                if key not in needed:
                    continue
                raise ValueError(f"не задан параметр ячейки «{FIELD_LABELS[key]}»")
            cell[key] = value
        z = self._number(self.z_var, 1.0) or 1.0
        density = self._number(self.density_var) if from_density else None
        if from_density and density:
            # ячейка по плотности: объём из Z, M и ρ, недостающий параметр
            # («a» для тетрагональной и гексагональной, «α» для
            # ромбоэдрической) берётся из полей окна
            volume = volume_from_density(formula, z, density)
            derived = cell_from_volume(system, volume, a=cell.get("a"),
                                       alpha=cell.get("alpha"))
            if not derived:
                raise ValueError(
                    f"по объёму ячейку системы «{SYSTEM_LABELS.get(system, system)}» "
                    "определить нельзя — укажите параметры ячейки вручную")
            cell = derived
        return {
            "formula": formula,
            "number": number,
            "setting": setting,
            "cell": cell,
            "z": z,
            "density": density,
            "wavelength": wavelength,
            "d_min": d_min,
            "two_min": two_min,
            "two_max": two_max,
        }

    def calculate(self) -> object | None:
        """Выполняет расчёт и показывает результат; возвращает результат."""
        try:
            data = self._collect()
        except Exception as error:
            messagebox.showerror("Нужны данные", str(error))
            return None
        try:
            if data.get("cif"):
                result = theoretical_pattern_from_cif(
                    data["cif"], wavelength=data["wavelength"], d_min=data["d_min"])
            else:
                result = theoretical_pattern(
                    data["formula"], data["number"], data["cell"],
                    wavelength=data["wavelength"], d_min=data["d_min"],
                    z=data["z"], setting=data["setting"], density=data["density"],
                )
        except Exception as error:
            messagebox.showerror("Расчёт не выполнен", str(error))
            return None
        self.result = result
        self._show(result, data)
        return result

    def _show(self, result, data: dict) -> None:
        for item in self.tree.get_children():
            self.tree.delete(item)
        for line in result.lines:
            if line.two_theta_deg is None:
                continue
            if not (data["two_min"] - 1e-9 <= line.two_theta_deg <= data["two_max"] + 1e-9):
                continue
            hkl = _format_hkl(line.hkl)
            self.tree.insert("", "end", values=(
                hkl,
                f"{line.d_A:.4f}".replace(".", ","),
                f"{line.two_theta_deg:.3f}".replace(".", ","),
                line.multiplicity,
                f"{(line.intensity or 0.0):.1f}".replace(".", ","),
            ))
        summary = (f"линий: {len(result.lines)}; M = {result.molar_mass:.3f} г/моль; "
                   f"V = {result.volume_A3:.2f} Å³")
        if data.get("cif"):
            summary = f"по структуре; {summary}"
        self.summary_var.set(summary)
        text = [f"Условия погашений ({result.space_group}):"]
        text.extend(f"  • {rule}" for rule in result.conditions)
        text.append("")
        text.append("Ограничения расчёта:")
        text.extend(f"  • {note}" for note in result.notes)
        self.notes_text.configure(state="normal")
        self.notes_text.delete("1.0", "end")
        self.notes_text.insert("1.0", "\n".join(text))
        self.notes_text.configure(state="disabled")
        self._draw_plot(result, data)

    def _draw_plot(self, result, data: dict) -> None:
        from ..plots import plot_theoretical_pattern
        from ..theory import simulated_profile

        x, y = simulated_profile(result.lines, wavelength=data["wavelength"],
                                 two_theta_min=data["two_min"], two_theta_max=data["two_max"],
                                 step=0.02)
        path = self._plot_dir / "theory.png"
        try:
            plot_theoretical_pattern(path, result.lines, x, y,
                                     title=f"{result.formula} — {result.space_group}")
        except Exception:                     # pragma: no cover - matplotlib может отсутствовать
            return
        self.canvas.delete("all")
        try:
            image = tk.PhotoImage(file=str(path))
        except Exception:                     # pragma: no cover
            return
        width = image.width()
        if width > 900:
            image = image.subsample(int(width // 900) + 1)
        self._photo = image
        self.canvas.create_image(10, 10, anchor="nw", image=image)

    # -- экспорт -------------------------------------------------------------

    def export_csv(self) -> Path | None:
        """Сохраняет таблицу линий в CSV."""
        if self.result is None:
            messagebox.showinfo("Нет расчёта", "Сначала выполните расчёт.")
            return None
        path = filedialog.asksaveasfilename(
            title="Сохранить таблицу линий",
            defaultextension=".csv",
            filetypes=[("CSV", "*.csv"), ("Все файлы", "*.*")])
        if not path:
            return None
        target = Path(path)
        with target.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["h", "k", "l", "d_A", "two_theta_deg", "multiplicity", "intensity"])
            for line in self.result.lines:
                writer.writerow([
                    line.hkl[0], line.hkl[1], line.hkl[2],
                    f"{line.d_A:.6f}",
                    "" if line.two_theta_deg is None else f"{line.two_theta_deg:.4f}",
                    line.multiplicity,
                    "" if line.intensity is None else f"{line.intensity:.3f}",
                ])
        return target

    def save_phase_model(self) -> Path | None:
        """Сохраняет модель фазы в JSON для ``xrd-refine``."""
        if self.result is None:
            messagebox.showinfo("Нет расчёта", "Сначала выполните расчёт.")
            return None
        path = filedialog.asksaveasfilename(
            title="Сохранить модель фазы",
            defaultextension=".json",
            filetypes=[("JSON", "*.json"), ("Все файлы", "*.*")])
        if not path:
            return None
        target = Path(path)
        result = self.result
        payload = {
            "phases": [{
                "phase_id": result.formula.replace(" ", ""),
                "name": f"{result.formula} — {result.space_group}",
                "crystal_system": result.crystal_system,
                "cell": {key: result.cell.get(key) for key in
                         ("a", "b", "c", "alpha", "beta", "gamma")},
                "centering": result.centering,
                "hkl": [list(line.hkl) for line in result.lines],
                "reference_intensities": [round(line.intensity or 0.0, 4)
                                          for line in result.lines],
                "source": "theory",
            }],
            "meta": {
                "formula": result.formula,
                "molar_mass": result.molar_mass,
                "space_group_number": result.space_group_number,
                "space_group": result.space_group,
                "volume_A3": result.volume_A3,
                "wavelength": result.wavelength,
                "note": ("интенсивности — оценка по модели «средней структуры»; "
                         "для точных значений нужен CIF"),
            },
        }
        target.write_text(json.dumps(payload, ensure_ascii=False, indent=2),
                          encoding="utf-8")
        if self.on_model_saved:
            self.on_model_saved(target)
        return target
