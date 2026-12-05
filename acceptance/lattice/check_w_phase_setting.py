#!/usr/bin/env python3
"""Проверка установки W-фазы SrCo₂Fe₁₆O₂₇: что содержит CIF и что означает
обозначение «W» в имени файла.

Проверяются три вещи:

1. Что РЕАЛЬНО записано в data/cif/34_SrCo2Fe16O27_W.cif: пространственная
   группа, установка (ортромбическая), параметры ячейки, объём.
2. Связь ортромбической установки с гексагональной (P6₃/mmc, № 194):
   ортромбическая ячейка — удвоенная сверхрешётка гексагональной
   (a_o = a_h, b_o = a_h + 2b_h, c_o = c_h), поэтому объём должен быть вдвое
   больше, а набор межплоскостных расстояний — тем же. Это и проверяется:
   списки d для обеих установок сравниваются.
3. Чего НЕ можно делать: переносить параметры из одной установки в другую
   без установленного соответствия. Поэтому в отчёте параметры приводятся в
   той установке, в которой их действительно содержит файл.

Запуск:
    python3 acceptance/lattice/check_w_phase_setting.py
"""

from __future__ import annotations

import json
import math
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CIF = os.path.join(ROOT, "data", "cif", "34_SrCo2Fe16O27_W.cif")
PHASES = os.path.join(ROOT, "acceptance", "srw_n5_final", "phases.json")
OUT = os.path.join(ROOT, "acceptance", "lattice", "w_phase_setting.json")


def read_cif_head(path):
    """Читает параметры ячейки и группу из заголовка CIF."""
    cell = {}
    group = None
    volume = None
    ops = []
    in_ops = False
    with open(path, encoding="utf-8") as stream:
        for line in stream:
            line = line.strip()
            if line.startswith("_cell_length_a"):
                cell["a"] = float(re.split(r"[\s(]", line)[1])
            elif line.startswith("_cell_length_b"):
                cell["b"] = float(re.split(r"[\s(]", line)[1])
            elif line.startswith("_cell_length_c"):
                cell["c"] = float(re.split(r"[\s(]", line)[1])
            elif line.startswith("_cell_angle_alpha"):
                cell["alpha"] = float(line.split()[1])
            elif line.startswith("_cell_angle_beta"):
                cell["beta"] = float(line.split()[1])
            elif line.startswith("_cell_angle_gamma"):
                cell["gamma"] = float(line.split()[1])
            elif line.startswith("_cell_volume"):
                volume = float(re.split(r"[\s(]", line)[1])
            elif line.startswith("_symmetry_space_group_name_H-M"):
                group = line.split()[1]
            elif line.startswith("_symmetry_equiv_pos_as_xyz") or \
                    line.startswith("_space_group_symop_operation_xyz"):
                in_ops = True
            elif in_ops:
                if line.startswith("loop_") or line.startswith("_"):
                    in_ops = False
                else:
                    ops.append(line.strip().strip("'\""))
    return cell, group, volume, ops


def d_orthorhombic(cell, h, k, l):
    inv = (1.0 / cell["a"] ** 2, 1.0 / cell["b"] ** 2, 1.0 / cell["c"] ** 2)
    d2 = h * h * inv[0] + k * k * inv[1] + l * l * inv[2]
    return 1.0 / math.sqrt(d2) if d2 > 0 else None


def d_hexagonal(a, c, h, k, l):
    """d для гексагональной ячейки (a, c; γ = 120°)."""
    inv_a2 = 4.0 / (3.0 * a * a)
    d2 = inv_a2 * (h * h + h * k + k * k) + l * l / (c * c)
    return 1.0 / math.sqrt(d2) if d2 > 0 else None


def main():
    cell, group, volume, ops = read_cif_head(CIF)
    with open(PHASES, encoding="utf-8") as stream:
        phases = json.load(stream)["phases"]
    w = [p for p in phases if p["phase_id"] == "34_SrCo2Fe16O27_W"][0]

    v_orth = cell["a"] * cell["b"] * cell["c"]
    # Гексагональная установка той же структуры: a_h = a_o, c_h = c_o.
    a_h = cell["a"]
    c_h = cell["c"]
    v_hex = math.sqrt(3.0) / 2.0 * a_h * a_h * c_h

    # Набор d ортромбической ячейки: полный (перебор индексов) и отдельно —
    # тот, что реально используется в модели фазы.
    d_orth_full = []
    for h in range(-8, 9):
        for k in range(-8, 9):
            for l in range(-40, 41):
                if h == 0 and k == 0 and l == 0:
                    continue
                value = d_orthorhombic(cell, h, k, l)
                if value is not None and 0.5 < value < 100.0:
                    d_orth_full.append(value)
    d_orth_full.sort()
    d_orth = sorted({round(d_orthorhombic(cell, *hkl), 6)
                     for hkl in w["hkl"] if d_orthorhombic(cell, *hkl)})
    # Тот же набор в гексагональной установке: перебираем индексы и ищем
    # совпадения по d.
    d_hex = []
    for h in range(-8, 9):
        for k in range(-8, 9):
            for l in range(-40, 41):
                if h == 0 and k == 0 and l == 0:
                    continue
                value = d_hexagonal(a_h, c_h, h, k, l)
                if value is not None and 0.5 < value < 100.0:
                    d_hex.append(value)
    d_hex.sort()
    # Сопоставление: для каждого d ортромбической ячейки ищем ближайший d
    # гексагональной и считаем относительное расхождение.
    import bisect
    deviations = []
    for value in d_orth:
        index = bisect.bisect_left(d_hex, value)
        candidates = [d_hex[j] for j in (index - 1, index) if 0 <= j < len(d_hex)]
        best = min(candidates, key=lambda other: abs(other - value))
        deviations.append(abs(best - value) / value)
    max_dev = max(deviations) if deviations else 0.0

    # Обратная проверка: сколько d гексагональной установки не имеет пары в
    # ортромбической (в том же диапазоне d).
    # Строгая обратная проверка: индексы переводятся по найденному
    # соответствию h_o = (h_h, h_h + 2k_h, l_h), и d сравниваются попарно.
    reverse_dev = []
    for h in range(-6, 7):
        for k in range(-6, 7):
            for l in range(-30, 31):
                if h == 0 and k == 0 and l == 0:
                    continue
                d_h = d_hexagonal(a_h, c_h, h, k, l)
                d_o = d_orthorhombic(cell, h, h + 2 * k, l)
                if d_h is None or d_o is None:
                    continue
                reverse_dev.append(abs(d_o - d_h) / d_h)
    max_rev = max(reverse_dev) if reverse_dev else 0.0
    unmatched = sum(1 for value in reverse_dev if value > 1e-3)
    checked = len(reverse_dev)

    result = {
        "cif": os.path.relpath(CIF, ROOT),
        "cif_space_group_hm": group,
        "cif_cell": cell,
        "cif_cell_volume_A3": volume,
        "computed_cell_volume_A3": v_orth,
        "n_symmetry_operations_in_cif": len(ops),
        "symmetry_operations": ops,
        "model_phase": {
            "phase_id": w["phase_id"],
            "system": w["system"],
            "cell": w["cell"],
            "n_hkl_in_model": len(w["hkl"]),
        },
        "hexagonal_alternative": {
            "space_group": "P 63/m m c (№ 194), гексагональная установка",
            "a_A": a_h,
            "b_A": a_h,
            "c_A": c_h,
            "alpha": 90.0,
            "beta": 90.0,
            "gamma": 120.0,
            "volume_A3": v_hex,
            "volume_ratio_orth_over_hex": v_orth / v_hex,
            "relation": "a_o = a_h, b_o = a_h + 2b_h, c_o = c_h; "
                        "ор��оромбическая ячейка — сверхрешётка индекса 2",
            "note": "перенос параметров допустим только при установленном "
                    "соответствии (здесь оно проверено совпадением наборов d)",
        },
        "correspondence_check": {
            "n_d_orthorhombic": len(d_orth),
            "n_d_orthorhombic_full": len(d_orth_full),
            "n_d_hexagonal": len(d_hex),
            "max_relative_deviation_of_d": max_dev,
            "n_pairs_above_tolerance": unmatched,
            "max_relative_deviation_of_d_reverse": max_rev,
            "index_transformation": "h_o = (h_h, h_h + 2k_h, l_h)",
            "n_hexagonal_d_checked": checked,
            "tolerance": 1e-3,
            "passed": bool(max_dev < 1e-3 and max_rev < 1e-3),
        },
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as stream:
        json.dump(result, stream, ensure_ascii=False, indent=1)

    print("CIF: группа по H-M = %s" % group)
    print("ячейка в CIF: a = %.5f, b = %.5f, c = %.5f, углы 90/90/90, V = %.3f Å³"
          % (cell["a"], cell["b"], cell["c"], v_orth))
    print("операций симметрии в файле: %d" % len(ops))
    print("в модели фазы: %d hkl" % len(w["hkl"]))
    print("гексагональная установка (№ 194): a = %.5f, c = %.5f, γ = 120°, "
          "V = %.3f Å³ (отношение V_орт/V_hex = %.4f)"
          % (a_h, c_h, v_hex, v_orth / v_hex))
    print("максимальное относительное расхождение d между установками: %.2e"
          % max_dev)
    print("hex d без пары в ортромбической (d ≤ 8 Å): %d из %d"
          % (unmatched, checked))
    print("максимальное обратное расхождение d: %.2e" % max_rev)
    print("отчёт: %s" % OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
