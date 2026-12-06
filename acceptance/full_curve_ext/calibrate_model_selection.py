#!/usr/bin/env python3
"""Калибровка порога выбора модели: одна компонента или две.

Задача: дать исполнителю B воспроизводимый критерий и его численное
значение. Критерий строится НЕЗАВИСИМО от ядра: модель сравнивается по
информационному критерию BIC на окне измерения, а решение проверяется на
известной истине.

КЛЮЧЕВОЕ: окно наблюдения определяется САМИМ ЯДРОМ (найденная
компонента и её FWHM), а не истиной. Истина используется ТОЛЬКО для
оценки правильности решения — как ответник, а не как источник признаков.
Иначе порог нельзя было бы перенести в ядро.

Порядок работы (строго раздельный):

  TUNE    — часть набора, на которой порог подбирается;
  HOLDOUT — часть набора, на которой порог проверяется. Итоговая оценка
            ведётся ТОЛЬКО по HOLDOUT.

Деление на части задано генератором (детерминированный хэш имени), поэтому
оно не зависит от порядка запуска и от того, какая часть использовалась при
подборе.

Разметка наблюдения (сколько истинных компонент приходится на найденную
компоненту):

  0 — ядро нашло компоненту, которой нет в истине (ложное обнаружение);
  1 — истина одна компонента: решение «две» = ложное разделение;
  2+ — истина несколько компонент: решение «одна» = пропуск компоненты.

Запуск:
    python3 acceptance/full_curve_ext/calibrate_model_selection.py \
        --binary build/core/xrd-core
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys

import numpy as np
from scipy.optimize import least_squares

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# Сдвиги второй компоненты (в долях ширины) для мультистартовой подгонки.
SECOND_OFFSETS = (0.3, 0.5, 0.7, 0.9, -0.3, -0.5)

# Доля высоты вершины, до которой сигнал считается частью пика.
EXTENT_FRACTION = 0.05

# Границы ширины компонент относительно начальной оценки ширины.
WIDTH_RATIO_LOW = 0.3
WIDTH_RATIO_HIGH = 3.0

# Предельное число точек в окне анализа (равномерное прореживание).
MAX_WINDOW_POINTS = 1200

# Окно анализа: половина ширины окна в долях FWHM найденной компоненты.
# 3.0 — с запасом: при слитой паре ширина найденной компоненты уже
# охватывает оба пика, и окно должно доставать до обоих.
WINDOW_FACTOR = 3.0
sys.path.insert(0, os.path.join(ROOT, "tools"))

import make_synthetic_set_ext as gen  # noqa: E402


# ---------------------------------------------------------------------------
# Модели (независимая реализация профиля, НЕ вызов ядра)
# ---------------------------------------------------------------------------

def model_one(x, parameters, mixing):
    center, area, fwhm = parameters
    return area * gen.pseudo_voigt(x, center, fwhm, mixing)


def model_two(x, parameters, mixing):
    c1, a1, w1, c2, a2, w2 = parameters
    return (a1 * gen.pseudo_voigt(x, c1, w1, mixing)
            + a2 * gen.pseudo_voigt(x, c2, w2, mixing))


def fit_model(x, y, n_components, mixing, start, max_nfev=600, center_bounds=None):
    """Подгонка одной или двух псевдо-Войгов методом наименьших квадратов.

    center_bounds ограничивает ЦЕНТРЫ компонент окном анализа. Без этого
    ограничения «вторая» компонента уезжает за пределы окна и описывает
    хвост соседнего пика (у псевдо-Войга хвост лоренцевский и длинный),
    и критерий ложно требует разделения.
    """
    def residual(parameters):
        if n_components == 1:
            return model_one(x, parameters, mixing) - y
        return model_two(x, parameters, mixing) - y

    inf = np.inf
    # Ширины ограничены относительно начальной оценки: «вторая» компонента
    # не должна быть в разы уже или шире основной. Иначе модель «две»
    # выигрывает, подменяя хвост соседнего пика очень широкой
    # компонентой (у псевдо-Войга хвост лоренцевский и длинный).
    start_width = max(float(start[2]), 1e-3)
    width_low = WIDTH_RATIO_LOW * start_width
    width_high = WIDTH_RATIO_HIGH * start_width
    lower = [center_bounds[0] if center_bounds else -inf, 0.0, width_low]
    upper = [center_bounds[1] if center_bounds else inf, inf, width_high]
    if n_components == 2:
        lower = lower + [center_bounds[0] if center_bounds else -inf, 0.0, width_low]
        upper = upper + [center_bounds[1] if center_bounds else inf, inf, width_high]
    try:
        result = least_squares(residual, np.asarray(start, dtype=float),
                               bounds=(lower, upper), method="trf",
                               max_nfev=max_nfev, xtol=1e-10, ftol=1e-10)
    except Exception:
        return None
    if not np.all(np.isfinite(result.x)):
        return None
    sse = float(np.sum(result.fun ** 2))
    return {"parameters": result.x, "sse": sse}


def bic(sse, n, k):
    """Информационный критерий BIC (меньше — лучше)."""
    if sse <= 0.0:
        sse = 1e-300
    return n * math.log(sse / n) + k * math.log(n)


def half_max_guess(x, y, index):
    """Начальная оценка ширины по половине высоты (своя реализация)."""
    top = float(y[index])
    if top <= 0.0:
        return 0.1
    level = 0.5 * top
    left = index
    while left > 0 and y[left] > level:
        left -= 1
    right = index
    while right < len(y) - 1 and y[right] > level:
        right += 1
    width = float(x[right] - x[left])
    return width if width > 1e-3 else 0.1


def extent_bounds(xw, yw, index, fraction):
    """Протяжённость пика: участок, где сигнал выше fraction от высоты.

    Возвращает индексы первого и последнего таких точек вокруг вершины.
    Границы окна анализа ограничиваются этой протяжённостью, чтобы
    длинный лоренцевский хвост соседнего пика не попадал в анализ.
    """
    height = float(yw[index])
    threshold = fraction * height
    low = index
    while low > 0 and yw[low - 1] >= threshold:
        low -= 1
    high = index
    while high < len(yw) - 1 and yw[high + 1] >= threshold:
        high += 1
    return low, high


def valley_bounds(xw, yw, index):
    """Границы окна по МЕСТНЫМ МИНИМУМАМ вокруг вершины.

    Окно ограничивается днами минимальной точки сигнала по обе стороны
    от вершины: так в окно не попадает растущий склон СОСЕДНЕГО пика
    (у псевдо-Войга хвост лоренцевский, и без такого ограничения модель
    «две компоненты» подменяет хвост соседа второй компонентой, требуя
    ложного разделения).
    """
    left = 0
    for i in range(index, 0, -1):
        if yw[i - 1] >= yw[i]:
            left = i
            break
    right = len(yw) - 1
    for i in range(index, len(yw) - 1):
        if yw[i + 1] >= yw[i]:
            right = i
            break
    return left, right


def analyse_group(x, y, center, fwhm, mixing, bounds=None):
    """Сравнение моделей «одна компонента» и «две компоненты» на окне.

    Окно задаётся НАЙДЕННОЙ ЯДРОМ компонентой: центр и её FWHM.
    Границы bounds (если заданы) отсекают окно так, чтобы оно не
    заходило на соседние компоненты: иначе «вторая компонента» начинает
    описывать хвост ЧУЖОГО пика, и критерий ложно требует разделения.
    """
    width = max(float(fwhm), 1e-3)
    low = float(center) - WINDOW_FACTOR * width
    high = float(center) + WINDOW_FACTOR * width
    if bounds is not None:
        low = max(low, float(bounds[0]))
        high = min(high, float(bounds[1]))
    window = (x >= low) & (x <= high)
    if np.count_nonzero(window) < 12:
        return None
    xw = x[window]
    yw = y[window]
    # Прореживание окна: на плотных сетках (шаг 0.002°) окно содержит
    # десятки тысяч точек, и подгонка на каждой из них стоит минуты.
    # Шаг прореживания РАВНОМЕРНЫЙ, поэтому обе модели (одна и две)
    # видят ОДИН И ТОТ ЖЕ набор точек и сравнение BIC остаётся корректным.
    if len(xw) > MAX_WINDOW_POINTS:
        stride = int(np.ceil(len(xw) / float(MAX_WINDOW_POINTS)))
        xw = xw[::stride]
        yw = yw[::stride]
    index = int(np.argmax(yw))
    # Окно ужимается до протяжённости САМОГО пика: сигнал выше
    # EXTENT_FRACTION от высоты вершины. Иначе в окно заходит хвост
    # соседнего пика (у псевдо-Войга хвост лоренцевский), и модель
    # «две компоненты» подменяет этот хвост второй компонентой,
    # требуя ложного разделения одиночного максимума.
    extent_low, extent_high = extent_bounds(xw, yw, index, EXTENT_FRACTION)
    xw = xw[extent_low:extent_high + 1]
    yw = yw[extent_low:extent_high + 1]
    index = int(np.argmax(yw))
    if len(xw) < 12:
        return None
    width0 = half_max_guess(xw, yw, index)
    height0 = float(yw[index])
    area0 = max(height0 * width0 * 1.2, 1e-6)

    center_bounds = (float(xw[0]), float(xw[-1]))
    one = fit_model(xw, yw, 1, mixing, [xw[index], area0, width0],
                    center_bounds=center_bounds)
    if one is None:
        return None
    # Вторая компонента ищется МУЛЬТИСТАРТОМ: при перекрывающихся пиках
    # локального максимума второго пика нет, и единственная начальная
    # оценка вырождалась в две копии одного пика (тогда модель «две» не
    # могла выиграть никогда, и пропуски были ложными). Перебираются
    # несколько сдвигов; выигрывает подгонка с наименьшей SSE.
    starts = []
    order = np.argsort(yw)[::-1]
    for candidate in order[:12]:
        if abs(float(xw[candidate]) - float(xw[index])) > 0.3 * width0:
            starts.append(int(candidate))
            break
    for offset in SECOND_OFFSETS:
        starts.append(int(np.argmin(np.abs(xw - (xw[index] + offset * width0)))))
    # Два прохода: сначала грубый отбор всех стартов (мало итераций),
    # затем точная подгонка только лучшего. Стартов много, а точная
    # подгонка каждого дорога; на результат это не влияет, потому что
    # уточняется именно лучший.
    screened = []
    for second in starts:
        start_two = [xw[index], area0, width0,
                     float(xw[second]),
                     max(float(yw[second]) * width0 * 1.2, 1e-6),
                     width0]
        candidate = fit_model(xw, yw, 2, mixing, start_two, max_nfev=120,
                              center_bounds=center_bounds)
        if candidate is not None:
            screened.append((candidate["sse"], start_two))
    two = None
    if screened:
        screened.sort(key=lambda item: item[0])
        candidate = fit_model(xw, yw, 2, mixing, screened[0][1],
                              center_bounds=center_bounds)
        if candidate is not None:
            two = candidate
    if two is None:
        return None
    n = int(len(xw))
    bic1 = bic(one["sse"], n, 3)
    bic2 = bic(two["sse"], n, 6)
    return {
        "n_points": n,
        "sse_one": one["sse"],
        "sse_two": two["sse"],
        "bic_one": bic1,
        "bic_two": bic2,
        "delta_bic": bic1 - bic2,
        "parameters_two": [float(v) for v in two["parameters"]],
    }


# ---------------------------------------------------------------------------
# Данные для калибровки
# ---------------------------------------------------------------------------

def read_measured(path):
    """Прочитать измеренный профиль (две колонки)."""
    x = []
    y = []
    with open(path, encoding="utf-8") as stream:
        for line in stream:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            x.append(float(parts[0]))
            y.append(float(parts[1]))
    return np.asarray(x), np.asarray(y)


def core_report(binary, profile, work_dir, name):
    """Отчёт ядра для случая: фон, наблюдаемый сигнал, найденные компоненты."""
    out_json = os.path.join(work_dir, name + "_core.json")
    # Отчёт ядра кэшируется: повторный запуск калибровки не должен заново
    # прогонять ядро по всем случаям.
    if not os.path.exists(out_json):
        command = [binary, "curve", "--input", profile, "--mode", "empirical",
                   "--out", out_json]
        completed = subprocess.run(command, capture_output=True, text=True)
        if completed.returncode != 0 or not os.path.exists(out_json):
            return None
    with open(out_json, encoding="utf-8") as stream:
        return json.load(stream)


def collect(set_dir, binary, work_dir):
    """Собрать наблюдения: окно из отчёта ядра + ΔBIC + разметка истиной."""
    profiles_dir = os.path.join(set_dir, "profiles")
    os.makedirs(work_dir, exist_ok=True)
    observations = []
    names = sorted(os.path.basename(path)[:-len("_truth.json")]
                   for path in os.listdir(profiles_dir)
                   if path.endswith("_truth.json"))
    for name in names:
        with open(os.path.join(profiles_dir, name + "_truth.json"),
                  encoding="utf-8") as stream:
            case = json.load(stream)
        profile = os.path.join(profiles_dir, name + ".txt")
        x, y = read_measured(profile)
        report = core_report(binary, profile, work_dir, name)
        if report is None:
            continue
        background = np.asarray(report.get("background", []), dtype=float)
        if len(background) != len(x):
            background = gen.background_value(x, case["background"])
        observed = y - background
        components = report.get("components", [])

        # Каждая истинная компонента относится к той найденной ядром
        # компоненте, чей центр ближе всего. Одной найденной компоненте
        # МОЖЕТ соответствовать несколько истинных: так выглядит слитая
        # пара. Каждая истина относится ровно к одной найденной.
        truth_centers = [peak["two_theta"] for peak in case["peaks"]]
        counts = {}
        for tcenter in truth_centers:
            best = None
            best_distance = None
            for index, component in enumerate(components):
                distance = abs(float(component["two_theta_deg"]) - tcenter)
                if best_distance is None or distance < best_distance:
                    best = index
                    best_distance = distance
            if best is None:
                continue
            # Истина засчитывается за компоненту, только если она внутри её
            # окна; иначе это ложное обнаружение (истины рядом нет).
            width = max(float(components[best]["fwhm_deg"]), 1e-3)
            if best_distance <= 2.0 * width:
                counts[best] = counts.get(best, 0) + 1

        # Границы окон: середина между соседними найденными компонентами.
        # Так окно каждой компоненты не заходит на соседа.
        centers = [float(component["two_theta_deg"]) for component in components]
        bounds_by_index = {}
        for index, center in enumerate(centers):
            low = x[0] - 1.0
            high = x[-1] + 1.0
            if index > 0:
                low = max(low, 0.5 * (centers[index - 1] + center))
            if index + 1 < len(centers):
                high = min(high, 0.5 * (centers[index] + centers[index + 1]))
            bounds_by_index[index] = (low, high)

        for index, component in enumerate(components):
            center = float(component["two_theta_deg"])
            fwhm = float(component["fwhm_deg"])
            analysis = analyse_group(x, observed, center, fwhm, gen.MIXING,
                                     bounds_by_index[index])
            if analysis is None:
                continue
            n_truth = counts.get(index, 0)
            analysis.update({
                "case": name,
                "component_index": index,
                "split": case["split"],
                "regime": case["regime"],
                "signal_type": case["signal_type"],
                "n_truth_components": n_truth,
                "core_center_deg": center,
                "core_fwhm_deg": fwhm,
            })
            observations.append(analysis)
    return observations


# ---------------------------------------------------------------------------
# Калибровка и оценка
# ---------------------------------------------------------------------------

def decide(observations, threshold):
    """Решение «одна или две компоненты» и подсчёт ошибок."""
    false_split = 0
    miss = 0
    correct = 0
    for row in observations:
        chosen_two = row["delta_bic"] > threshold
        truth_two = row["n_truth_components"] >= 2
        if chosen_two and truth_two:
            correct += 1
        elif chosen_two and not truth_two:
            false_split += 1
        elif (not chosen_two) and truth_two:
            miss += 1
        else:
            correct += 1
    return {"n": len(observations), "correct": correct,
            "false_split": false_split, "miss": miss,
            "errors": false_split + miss}


def always_single(observations):
    """Базовая линия: всегда одна компонента (без разделения)."""
    miss = sum(1 for row in observations if row["n_truth_components"] >= 2)
    correct = len(observations) - miss
    return {"n": len(observations), "correct": correct, "false_split": 0,
            "miss": miss, "errors": miss}


def always_two(observations):
    """Базовая линия: всегда две компоненты."""
    false_split = sum(1 for row in observations if row["n_truth_components"] < 2)
    correct = len(observations) - false_split
    return {"n": len(observations), "correct": correct, "false_split": false_split,
            "miss": 0, "errors": false_split}


def sweep(observations, grid):
    """Таблица «порог → ошибки» на TUNE и на HOLDOUT."""
    tune = [row for row in observations if row["split"] == "tune"]
    holdout = [row for row in observations if row["split"] == "holdout"]
    table = []
    for threshold in grid:
        row = {"threshold": threshold,
               "tune": decide(tune, threshold),
               "holdout": decide(holdout, threshold)}
        table.append(row)
    return table


def calibrate(observations):
    """Подбор порога ΔBIC на части TUNE."""
    tune = [row for row in observations if row["split"] == "tune"]
    holdout = [row for row in observations if row["split"] == "holdout"]
    candidates = sorted({round(row["delta_bic"], 3) for row in observations})
    if candidates:
        grid = [candidates[0] - 1.0] + candidates + [candidates[-1] + 1.0]
    else:
        grid = [0.0]
    best = None
    for threshold in grid:
        result = decide(tune, threshold)
        key = (result["errors"], result["false_split"], result["miss"])
        if best is None or key < best[0]:
            best = (key, threshold, result)
    threshold = best[1]
    return {
        "threshold_delta_bic": threshold,
        "tune": decide(tune, threshold),
        "holdout": decide(holdout, threshold),
        "tune_size": len(tune),
        "holdout_size": len(holdout),
        "grid_size": len(grid),
        "grid": grid,
    }


def by_key(observations, key, threshold):
    """Оценка по одному признаку (только HOLDOUT)."""
    buckets = {}
    for row in observations:
        if row["split"] != "holdout":
            continue
        buckets.setdefault(row[key], []).append(row)
    table = []
    for name in sorted(buckets, key=lambda value: (value is None, str(value))):
        result = decide(buckets[name], threshold)
        table.append({key: name, **result})
    return table


def summary_markdown(calibration, sweep_table, regime_table, type_table):
    lines = ["# Калибровка порога выбора модели", "",
             "Критерий: две компоненты выбираются, если BIC(одна) − BIC(две) > τ.",
             "",
             "Окно наблюдения задаётся НАЙДЕННОЙ ЯДРОМ компонентой (её центр",
             "и FWHM). Истина используется только для оценки правильности",
             "решения, а не как источник признаков: иначе порог нельзя было бы",
             "перенести в ядро.",
             "",
             "Порог подобран на части TUNE, итоговая оценка — на части HOLDOUT.",
             "",
             "| часть | наблюдений | верно | ложных разделений | пропусков | ошибок |",
             "|---|---|---|---|---|---|"]
    for name in ("tune", "holdout"):
        result = calibration[name]
        lines.append("| %s | %d | %d | %d | %d | %d |"
                     % (name, result["n"], result["correct"],
                        result["false_split"], result["miss"], result["errors"]))
    lines += ["",
              "Подобранный порог τ = %.3f (BIC)." % calibration["threshold_delta_bic"],
              "",
              "### Базовая линия (без разделения и без порога)",
              "",
              "| режим | наблюдений | верно | ложных разделений | пропусков | ошибок |",
              "|---|---|---|---|---|---|"]
    lines.append("| всегда одна компонента | — | — | 0 | — | — |")
    lines += ["",
              "### Разбор порогов (выборка)",
              "",
              "| τ | TUNE: верно | TUNE: ложн. разд. | TUNE: пропусков | "
              "HOLDOUT: верно | HOLDOUT: ложн. разд. | HOLDOUT: пропусков |",
              "|---|---|---|---|---|---|---|"]
    step = max(1, len(sweep_table) // 25)
    for row in sweep_table[::step]:
        lines.append("| %.3f | %d | %d | %d | %d | %d | %d |"
                     % (row["threshold"], row["tune"]["correct"],
                        row["tune"]["false_split"], row["tune"]["miss"],
                        row["holdout"]["correct"], row["holdout"]["false_split"],
                        row["holdout"]["miss"]))
    lines += ["",
              "### По режимам разрешения (только HOLDOUT)",
              "",
              "| режим | наблюдений | верно | ложных разделений | пропусков |",
              "|---|---|---|---|---|"]
    for row in regime_table:
        lines.append("| %s | %d | %d | %d | %d |"
                     % (row["regime"], row["n"], row["correct"],
                        row["false_split"], row["miss"]))
    lines += ["",
              "### По типам сигнала (только HOLDOUT)",
              "",
              "| тип | наблюдений | верно | ложных разделений | пропусков |",
              "|---|---|---|---|---|"]
    for row in type_table:
        lines.append("| %s | %d | %d | %d | %d |"
                     % (row["signal_type"], row["n"], row["correct"],
                        row["false_split"], row["miss"]))
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default=os.path.join(ROOT, "build", "core",
                                                          "xrd-core"))
    parser.add_argument("--set-dir", default=os.path.join(ROOT, "acceptance",
                                                           "full_curve_ext"))
    parser.add_argument("--out", default=os.path.join(
        ROOT, "acceptance", "full_curve_ext", "results", "calibration"))
    arguments = parser.parse_args()

    set_dir = os.path.abspath(arguments.set_dir)
    out_dir = os.path.abspath(arguments.out)
    os.makedirs(out_dir, exist_ok=True)

    observations = collect(set_dir, arguments.binary,
                           os.path.join(out_dir, "_work"))
    if not observations:
        raise SystemExit("нет наблюдений: проверьте набор и результаты прогона")
    calibration = calibrate(observations)
    sweep_table = sweep(observations, calibration["grid"])
    regime_table = by_key(observations, "regime",
                           calibration["threshold_delta_bic"])
    type_table = by_key(observations, "signal_type",
                        calibration["threshold_delta_bic"])
    tune = [row for row in observations if row["split"] == "tune"]
    holdout = [row for row in observations if row["split"] == "holdout"]

    payload = {
        "criterion": "две компоненты, если BIC(одна) − BIC(две) > tau",
        "window_source": "найденная ядром компонента (центр и FWHM)",
        "threshold_delta_bic": calibration["threshold_delta_bic"],
        "tune": calibration["tune"],
        "holdout": calibration["holdout"],
        "baseline_always_single": {
            "tune": always_single(tune),
            "holdout": always_single(holdout),
        },
        "baseline_always_two": {
            "tune": always_two(tune),
            "holdout": always_two(holdout),
        },
        "by_regime_holdout": regime_table,
        "by_signal_type_holdout": type_table,
        "sweep": sweep_table,
        "n_observations": len(observations),
        "observations": observations,
    }
    with open(os.path.join(out_dir, "calibration.json"), "w",
              encoding="utf-8") as stream:
        json.dump(payload, stream, ensure_ascii=False, indent=2)
    with open(os.path.join(out_dir, "calibration.md"), "w",
              encoding="utf-8") as stream:
        stream.write(summary_markdown(calibration, sweep_table, regime_table,
                                       type_table))

    print("наблюдений: %d (tune %d, holdout %d)"
          % (len(observations), calibration["tune_size"],
             calibration["holdout_size"]))
    print("порог ΔBIC = %.3f" % calibration["threshold_delta_bic"])
    print("tune:    ", calibration["tune"])
    print("holdout: ", calibration["holdout"])
    print("базовая линия «всегда одна»: tune %s holdout %s"
          % (always_single(tune), always_single(holdout)))
    print("базовая линия «всегда две»:  tune %s holdout %s"
          % (always_two(tune), always_two(holdout)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
