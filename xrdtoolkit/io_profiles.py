"""Чтение и запись профилей: .xy / .dat / .txt / .csv (+ необязательный адаптер XRDML).

Формат входных данных — две или три колонки:
    1) 2θ в градусах, 2) интенсивность (counts), 3) необязательно σ (counts).
Разделители: пробелы, табуляции, запятые, точка с запятой. Строки-комментарии
начинаются с ``#``, ``%``, ``;`` или ``!``.
"""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Sequence

import numpy as np

from .utils import write_csv

DATA_SUFFIXES = {".xy", ".dat", ".txt", ".csv"}
XRDML_SUFFIXES = {".xrdml", ".xml"}
#: Файлы измерений STOE .mdi (текстовый формат с заголовком).
MDI_SUFFIXES = {".mdi"}

#: Ключи заголовка .mdi (нормализованные: нижний регистр, без не-букв).
_MDI_RANGE_KEYS = ("two theta range", "2theta range", "twotheta range", "2th range",
                   "two theta limits", "theta range", "scan range", "range",
                   "two theta", "2theta")
_MDI_STEP_KEYS = ("two theta step", "2theta step", "twotheta step", "2th step",
                  "step size", "step", "increment", "delta")
_MDI_POINTS_KEYS = ("number of points", "number of data points", "n points", "npoints",
                    "points", "data points", "scan points", "number of values", "count")
_MDI_WAVELENGTH_KEYS = ("wavelength", "wave length", "lambda", "k alpha", "kalpha",
                        "k alpha 1", "kalpha1", "characteristic wavelength",
                        "x ray wavelength", "xray wavelength")
_MDI_ANODE_KEYS = ("anode", "anode material", "x ray anode", "source", "x ray source",
                   "tube", "radiation source", "radiation", "target")
_MDI_MONO_KEYS = ("monochromator", "mono", "monochromator status", "monochromator state")
#: Символы анодов, для которых строка вида "cu 1.54184" читается без ключа.
_MDI_ANODE_SYMBOLS = ("cu", "co", "cr", "fe", "ni", "mo", "ag", "au", "pt", "se",
                       "sr", "pd", "rh", "ge", "ti", "zn", "mn", "la", "ce", "sm",
                       "gd", "na", "li", "mg", "al", "si", "cl")
#: Маркер хвоста файла .mdi.
_MDI_TAIL = (-1.0, 0.0, 0.0)


class ProfileError(ValueError):
    """Ошибка чтения/проверки профиля. Обрабатывается как сбой одного образца."""


def _split_line(line: str) -> list[str]:
    line = line.strip()
    if not line:
        return []
    for sep in (";", ","):
        if sep in line:
            return [p for p in re.split(r"[;,]", line) if p.strip() != ""]
    return line.split()


def read_text_profile(path: Path) -> dict:
    """Читает текстовый профиль и возвращает словарь с x, y, sigma, meta."""
    path = Path(path)
    rows: list[tuple[float, float, float | None]] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for lineno, line in enumerate(fh, start=1):
            stripped = line.strip()
            if not stripped or stripped[0] in "#%;!":
                continue
            parts = _split_line(stripped)
            if len(parts) < 2:
                continue
            try:
                x = float(parts[0])
                y = float(parts[1])
            except ValueError:
                # строка не является данными (заголовок, служебная строка)
                continue
            sigma = None
            if len(parts) >= 3:
                try:
                    sigma = float(parts[2])
                except ValueError:
                    sigma = None
            rows.append((x, y, sigma))

    if len(rows) < 10:
        raise ProfileError(
            f"{path.name}: найдено всего {len(rows)} числовых строк — данных недостаточно"
        )

    x = np.array([r[0] for r in rows], dtype=float)
    y = np.array([r[1] for r in rows], dtype=float)
    if all(r[2] is not None for r in rows):
        sigma = np.array([r[2] for r in rows], dtype=float)
        has_sigma = True
    else:
        sigma = None
        has_sigma = False

    return {
        "x": x,
        "y": y,
        "sigma": sigma,
        "has_sigma": has_sigma,
        "meta": {
            "source_file": str(path),
            "format": "text",
            "n_rows": int(len(rows)),
            "has_sigma": has_sigma,
        },
    }


def read_xrdml_profile(path: Path) -> dict:
    """Необязательный адаптер DiffractionML (XRDML).

    Поддерживается типичная структура: ``xrdMeasurements/xrdMeasurement`` с
    ``scanPoints/positions/position`` (2θ в градусах) и
    ``counts/intensities/counts`` (интенсивности).
    """
    import xml.etree.ElementTree as ET

    path = Path(path)
    try:
        tree = ET.parse(path)
    except ET.ParseError as exc:
        raise ProfileError(f"{path.name}: не удалось разобрать XML ({exc})") from exc
    root = tree.getroot()

    def _local(tag: str) -> str:
        return tag.rsplit("}", 1)[-1]

    positions: list[float] = []
    intensities: list[float] = []
    errors: list[float] = []
    for element in root.iter():
        name = _local(element.tag)
        if name == "position" and element.text:
            try:
                positions.append(float(element.text.strip()))
            except ValueError:
                continue
        elif name == "count" and element.text:
            try:
                intensities.append(float(element.text.strip()))
            except ValueError:
                continue
        elif name == "uncertainties" and element.text:
            try:
                errors.append(float(element.text.strip()))
            except ValueError:
                continue

    if not intensities:
        # некоторые файлы хранят значение прямо в контейнере <counts>
        for element in root.iter():
            if _local(element.tag) != "counts" or not element.text:
                continue
            try:
                intensities.append(float(element.text.strip()))
            except ValueError:
                continue

    if len(positions) < 10 or len(positions) != len(intensities):
        raise ProfileError(
            f"{path.name}: XRDML-адаптер не нашёл согласованные positions/counts "
            f"({len(positions)} / {len(intensities)})"
        )

    x = np.array(positions, dtype=float)
    y = np.array(intensities, dtype=float)
    sigma = np.array(errors, dtype=float) if len(errors) == len(positions) else None
    return {
        "x": x,
        "y": y,
        "sigma": sigma,
        "has_sigma": sigma is not None,
        "meta": {
            "source_file": str(path),
            "format": "xrdml",
            "n_rows": int(len(x)),
            "has_sigma": sigma is not None,
        },
    }



def _scan_number_tokens(text: str) -> list[tuple[str, int]]:
    """Числовые токены потока значений: (текст токена, номер строки с нуля).

    Токен — максимальная последовательность символов «цифра, точка, знак, e/E»,
    начинающаяся с цифры, точки или знака (за знаком — цифра или точка). Служебный
    текст числом не считается, слипшиеся поля без разделителя («178.192.») не
    читаются как число — как и в ядре.
    """
    tokens: list[tuple[str, int]] = []
    for line_number, raw_line in enumerate(text.split("\n")):
        position = 0
        length = len(raw_line)
        while position < length:
            char = raw_line[position]
            if char.isdigit() or char == ".":
                start = position
            elif char in "-+" and position + 1 < length and (
                raw_line[position + 1].isdigit() or raw_line[position + 1] == "."
            ):
                start = position
            else:
                position += 1
                continue
            end = position
            while end < length:
                current = raw_line[end]
                if current.isdigit() or current == ".":
                    end += 1
                    continue
                if current in "-+" and end > start and raw_line[end - 1] in "eE":
                    end += 1
                    continue
                if current in "eE":
                    end += 1
                    continue
                break
            tokens.append((raw_line[start:end], line_number))
            position = end
    return tokens


def _number_texts(text: str) -> list[str]:
    """Все числовые подстроки строки (текстом, без преобразования в число)."""
    return [token for token, _ in _scan_number_tokens(text)]


def _recording_tolerance(text: str, value: float) -> float:
    """Допуск записи числа в заголовке: половина младшего разряда."""
    if "e" in text.lower():
        return 1e-6 * abs(value) + 1e-12
    if "." not in text:
        return 0.5
    digits = len(text.split(".", 1)[1])
    return 0.5 * 10.0 ** (-digits)


def check_header_consistency(
    start_text: str, step_text: str, end_text: str, declared_points: int
) -> dict:
    """Согласованность «начало — конец — шаг — заявленное число точек».

    Значения в заголовке записаны с 3–5 знаками, поэтому сравнение ведётся с
    допуском, который учитывает точность записи: погрешность начала и конца
    плюс накопленная погрешность шага на всём интервале.
    """
    result = {
        "consistent": False,
        "expected_points": 0,
        "expected_points_raw": 0.0,
        "tolerance_points": 0.0,
        "tolerance_deg": 0.0,
        "last_point_deg": 0.0,
        "error": "",
        "warning": "",
    }
    try:
        start = float(start_text)
        step = float(step_text)
        end = float(end_text)
    except ValueError:
        result["error"] = (
            "параметры заголовка не разобраны как числа: "
            f"начало «{start_text}», шаг «{step_text}», конец «{end_text}»"
        )
        return result
    if step <= 0:
        result["error"] = f"шаг 2theta должен быть положительным, в заголовке {step:.6f}"
        return result
    tol_start = _recording_tolerance(start_text, start)
    tol_end = _recording_tolerance(end_text, end)
    tol_step = _recording_tolerance(step_text, step)
    intervals = max(declared_points - 1, 0)
    last = start + intervals * step
    expected_raw = (end - start) / step + 1.0
    expected = int(math.floor(expected_raw + 0.5))
    tolerance_deg = tol_start + tol_end + intervals * tol_step
    tolerance_points = 0.5 + tolerance_deg / step
    result["expected_points"] = expected
    result["expected_points_raw"] = expected_raw
    result["tolerance_points"] = tolerance_points
    result["tolerance_deg"] = tolerance_deg
    result["last_point_deg"] = last
    if abs(last - end) > tolerance_deg:
        result["error"] = (
            f"заголовок несогласован — диапазон {start:.6f}–{end:.6f} с шагом "
            f"{step:.6f} даёт {expected} точек (последняя точка {last:.6f}°, "
            f"допуск по точности записи ±{tolerance_deg:.6f}°), а заявлено "
            f"{declared_points}"
        )
        return result
    result["consistent"] = True
    if abs(expected_raw - declared_points) > 0.5:
        result["warning"] = (
            f"заголовок: диапазон {start:.6f}–{end:.6f} с шагом {step:.6f} даёт "
            f"{expected} точек, заявлено {declared_points} — расхождение в пределах "
            f"точности записи (допуск ±{tolerance_points:.6f} точек)"
        )
    return result


def _normalize_mdi_key(text: str) -> str:
    """Ключ заголовка .mdi в нормализованном виде."""
    cleaned = re.sub(r"[^0-9a-zA-Zа-яА-Я]+", " ", str(text).lower())
    return " ".join(cleaned.split())


def _parse_mdi_header(lines: list[str]) -> dict:
    """Разбор заголовка .mdi: диапазон, шаг, число точек, анод, монохроматор."""
    header: dict = {
        "lines": [],
        "two_theta_min_deg": None,
        "two_theta_max_deg": None,
        "step_deg": None,
        "n_points": None,
        "wavelength_A": None,
        "anode": None,
        "monochromator": None,
        "sample": None,
        # Тексты значений: по ним определяется точность записи, а по ней —
        # допуск при сверке заголовка.
        "two_theta_min_text": None,
        "two_theta_max_text": None,
        "two_theta_step_text": None,
    }
    for raw in lines:
        text = raw.strip()
        if not text:
            break
        header["lines"].append(raw)
        if ":" in text:
            key, _, value = text.partition(":")
        elif "=" in text:
            key, _, value = text.partition("=")
        else:
            parts = text.split(None, 1)
            key = parts[0] if parts else ""
            value = parts[1] if len(parts) > 1 else ""
        norm = _normalize_mdi_key(key)
        low_value = value.strip().lower()
        if norm in _MDI_RANGE_KEYS:
            numbers = re.findall(r"[-+]?\d+(?:\.\d+)?", value)
            if len(numbers) >= 2:
                header["two_theta_min_deg"] = float(numbers[0])
                header["two_theta_max_deg"] = float(numbers[1])
            texts = _number_texts(value)
            if len(texts) >= 2:
                header["two_theta_min_text"] = texts[0]
                header["two_theta_max_text"] = texts[1]
        elif norm in _MDI_STEP_KEYS:
            numbers = re.findall(r"[-+]?\d+(?:\.\d+)?", value)
            if numbers:
                header["step_deg"] = float(numbers[0])
            texts = _number_texts(value)
            if texts:
                header["two_theta_step_text"] = texts[0]
        elif norm in _MDI_POINTS_KEYS:
            numbers = re.findall(r"\d+", value)
            if numbers:
                header["n_points"] = int(numbers[0])
        elif norm in _MDI_WAVELENGTH_KEYS:
            numbers = re.findall(r"\d+(?:\.\d+)?", value)
            if numbers:
                header["wavelength_A"] = float(numbers[0])
        elif norm in _MDI_ANODE_KEYS:
            header["anode"] = value.strip() or None
            numbers = re.findall(r"\d+(?:\.\d+)?", value)
            symbol = _normalize_mdi_key(value).split(" ")[0] if value.strip() else ""
            if symbol in _MDI_ANODE_SYMBOLS and numbers:
                header["wavelength_A"] = float(numbers[0])
        elif norm in _MDI_MONO_KEYS:
            if low_value in ("on", "yes", "true", "1", "y", "t", "enabled"):
                header["monochromator"] = True
            elif low_value in ("off", "no", "false", "0", "n", "f", "disabled"):
                header["monochromator"] = False
        elif norm == "sample":
            header["sample"] = value.strip() or None
    # строка вида "cu 1.54184" без ключа
    if header["wavelength_A"] is None:
        for raw in header["lines"]:
            parts = raw.strip().split()
            if len(parts) >= 2 and _normalize_mdi_key(parts[0]) in _MDI_ANODE_SYMBOLS:
                try:
                    header["wavelength_A"] = float(parts[1])
                    header["anode"] = parts[0]
                except ValueError:
                    continue
                break
    return header




def _is_positional_param_line(line: str) -> bool:
    """Позиционная строка параметров .mdi.

    Пример: «005.000  0.0200  1 cu 1.54184 095.000     4501» — ровно один
    буквенный токен (символ анода) и не меньше пяти чисел.
    """
    tokens = line.split()
    if len(tokens) < 6:
        return False
    numbers = 0
    anodes = 0
    for token in tokens:
        try:
            float(token)
        except ValueError:
            if token.isalpha() and len(token) <= 4:
                anodes += 1
                continue
            return False
        numbers += 1
    return anodes == 1 and numbers >= 5


def _looks_like_positional_mdi(text: str) -> bool:
    """Есть ли в первых строках файла позиционная строка параметров."""
    for line in text.splitlines()[:40]:
        if _is_positional_param_line(line):
            return True
    return False


def _parse_positional_params(line: str) -> dict | None:
    """Параметры позиционной строки: начало и шаг до символа анода,
    длина волны, конец диапазона и число точек — после него.

    Тексты значений сохраняются: по ним определяется точность записи, а по
    ней — допуск при сверке заголовка.
    """
    before: list[str] = []
    after: list[str] = []
    anode = None
    seen = False
    for token in line.split():
        try:
            float(token)
        except ValueError:
            if token.isalpha() and len(token) <= 4 and not seen:
                anode = token.lower()
                seen = True
            continue
        (after if seen else before).append(token)
    if len(before) < 2 or len(after) < 3:
        return None
    return {
        "start": float(before[0]),
        "step": float(before[1]),
        "wavelength_A": float(after[0]),
        "end": float(after[1]),
        "n_points": int(round(float(after[2]))),
        "anode": anode,
        "start_text": before[0],
        "step_text": before[1],
        "end_text": after[1],
    }


def _positional_header(text: str) -> dict | None:
    """Заголовок позиционного .mdi в том же виде, что и _parse_mdi_header."""
    lines = text.splitlines()
    index = None
    for position, line in enumerate(lines):
        if _is_positional_param_line(line):
            index = position
            break
    if index is None:
        return None
    params = _parse_positional_params(lines[index])
    if params is None:
        return None
    header = {
        "lines": [line.strip() for line in lines[: index + 1] if line.strip()],
        "two_theta_min_deg": params["start"],
        "two_theta_max_deg": params["end"],
        "step_deg": params["step"],
        "n_points": params["n_points"],
        "wavelength_A": params["wavelength_A"],
        "anode": params["anode"],
        "monochromator": None,
        "sample": None,
    }
    for line in lines[:index]:
        low = line.lower()
        if "monochromator" in low:
            if re.search(r"monochromator\s*:?\s*on", low):
                header["monochromator"] = True
            elif re.search(r"monochromator\s*:?\s*off", low):
                header["monochromator"] = False
    return header


def read_mdi_header(path: Path) -> dict:
    """Заголовок файла .mdi: длина волны, монохроматор, диапазон 2θ.

    Нужна окну, чтобы показать λ из файла и предупредить, что признак
    «Monochromator: ON» не означает единственную линию в спектре.
    """
    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError as error:
        raise ProfileError(f"{path.name}: не удалось прочитать заголовок ({error})") from error
    positional = _positional_header(text)
    if positional is not None:
        return positional
    header_lines: list[str] = []
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped:
            break
        if re.match(r"^[-+]?\d", stripped):
            break
        header_lines.append(stripped)
    return _parse_mdi_header(header_lines)


def _read_mdi_positional_profile(path: Path, text: str) -> dict:
    """Профиль позиционного .mdi: числовой поток до заявленного числа точек.

    В одной строке тела может быть несколько интенсивностей; переносы строк на
    разбор не влияют. Сначала читаются заявленные точки, потом хвост файла.
    """
    lines = text.splitlines()
    index = None
    for position, line in enumerate(lines):
        if _is_positional_param_line(line):
            index = position
            break
    if index is None:
        raise ProfileError(f"{path.name}: в файле не найдена позиционная строка параметров .mdi")
    params = _parse_positional_params(lines[index])
    if params is None:
        raise ProfileError(f"{path.name}: позиционная строка параметров разобрана не полностью")
    start = params["start"]
    step = params["step"]
    declared = params["n_points"]
    if step <= 0:
        raise ProfileError(f"{path.name}: шаг 2θ должен быть положительным")

    # Согласованность заголовка: начало, конец, шаг и заявленное число точек.
    consistency = check_header_consistency(
        params["start_text"], params["step_text"], params["end_text"], declared
    )
    if not consistency["consistent"]:
        raise ProfileError(f"{path.name}: {consistency['error']}")

    tokens = _scan_number_tokens("\n".join(lines[index + 1:]))

    # Маркер хвоста («-1 0 0») внутри заявленных данных: файл обрезан.
    for position, (token, line_number) in enumerate(tokens[:declared]):
        try:
            value = float(token)
        except ValueError:
            continue
        if abs(value + 1.0) > 1e-9:
            continue
        raise ProfileError(
            f"{path.name}: маркер хвоста «-1 0 0» встречен на значении №{position + 1} "
            f"(строка {index + 2 + line_number}) — в заголовке заявлено {declared} точек, "
            f"а в теле только {position} интенсивностей: файл обрезан или повреждён"
        )

    # Значения профиля: первые declared токенов.
    values: list[float] = []
    for position, (token, _line_number) in enumerate(tokens[:declared]):
        try:
            values.append(float(token))
        except ValueError:
            raise ProfileError(
                f"{path.name}: значение №{position + 1} «{token}» не удалось прочитать "
                "как число (возможно, поля слиплись без разделителя)") from None

    # Значений меньше, чем заявлено: файл обрезан.
    if len(tokens) < declared:
        raise ProfileError(
            f"{path.name}: в файле {len(tokens)} значений, а в заголовке заявлено "
            f"{declared} точек — файл обрезан или повреждён")

    # Хвост: после заявленных точек должен стоять маркер «-1 0 0».
    tail_tokens: list[str] = []
    extra = tokens[declared:]
    if extra:
        try:
            tail_values = [float(token) for token, _ in extra]
        except ValueError:
            raise ProfileError(
                f"{path.name}: значение после последней точки «{extra[0][0]}» не удалось "
                "прочитать как число (возможно, поля слиплись без разделителя)") from None
        marker = (
            len(tail_values) == 3
            and abs(tail_values[0] + 1.0) <= 1e-9
            and abs(tail_values[1]) <= 1e-9
            and abs(tail_values[2]) <= 1e-9
        )
        short_marker = len(tail_values) == 1 and abs(tail_values[0] + 1.0) <= 1e-9
        if not (marker or short_marker):
            raise ProfileError(
                f"{path.name}: противоречивое число измерений: в файле {len(tokens)} "
                f"значений, а в заголовке заявлено {declared} точек — после последней "
                f"точки найдено {len(extra)} значений, не являющихся маркером хвоста "
                "«-1 0 0»")
        tail_tokens = [token for token, _ in extra]

    x = start + step * np.arange(declared, dtype=float)
    y = np.array(values, dtype=float)
    header = _positional_header(text) or {}
    meta = {
        "source_file": str(path),
        "format": "mdi",
        "n_rows": int(declared),
        "has_sigma": False,
        "tail_present": bool(tail_tokens),
        "tail_raw": " ".join(tail_tokens),
        "wavelength_A": params["wavelength_A"],
        "monochromator": header.get("monochromator"),
        "anode": params["anode"],
        "sample": None,
        "header_lines": header.get("lines", []),
        "header_warnings": [consistency["warning"]] if consistency["warning"] else [],
    }
    return {"x": x, "y": y, "sigma": None, "has_sigma": False, "meta": meta}


def read_mdi_profile(path: Path) -> dict:
    """Читает профиль STOE .mdi: ось 2θ восстанавливается из заголовка."""
    path = Path(path)
    try:
        content = path.read_text(encoding="utf-8", errors="replace")
    except OSError as error:
        raise ProfileError(f"{path.name}: не удалось прочитать данные ({error})") from error
    if _looks_like_positional_mdi(content):
        return _read_mdi_positional_profile(path, content)
    header = read_mdi_header(path)
    intensities: list[float] = []
    tail_found = False
    for line in content.splitlines():
        text = line.strip()
        if not text:
            continue
        parts = text.replace(",", " ").split()
        numbers = []
        for part in parts:
            try:
                numbers.append(float(part))
            except ValueError:
                numbers = []
                break
        if not numbers:
            continue
        if len(numbers) >= 3 and tuple(numbers[:3]) == _MDI_TAIL:
            tail_found = True
            break
        intensities.append(numbers[0])

    start = header["two_theta_min_deg"]
    step = header["step_deg"]
    end = header["two_theta_max_deg"]
    count = header["n_points"]
    if start is None or step is None or step <= 0:
        raise ProfileError(
            f"{path.name}: в заголовке нет диапазона и шага 2θ — профиль не восстановить")
    if count is None:
        count = len(intensities)
    if len(intensities) < count:
        raise ProfileError(
            f"{path.name}: в теле {len(intensities)} интенсивностей, а в заголовке "
            f"заявлено {count} точек — данных недостаточно")
    if count < 2:
        raise ProfileError(f"{path.name}: в файле меньше двух точек профиля")
    # Согласованность заголовка: начало, конец, шаг и заявленное число точек.
    if end is not None:
        consistency = check_header_consistency(
            header.get("two_theta_min_text") or f"{start:.6f}",
            header.get("two_theta_step_text") or f"{step:.6f}",
            header.get("two_theta_max_text") or f"{end:.6f}",
            count,
        )
        if not consistency["consistent"]:
            raise ProfileError(f"{path.name}: {consistency['error']}")
    x = start + step * np.arange(count, dtype=float)
    y = np.array(intensities[:count], dtype=float)
    meta = {
        "source_file": str(path),
        "format": "mdi",
        "n_rows": int(count),
        "has_sigma": False,
        "tail_present": tail_found,
        "wavelength_A": header["wavelength_A"],
        "monochromator": header["monochromator"],
        "anode": header["anode"],
        "sample": header["sample"],
        "header_lines": list(header["lines"]),
    }
    return {
        "x": x,
        "y": y,
        "sigma": None,
        "has_sigma": False,
        "meta": meta,
    }


def read_profile(path: Path) -> dict:
    """Читает профиль любого поддерживаемого формата."""
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix in XRDML_SUFFIXES:
        data = read_xrdml_profile(path)
    elif suffix in MDI_SUFFIXES:
        data = read_mdi_profile(path)
    elif suffix in DATA_SUFFIXES:
        data = read_text_profile(path)
    else:
        raise ProfileError(
            f"{path.name}: неподдерживаемое расширение '{suffix}' "
            f"(поддерживаются {', '.join(sorted(DATA_SUFFIXES | MDI_SUFFIXES))} "
            "и адаптер XRDML)"
        )
    validate_profile(data, path)
    return data


def validate_profile(data: dict, path: Path | None = None) -> None:
    """Проверки: конечность значений, монотонность углов, повторы, объём данных."""
    name = Path(path).name if path else "профиль"
    x = np.asarray(data["x"], dtype=float)
    y = np.asarray(data["y"], dtype=float)
    if x.size != y.size:
        raise ProfileError(f"{name}: разные длины массивов углов и интенсивностей")
    if not np.all(np.isfinite(x)):
        raise ProfileError(f"{name}: в столбце 2θ есть нечисловые (NaN/Inf) значения")
    if not np.all(np.isfinite(y)):
        bad = int(np.sum(~np.isfinite(y)))
        raise ProfileError(
            f"{name}: в столбце интенсивности {bad} нечисловых (NaN/Inf) значений"
        )
    if x.size < 10:
        raise ProfileError(f"{name}: всего {x.size} точек — данных недостаточно")
    diffs = np.diff(x)
    if np.any(diffs <= 0):
        n_bad = int(np.sum(diffs <= 0))
        raise ProfileError(
            f"{name}: углы должны строго возрастать (найдено {n_bad} неупорядоченных "
            f"или повторяющихся интервалов)"
        )
    sigma = data.get("sigma")
    if sigma is not None:
        sigma = np.asarray(sigma, dtype=float)
        if not np.all(np.isfinite(sigma)):
            raise ProfileError(f"{name}: в столбце σ есть нечисловые значения")
        if np.any(sigma <= 0):
            raise ProfileError(f"{name}: в столбце σ есть неположительные значения")


def crop_profile(
    x: np.ndarray,
    y: np.ndarray,
    sigma: np.ndarray | None,
    two_theta_min: float,
    two_theta_max: float,
    min_points: int = 50,
) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Обрезка по диапазону 2θ с проверкой достаточности точек."""
    mask = (x >= two_theta_min) & (x <= two_theta_max)
    n = int(np.sum(mask))
    if n < min_points:
        raise ProfileError(
            f"после обрезки по 2θ ∈ [{two_theta_min:g}, {two_theta_max:g}]° осталось "
            f"{n} точек (минимум {min_points})"
        )
    xs = x[mask]
    ys = y[mask]
    ss = sigma[mask] if sigma is not None else None
    return xs, ys, ss


def write_profile_csv(
    path: Path,
    x: np.ndarray,
    y: np.ndarray,
    sigma: np.ndarray | None = None,
    extra_columns: dict | None = None,
) -> Path:
    """Пишет профиль в CSV с явными именами колонок и единицами."""
    columns = ["two_theta_deg", "intensity_raw"]
    rows = []
    extra_columns = extra_columns or {}
    for i in range(len(x)):
        row = {
            "two_theta_deg": float(x[i]),
            "intensity_raw": float(y[i]),
        }
        for key, values in extra_columns.items():
            row[key] = float(values[i])
        if sigma is not None:
            row["intensity_sigma"] = float(sigma[i])
        rows.append(row)
    if sigma is not None:
        columns.append("intensity_sigma")
    columns.extend(extra_columns.keys())
    return write_csv(path, columns, rows)


def grid_is_uniform(x: np.ndarray, tol: float = 1e-6) -> bool:
    """Равномерность шага сетки (нужна для БПФ и Savitzky–Golay)."""
    if x.size < 3:
        return True
    diffs = np.diff(x)
    step = float(np.mean(diffs))
    if step <= 0:
        return False
    return bool(np.all(np.abs(diffs - step) <= tol * max(1.0, abs(step))))


def describe_grid(x: np.ndarray) -> dict:
    """Краткое описание сетки (для метаданных и предупреждений)."""
    diffs = np.diff(x)
    return {
        "n_points": int(x.size),
        "two_theta_min_deg": float(x[0]),
        "two_theta_max_deg": float(x[-1]),
        "step_min_deg": float(np.min(diffs)),
        "step_max_deg": float(np.max(diffs)),
        "step_mean_deg": float(np.mean(diffs)),
        "uniform": grid_is_uniform(x),
    }


def discover_data_files(directory: Path, recursive: bool = True) -> list[Path]:
    """Ищет файлы с данными в каталоге."""
    directory = Path(directory)
    files: list[Path] = []
    pattern = "**/*" if recursive else "*"
    for path in sorted(directory.glob(pattern)):
        if path.is_file() and path.suffix.lower() in DATA_SUFFIXES | XRDML_SUFFIXES:
            files.append(path)
    return files


def write_peak_table(path: Path, peaks: Sequence[dict], fieldnames: Sequence[str]) -> Path:
    return write_csv(path, fieldnames, list(peaks))
