"""Эталонный читатель файлов STOE .mdi — опорная реализация для порта на C++.

Формат .mdi (текстовый, ASCII) в том виде, как он описан в задании
на эталон (полная спецификация — legacy_mdi/mdi_format.md):

    File format: STOE .mdi          <- строки заголовка "ключ: значение"
    Version: 1.0
    Sample: SrW N5
    Two theta range: 5.000 95.000 deg
    Two theta step: 0.020 deg
    Number of points: 4501
    Anode: cu 1.54184
    Monochromator: ON
    <интенсивность>                  <- тело: только интенсивности
    ...
    -1 0 0                           <- хвост файла (данными не считается)

Что формат НЕ содержит (в коде это None, а не догадки):
    * sigma (погрешности интенсивностей) — отдельного столбца нет;
    * веса точек — отдельного столбца нет;
    * маску/исключённые точки — в теле только числа, признака нет.

Особенности, важные для C++-порта:
    * угловая ось 2theta восстанавливается из заголовка: start + i * step;
    * длина волны берётся из заголовка ("cu 1.54184" -> 1.54184 A);
      если в заголовке lambda нет — wavelength_A остаётся None;
    * "Monochromator: ON" — отдельный булев признак. Он НЕ означает,
      что в спектре единственная линия: состав спектра из файла не следует.

Заголовок целиком (состав ключей и их порядок) — реконструкция по
спецификации задания, а не по реальному файлу: реального .mdi в системе нет.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

import numpy as np

# --- константы формата --------------------------------------------------------

FORMAT_NAME = "STOE .mdi"

#: маркер хвоста файла: "-1 0 0"
TAIL_MARKER_TEXT = "-1 0 0"
TAIL_MARKER_VALUES = (-1.0, 0.0, 0.0)

#: признак "значение длины волны получено из заголовка файла"
WAVELENGTH_SOURCE_HEADER = "header"

#: разделители между ключом и значением в строке заголовка
KEY_SEPARATORS = (":", "=")

NUMBER_RE = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")

# --- таблицы распознаваемых ключей заголовка ---------------------------------
# Ключи нормализуются: нижний регистр, не-буквы заменяются пробелами,
# пробелы схлопываются. "Two theta range" -> "two theta range".

RANGE_KEYS = frozenset({
    "two theta range", "2theta range", "twotheta range", "2th range",
    "two theta limits", "theta range", "scan range", "range",
    "two theta", "2theta",
})

START_KEYS = frozenset({
    "two theta start", "2theta start", "twotheta start", "two theta start angle",
    "2th start", "theta start", "scan start", "start angle", "start", "from",
})

END_KEYS = frozenset({
    "two theta end", "2theta end", "twotheta end", "two theta end angle",
    "2th end", "theta end", "scan end", "end angle", "end", "stop angle", "stop", "to",
})

STEP_KEYS = frozenset({
    "two theta step", "2theta step", "twotheta step", "two theta step size",
    "2th step", "theta step", "scan step", "step size", "step", "increment", "delta",
})

POINTS_KEYS = frozenset({
    "number of points", "number of data points", "n points", "npoints", "points",
    "data points", "scan points", "number of scan points", "number of values",
    "count", "n",
})

ANODE_KEYS = frozenset({
    "anode", "anode material", "x ray anode", "source", "x ray source", "xray source",
    "tube", "tube anode", "radiation source", "radiation", "target", "target material",
})

WAVELENGTH_KEYS = frozenset({
    "wavelength", "wave length", "lambda", "k alpha", "kalpha", "k alpha 1", "kalpha1",
    "characteristic wavelength", "x ray wavelength", "xray wavelength",
    "wavelength a", "wavelength angstrom", "lambda a", "lambda angstrom",
})

MONO_KEYS = frozenset({
    "monochromator", "mono", "monochromator status", "monochromator state",
})

FORMAT_KEYS = frozenset({"file format", "format", "format type", "file type"})
VERSION_KEYS = frozenset({"version", "file version", "format version"})
SAMPLE_KEYS = frozenset({
    "sample", "sample name", "sample id", "specimen", "specimen name", "title",
})

#: символы анодов, для которых строка вида "cu 1.54184" читается без ключа
ANODE_SYMBOLS = frozenset({
    "cu", "co", "cr", "fe", "ni", "mo", "ag", "au", "pt", "se", "sr", "pd", "rh",
    "ge", "ti", "zn", "mn", "la", "ce", "sm", "gd", "na", "li", "mg", "al", "si", "cl",
})

#: значения, читаемые как "включено/выключено"
TRUE_TOKENS = frozenset({"on", "yes", "true", "1", "enabled", "y", "t"})
FALSE_TOKENS = frozenset({"off", "no", "false", "0", "disabled", "n", "f"})


class MdiError(ValueError):
    """Ошибка чтения .mdi. Сообщение всегда содержит причину."""


@dataclass
class MdiProfile:
    """Профиль, прочитанный из файла .mdi.

    Поля, которых в формате нет, остаются None: пустых догадок нет.
    """

    two_theta_deg: np.ndarray
    intensity: np.ndarray
    wavelength_A: float | None = None
    wavelength_source: str | None = None
    anode: str | None = None
    monochromator: bool | None = None
    header: list[str] = field(default_factory=list)
    header_fields: dict[str, str] = field(default_factory=dict)
    unrecognized_header_lines: list[str] = field(default_factory=list)
    tail: list[str] = field(default_factory=list)
    n_points: int = 0
    declared_n_points: int | None = None
    two_theta_start_deg: float | None = None
    two_theta_end_deg: float | None = None
    step_deg: float | None = None
    sigma: None = None
    weights: None = None
    file_format: str | None = None
    version: str | None = None
    sample_name: str | None = None
    warnings: list[str] = field(default_factory=list)
    source_path: str | None = None

    def summary(self) -> dict:
        """Краткая сводка с русскими именами полей (для отчётов)."""
        return {
            "файл": self.source_path,
            "формат": FORMAT_NAME,
            "точек_данных": self.n_points,
            "заявлено_точек_в_заголовке": self.declared_n_points,
            "двухтета_начало_град": self.two_theta_start_deg,
            "двухтета_конец_град": self.two_theta_end_deg,
            "шаг_град": self.step_deg,
            "длина_волны_А": self.wavelength_A,
            "источник_длины_волны": self.wavelength_source,
            "анод": self.anode,
            "монохроматор": self.monochromator,
            "sigma": self.sigma,
            "веса": self.weights,
            "строк_хвоста": len(self.tail),
            "нераспознанных_строк_заголовка": list(self.unrecognized_header_lines),
            "предупреждения": list(self.warnings),
        }


# --- вспомогательные функции ---------------------------------------------------

def _normalize_key(key: str) -> str:
    """Приводит ключ заголовка к каноническому виду."""
    return " ".join(re.sub(r"[^0-9a-z]+", " ", key.lower()).split())


def _numbers(text: str) -> list[float]:
    """Все числа в строке (десятичная точка, без знака разделителя)."""
    out: list[float] = []
    for token in NUMBER_RE.findall(text):
        try:
            out.append(float(token))
        except ValueError:
            continue
    return out



def _scan_number_tokens(text: str) -> list[tuple[str, int]]:
    """Числовые токены потока значений: (текст токена, номер строки с нуля).

    Токен — максимальная последовательность символов «цифра, точка, знак, e/E»,
    начинающаяся с цифры, точки или знака (за знаком — цифра или точка). Служебный
    текст числом не считается. Слипшиеся поля без разделителя («178.192.»)
    остаются одним токеном и не читаются как число — как и в ядре.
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


def _split_key_value(line: str) -> tuple[str, str]:
    """Делит строку заголовка на ключ и значение ("k: v", "k = v", "k v")."""
    for sep in KEY_SEPARATORS:
        if sep in line:
            key, _, value = line.partition(sep)
            return key.strip(), value.strip()
    parts = line.split(None, 1)
    if not parts:
        return "", ""
    if len(parts) == 1:
        return parts[0].strip(), ""
    return parts[0].strip(), parts[1].strip()


def _is_tail_marker(tokens: list[str]) -> bool:
    """True, если строка — маркер хвоста файла ("-1 0 0")."""
    if len(tokens) != 3:
        return False
    try:
        values = [float(token) for token in tokens]
    except ValueError:
        return False
    return all(abs(value - target) <= 1e-12 for value, target in zip(values, TAIL_MARKER_VALUES))


def _is_data_row(line: str) -> bool:
    """True, если строка тела — ровно одно числовое значение."""
    tokens = line.split()
    if len(tokens) != 1:
        return False
    try:
        float(tokens[0])
    except ValueError:
        return False
    return True


def _close(first: float, second: float, tol: float = 1e-9) -> bool:
    """Сравнение чисел с относительной допуском."""
    return abs(first - second) <= tol * max(1.0, abs(first), abs(second))


def _assign(current, new_value, label: str, warnings: list[str]):
    """Присваивает значение, предупреждая о расхождении повторных ключей."""
    if current is None:
        return new_value
    if isinstance(current, float) and isinstance(new_value, float):
        if _close(current, new_value):
            return current
        warnings.append(
            f"заголовок: значения «{label}» расходятся ({current:g} и {new_value:g}) — "
            f"принято первое ({current:g})"
        )
        return current
    if current != new_value:
        warnings.append(
            f"заголовок: значения «{label}» расходятся ({current!r} и {new_value!r}) — "
            f"принято первое ({current!r})"
        )
    return current


# --- чтение файла -------------------------------------------------------------

def read_mdi(path) -> MdiProfile:
    """Читает файл .mdi и возвращает профиль.

    Ошибки чтения и разбора поднимаются как MdiError с указанием причины.
    """
    path = Path(path)
    try:
        raw = path.read_bytes()
    except OSError as exc:
        raise MdiError(f"{path.name}: не удалось прочитать файл ({exc})") from exc

    extra: list[str] = []
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        text = raw.decode("latin-1")
        extra.append(
            f"{path.name}: файл не в UTF-8, прочитан как latin-1 — возможны искажения символов"
        )
    if text.startswith(chr(0xFEFF)):
        text = text[1:]
    return parse_mdi(text, source_path=str(path), extra_warnings=extra)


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


def _parse_positional_mdi(
    text: str, name: str, warnings: list[str], source_path: str | None
) -> MdiProfile:
    """Разбирает .mdi с позиционным заголовком.

    Строка параметров, затем числовой поток до заявленного числа точек;
    в одной строке тела может быть несколько интенсивностей, хвост файла —
    токены после последней точки.
    """
    lines = text.splitlines()
    index = None
    for position, line in enumerate(lines):
        if _is_positional_param_line(line):
            index = position
            break
    if index is None:
        raise MdiError(f"{name}: в файле не найдена позиционная строка параметров .mdi")
    # Тексты значений сохраняются: по ним определяется точность записи,
    # а по ней — допуск при сверке заголовка.
    before: list[str] = []
    after: list[str] = []
    anode: str | None = None
    seen = False
    for token in lines[index].split():
        try:
            float(token)
        except ValueError:
            if token.isalpha() and len(token) <= 4 and not seen:
                anode = token.lower()
                seen = True
            continue
        (after if seen else before).append(token)
    if len(before) < 2 or len(after) < 3:
        raise MdiError(
            f"{name}: позиционная строка параметров разобрана не полностью: "
            f"{lines[index]!r}"
        )
    start_text, step_text = before[0], before[1]
    wavelength_text, end_text, declared_text = after[0], after[1], after[2]
    start = float(start_text)
    step = float(step_text)
    wavelength = float(wavelength_text)
    end = float(end_text)
    declared_raw = float(declared_text)
    if step <= 0:
        raise MdiError(
            f"{name}: шаг 2theta должен быть положительным, в строке параметров {step:g}"
        )
    if abs(declared_raw - round(declared_raw)) > 1e-9:
        raise MdiError(f"{name}: заявленное число точек не целое ({declared_raw:g})")
    declared = int(round(declared_raw))

    # Согласованность заголовка: начало, конец, шаг и заявленное число точек.
    consistency = check_header_consistency(start_text, step_text, end_text, declared)
    if not consistency["consistent"]:
        raise MdiError(f"{name}: {consistency['error']}")
    if consistency["warning"]:
        warnings.append(consistency["warning"])

    # Тело: числовой поток. Сначала заявленные значения, потом хвост.
    tokens = _scan_number_tokens("\n".join(lines[index + 1:]))

    # Маркер хвоста («-1 0 0») внутри заявленных данных: файл обрезан.
    for position, (token, line_number) in enumerate(tokens[:declared]):
        try:
            value = float(token)
        except ValueError:
            continue
        if abs(value + 1.0) > 1e-9:
            continue
        raise MdiError(
            f"{name}: маркер хвоста «-1 0 0» встречен на значении №{position + 1} "
            f"(строка {index + 2 + line_number}) — в заголовке заявлено {declared} точек, "
            f"а в теле только {position} интенсивностей: файл обрезан или повреждён"
        )

    # Значения профиля: первые declared токенов.
    values: list[float] = []
    for position, (token, _line_number) in enumerate(tokens[:declared]):
        try:
            values.append(float(token))
        except ValueError:
            raise MdiError(
                f"{name}: значение №{position + 1} «{token}» не удалось прочитать как "
                "число (возможно, поля слиплись без разделителя)"
            ) from None

    # Значений меньше, чем заявлено: файл обрезан.
    if len(tokens) < declared:
        raise MdiError(
            f"{name}: в файле {len(tokens)} значений, а в заголовке заявлено "
            f"{declared} точек — файл обрезан или повреждён"
        )

    # Хвост: после заявленных точек должен стоять маркер «-1 0 0».
    tail_tokens: list[str] = []
    extra = tokens[declared:]
    if extra:
        try:
            tail_values = [float(token) for token, _ in extra]
        except ValueError:
            raise MdiError(
                f"{name}: значение после последней точки «{extra[0][0]}» не удалось "
                "прочитать как число (возможно, поля слиплись без разделителя)"
            ) from None
        marker = (
            len(tail_values) == 3
            and abs(tail_values[0] + 1.0) <= 1e-9
            and abs(tail_values[1]) <= 1e-9
            and abs(tail_values[2]) <= 1e-9
        )
        short_marker = len(tail_values) == 1 and abs(tail_values[0] + 1.0) <= 1e-9
        if not (marker or short_marker):
            raise MdiError(
                f"{name}: противоречивое число измерений: в файле {len(tokens)} значений, "
                f"а в заголовке заявлено {declared} точек — после последней точки "
                f"найдено {len(extra)} значений, не являющихся маркером хвоста «-1 0 0»"
            )
        tail_tokens = [token for token, _ in extra]
        if short_marker:
            warnings.append(
                "маркер хвоста записан без заполнителей («-1» вместо «-1 0 0»)"
            )

    two_theta = start + step * np.arange(declared, dtype=float)
    header = [line.rstrip() for line in lines[: index + 1] if line.strip()]
    monochromator: bool | None = None
    for line in lines[:index]:
        low = line.lower()
        if "monochromator" in low:
            if re.search(r"monochromator\s*:?\s*on", low):
                monochromator = True
            elif re.search(r"monochromator\s*:?\s*off", low):
                monochromator = False
    if monochromator:
        warnings.append(
            "Monochromator: ON — признак монохроматора включён; он НЕ означает, "
            "что в спектре единственная линия: состав спектра из файла не следует"
        )
    fields = {
        "two_theta_start": f"{start:.6f}",
        "two_theta_step": f"{step:.6f}",
        "two_theta_end": f"{end:.6f}",
        "n_points": str(declared),
        "wavelength": f"{wavelength:.6f}",
    }
    if anode:
        fields["anode"] = anode
    return MdiProfile(
        two_theta_deg=two_theta,
        intensity=np.array(values, dtype=float),
        wavelength_A=wavelength,
        wavelength_source=WAVELENGTH_SOURCE_HEADER,
        anode=anode,
        monochromator=monochromator,
        header=header,
        header_fields=fields,
        tail=[" ".join(tail_tokens)] if tail_tokens else [],
        n_points=declared,
        declared_n_points=declared,
        two_theta_start_deg=start,
        two_theta_end_deg=end,
        step_deg=step,
        warnings=warnings,
        source_path=source_path,
    )
    header = [line.rstrip() for line in lines[: index + 1] if line.strip()]
    monochromator: bool | None = None
    for line in lines[:index]:
        low = line.lower()
        if "monochromator" in low:
            if re.search(r"monochromator\s*:?\s*on", low):
                monochromator = True
            elif re.search(r"monochromator\s*:?\s*off", low):
                monochromator = False
    if monochromator:
        warnings.append(
            "Monochromator: ON — признак монохроматора включён; он НЕ означает, "
            "что в спектре единственная линия: состав спектра из файла не следует"
        )
    fields = {
        "two_theta_start": lines[index].strip(),
        "n_points": str(declared),
    }
    if anode:
        fields["anode"] = anode
    return MdiProfile(
        two_theta_deg=two_theta,
        intensity=np.array(values, dtype=float),
        wavelength_A=wavelength,
        wavelength_source=WAVELENGTH_SOURCE_HEADER,
        anode=anode,
        monochromator=monochromator,
        header=header,
        header_fields=fields,
        tail=[" ".join(tail_tokens)] if tail_tokens else [],
        n_points=declared,
        declared_n_points=declared,
        two_theta_start_deg=start,
        two_theta_end_deg=end,
        step_deg=step,
        warnings=warnings,
        source_path=source_path,
    )


def parse_mdi(
    text: str,
    source_path: str | None = None,
    extra_warnings: Sequence[str] = (),
) -> MdiProfile:
    """Разбирает текст .mdi и возвращает профиль.

    Порядок разбора (зафиксирован, чтобы C++-порт повторял поведение):

    1. файл делится на заголовок и тело: тело начинается с первой строки,
       состоящей ровно из одного числового значения;
    2. строки заголовка разбираются как "ключ: значение" (допускаются
       "ключ = значение" и "ключ значение");
    3. тело читается как последовательность интенсивностей; строка
       "-1 0 0" и всё, что за ней, — хвост файла;
    4. ось 2theta восстанавливается как start + i * step.
    """
    name = Path(source_path).name if source_path else "mdi"
    warnings: list[str] = list(extra_warnings)

    # Позиционный вариант: строка параметров и несколько значений в строке тела.
    if any(_is_positional_param_line(line) for line in text.splitlines()[:40]):
        return _parse_positional_mdi(text, name, warnings, source_path)

    header_lines: list[str] = []
    body_lines: list[tuple[int, str]] = []
    in_body = False
    for lineno, raw_line in enumerate(text.splitlines(), start=1):
        line = raw_line.strip()
        if in_body:
            if line:
                body_lines.append((lineno, line))
            continue
        if not line:
            continue
        if _is_data_row(line):
            in_body = True
            body_lines.append((lineno, line))
            continue
        header_lines.append(raw_line.rstrip())

    # --- тело -----------------------------------------------------------------
    values: list[float] = []
    tail_lines: list[str] = []
    tail_started_at: int | None = None
    for lineno, line in body_lines:
        if tail_lines:
            tail_lines.append(line)
            continue
        tokens = line.split()
        if _is_tail_marker(tokens):
            tail_lines.append(line)
            tail_started_at = lineno
            continue
        if len(tokens) != 1:
            raise MdiError(
                f"{name}: строка {lineno}: в теле ожидается одна интенсивность, "
                f"найдено {len(tokens)} значений ({line!r})"
            )
        try:
            value = float(tokens[0])
        except ValueError:
            raise MdiError(
                f"{name}: строка {lineno}: «{tokens[0]}» — не удалось прочитать "
                f"интенсивность (ожидается число)"
            ) from None
        if not math.isfinite(value):
            raise MdiError(
                f"{name}: строка {lineno}: интенсивность {tokens[0]} не является конечным числом"
            )
        values.append(value)

    if not values:
        raise MdiError(
            f"{name}: в теле файла не найдено ни одной интенсивности "
            f"(возможно, файл повреждён или это не .mdi)"
        )

    # --- заголовок ------------------------------------------------------------
    recognized: dict[str, str] = {}
    unrecognized: list[str] = []
    start = end = step = None
    # Тексты значений: по ним определяется точность записи, а по ней — допуск
    # при сверке заголовка.
    start_text = end_text = step_text = ""
    declared_points: int | None = None
    anode: str | None = None
    wavelength: float | None = None
    wavelength_source: str | None = None
    monochromator: bool | None = None
    file_format: str | None = None
    version: str | None = None
    sample_name: str | None = None

    for raw_line in header_lines:
        line = raw_line.strip()
        if not line:
            continue
        key_text, value_text = _split_key_value(line)
        key = _normalize_key(key_text)

        if not key:
            unrecognized.append(line)
            continue

        # строка вида "cu 1.54184" без ключа: символ анода + длина волны
        if key in ANODE_SYMBOLS and _numbers(value_text):
            found = _numbers(value_text)[0]
            anode = _assign(anode, key, "анод", warnings)
            wavelength = _assign(wavelength, found, "длина волны", warnings)
            wavelength_source = WAVELENGTH_SOURCE_HEADER
            recognized["anode"] = line
            continue

        if key in RANGE_KEYS:
            found = _numbers(value_text)
            texts = _number_texts(value_text)
            if len(found) < 2:
                warnings.append(
                    f"заголовок: «{line}» — в диапазоне 2theta ожидаются два числа "
                    f"(начало и конец), ключ не использован"
                )
                unrecognized.append(line)
                continue
            start = _assign(start, found[0], "начало диапазона 2theta", warnings)
            end = _assign(end, found[1], "конец диапазона 2theta", warnings)
            if len(texts) >= 2:
                start_text = texts[0]
                end_text = texts[1]
            recognized["two_theta_range"] = line
        elif key in START_KEYS:
            found = _numbers(value_text)
            texts = _number_texts(value_text)
            if not found:
                warnings.append(f"заголовок: «{line}» — в значении нет числа, ключ не использован")
                unrecognized.append(line)
                continue
            start = _assign(start, found[0], "начало диапазона 2theta", warnings)
            if texts:
                start_text = texts[0]
            recognized["two_theta_start"] = line
        elif key in END_KEYS:
            found = _numbers(value_text)
            texts = _number_texts(value_text)
            if not found:
                warnings.append(f"заголовок: «{line}» — в значении нет числа, ключ не использован")
                unrecognized.append(line)
                continue
            end = _assign(end, found[0], "конец диапазона 2theta", warnings)
            if texts:
                end_text = texts[0]
            recognized["two_theta_end"] = line
        elif key in STEP_KEYS:
            found = _numbers(value_text)
            texts = _number_texts(value_text)
            if not found:
                warnings.append(f"заголовок: «{line}» — в значении нет числа, ключ не использован")
                unrecognized.append(line)
                continue
            if found[0] <= 0:
                raise MdiError(f"{name}: шаг 2theta должен быть положительным, в заголовке {found[0]:g}")
            step = _assign(step, found[0], "шаг 2theta", warnings)
            if texts:
                step_text = texts[0]
            recognized["two_theta_step"] = line
        elif key in POINTS_KEYS:
            found = _numbers(value_text)
            if not found:
                warnings.append(f"заголовок: «{line}» — в значении нет числа, ключ не использован")
                unrecognized.append(line)
                continue
            if abs(found[0] - round(found[0])) > 1e-9:
                raise MdiError(
                    f"{name}: заявленное число точек в заголовке не целое ({found[0]:g})"
                )
            points = int(round(found[0]))
            if declared_points is None:
                declared_points = points
            elif declared_points != points:
                warnings.append(
                    f"заголовок: значения «число точек» расходятся ({declared_points} и "
                    f"{points}) — принято первое ({declared_points})"
                )
            recognized["n_points"] = line
        elif key in ANODE_KEYS:
            symbol = None
            for token in value_text.split():
                if token.lower().replace("-", "").isalpha():
                    symbol = token.lower()
                    break
            found = _numbers(value_text)
            if symbol:
                anode = _assign(anode, symbol, "анод", warnings)
            if found:
                wavelength = _assign(wavelength, found[0], "длина волны", warnings)
                wavelength_source = WAVELENGTH_SOURCE_HEADER
            recognized["anode"] = line
        elif key in WAVELENGTH_KEYS:
            found = _numbers(value_text)
            if not found:
                warnings.append(
                    f"заголовок: «{line}» — в значении нет длины волны, ключ не использован"
                )
                unrecognized.append(line)
                continue
            wavelength = _assign(wavelength, found[0], "длина волны", warnings)
            wavelength_source = WAVELENGTH_SOURCE_HEADER
            recognized["wavelength"] = line
        elif key in MONO_KEYS:
            tokens = value_text.split()
            token = tokens[0].lower() if tokens else ""
            if token in TRUE_TOKENS:
                state = True
            elif token in FALSE_TOKENS:
                state = False
            else:
                state = None
                warnings.append(
                    f"заголовок: «{line}» — значение признака монохроматора не распознано "
                    f"(принимается ON/OFF)"
                )
            if monochromator is None:
                monochromator = state
            elif monochromator != state:
                warnings.append(
                    f"заголовок: значения «монохроматор» расходятся "
                    f"({monochromator} и {state}) — принято первое ({monochromator})"
                )
            recognized["monochromator"] = line
        elif key in FORMAT_KEYS:
            file_format = _assign(file_format, value_text, "формат файла", warnings)
            recognized["file_format"] = line
        elif key in VERSION_KEYS:
            version = _assign(version, value_text, "версия", warnings)
            recognized["version"] = line
        elif key in SAMPLE_KEYS:
            sample_name = _assign(sample_name, value_text, "образец", warnings)
            recognized["sample"] = line
        else:
            unrecognized.append(line)

    # --- сверка заявленного и фактического числа точек ------------------------
    actual = len(values)
    if declared_points is None:
        warnings.append(
            "заголовок: заявленное число точек не найдено — используется фактическое "
            f"({actual})"
        )
    elif actual < declared_points:
        if tail_started_at is not None:
            raise MdiError(
                f"{name}: маркер хвоста «{TAIL_MARKER_TEXT}» встречен на строке "
                f"{tail_started_at} (после {actual} интенсивностей), а в заголовке заявлено "
                f"{declared_points} точек — файл обрезан или повреждён"
            )
        raise MdiError(
            f"{name}: в теле {actual} интенсивностей, а в заголовке заявлено "
            f"{declared_points} точек — данных недостаточно"
        )
    elif actual > declared_points:
        raise MdiError(
            f"{name}: в теле {actual} интенсивностей, а в заголовке заявлено "
            f"{declared_points} точек — лишние точки, проверьте хвост файла"
        )

    # --- согласованность start / step / end -----------------------------------
    if start is None:
        raise MdiError(
            f"{name}: в заголовке не найден диапазон 2theta (начало и/или конец) — "
            f"угловую ось восстановить нельзя"
        )
    if step is None:
        if end is not None and declared_points and declared_points > 1:
            step = (end - start) / (declared_points - 1)
            warnings.append(
                f"шаг 2theta в заголовке не найден — восстановлен из диапазона "
                f"{start:g}-{end:g} и {declared_points} точек (шаг {step:.6g})"
            )
        else:
            raise MdiError(
                f"{name}: в заголовке не найден шаг 2theta — угловую ось восстановить нельзя"
            )
    if end is None:
        end = start + (actual - 1) * step
        warnings.append(
            f"конец диапазона 2theta в заголовке не найден — восстановлен как {end:.6g}"
        )
    # Согласованность «начало — конец — шаг — число точек»: сравнение с
    # допуском, который учитывает точность записи значений заголовка.
    consistency = check_header_consistency(
        start_text or f"{start:.6f}",
        step_text or f"{step:.6f}",
        end_text or f"{end:.6f}",
        declared_points if declared_points is not None else actual,
    )
    if not consistency["consistent"]:
        raise MdiError(f"{name}: {consistency['error']}")
    if consistency["warning"]:
        warnings.append(consistency["warning"])

    # --- ось ------------------------------------------------------------------
    two_theta = start + np.arange(actual, dtype=float) * step

    # --- предупреждения о семантике ------------------------------------------
    if monochromator is True:
        warnings.append(
            "Monochromator: ON — признак монохроматора включён; он НЕ означает, что "
            "в спектре единственная линия: состав спектра из файла не следует"
        )
    elif monochromator is False:
        warnings.append(
            "Monochromator: OFF — состав спектра (например Kalpha/Kbeta) из файла не следует"
        )
    if wavelength is None:
        warnings.append(
            "длина волны в заголовке не найдена — wavelength_A остаётся None "
            "(значение по умолчанию не подставляется)"
        )
    if not tail_lines:
        warnings.append(
            f"маркер хвоста «{TAIL_MARKER_TEXT}» в файле не найден — хвост пуст"
        )
    negative = sum(1 for value in values if value < 0)
    if negative:
        warnings.append(f"в теле {negative} отрицательных интенсивностей")

    return MdiProfile(
        two_theta_deg=two_theta,
        intensity=np.asarray(values, dtype=float),
        wavelength_A=wavelength,
        wavelength_source=wavelength_source,
        anode=anode,
        monochromator=monochromator,
        header=list(header_lines),
        header_fields=recognized,
        unrecognized_header_lines=unrecognized,
        tail=list(tail_lines),
        n_points=actual,
        declared_n_points=declared_points,
        two_theta_start_deg=start,
        two_theta_end_deg=end,
        step_deg=step,
        sigma=None,
        weights=None,
        warnings=warnings,
        source_path=source_path,
        file_format=file_format,
        version=version,
        sample_name=sample_name,
    )
