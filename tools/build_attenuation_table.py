"""Сбор таблицы массовых коэффициентов поглощения μ/ρ из NIST XCOM.

Источник: NIST "X-Ray Mass Attenuation Coefficients" (Hubbell & Seltzer),
раздел Table 3 — значения μ/ρ и μ_en/ρ для элементарных сред в зависимости
от энергии фотона:

    https://physics.nist.gov/PhysRefData/XrayMassCoef/tab3.html

Скрипт один раз скачивает постраничные таблицы элементов и сохраняет их в
``xrdtoolkit/data/attenuation.json``. Дальше пакет работает офлайн: данные
лежат внутри пакета, интернет не нужен.

    python tools/build_attenuation_table.py --out xrdtoolkit/data/attenuation.json

Внимание к единицам: NIST отдаёт энергию в МэВ, коэффициенты — в см²/г.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

BASE = "https://physics.nist.gov/PhysRefData/XrayMassCoef/ElemTab/z{:02d}.html"
SOURCE_URL = "https://physics.nist.gov/PhysRefData/XrayMassCoef/tab3.html"

#: Символ → атомный номер (Z = 1…98, как в таблице NIST).
SYMBOLS = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu",
]


def _clean(cell: str) -> str:
    text = re.sub(r"<[^>]+>", "", cell)
    text = text.replace("&nbsp;", " ").replace("&plusmn;", "+")
    text = text.replace("&minus;", "-").replace("&mu;", "µ")
    return text.strip()


def parse_element(html: str) -> tuple[list[list[float]], list[list[float]]]:
    """Разбирает страницу элемента: возвращает (μ/ρ, μ_en/ρ) списками [E_МэВ, значение].

    В таблице NIST первая ячейка строки бывает служебной (``&nbsp;`` или
    обозначение оболочки ``K``/``L`` на абсорбционном крае), поэтому
    значения берутся из трёх последних ячеек: энергия, μ/ρ, μ_en/ρ.
    """
    mu: list[list[float]] = []
    mu_en: list[list[float]] = []
    for row in re.findall(r"<tr.*?</tr>", html, re.S | re.I):
        cells = [_clean(c) for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, re.S | re.I)]
        if len(cells) < 3:
            continue
        tail = cells[-3:]
        try:
            energy = float(tail[0].replace("D", "E"))
            value_mu = float(tail[1].replace("D", "E"))
            value_en = float(tail[2].replace("D", "E"))
        except ValueError:
            continue
        mu.append([energy, value_mu])
        mu_en.append([energy, value_en])
    return mu, mu_en


def fetch(url: str, timeout: int = 30) -> str:
    request = urllib.request.Request(url, headers={"User-Agent": "xrdtoolkit/1.0"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read().decode("utf-8", errors="replace")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Сбор таблицы μ/ρ из NIST XCOM в JSON для пакета xrdtoolkit.")
    parser.add_argument("--out", default="xrdtoolkit/data/attenuation.json",
                        help="куда записать JSON (по умолчанию xrdtoolkit/data/attenuation.json)")
    parser.add_argument("--delay", type=float, default=0.3,
                        help="пауза между запросами к NIST, с")
    args = parser.parse_args(argv)

    elements: dict[str, dict] = {}
    failures: list[str] = []
    for index, symbol in enumerate(SYMBOLS, start=1):
        url = BASE.format(index)
        try:
            html = fetch(url)
        except (urllib.error.URLError, OSError, TimeoutError) as error:
            failures.append(f"{symbol} ({index}): {error}")
            print(f"  {symbol:2s} — не удалось: {error}", file=sys.stderr)
            continue
        mu, mu_en = parse_element(html)
        if not mu:
            failures.append(f"{symbol} ({index}): таблица не разобрана")
            print(f"  {symbol:2s} — таблица не разобрана", file=sys.stderr)
            continue
        elements[symbol] = {"z": index, "mu": mu, "mu_en": mu_en}
        print(f"  {symbol:2s} Z={index:3d} точек: {len(mu)}")
        time.sleep(args.delay)

    if not elements:
        print("не удалось получить ни одного элемента", file=sys.stderr)
        return 1

    payload = {
        "source": "NIST X-Ray Mass Attenuation Coefficients (Hubbell & Seltzer), "
                  "Table 3: elemental media",
        "url": SOURCE_URL,
        "units": {"energy": "MeV", "coefficient": "cm^2/g"},
        "note": "Данные получены из открытой таблицы NIST; значения приведены "
                "для энергий, перечисленных в источнике, включая скачки на "
                "абсорбционных краях.",
        "elements": elements,
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"Записано: {out_path} ({out_path.stat().st_size} Б), элементов: {len(elements)}")
    if failures:
        print("Не удалось получить:", ", ".join(failures), file=sys.stderr)
        return 4
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
