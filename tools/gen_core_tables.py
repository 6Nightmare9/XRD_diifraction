#!/usr/bin/env python3
"""Генератор таблиц для вычислительного ядра на C++.

Скрипт переносит в ядро два справочника, чтобы расчёты C++ и эталонного
Python-конвейера совпадали до последнего знака:

* таблицу пространственных групп (International Tables, 564 установки) из
  `xrdtoolkit/data/space_groups.json` (источник — gemmi);
* коэффициенты Кромера–Манна, атомные номера и атомные массы из
  `xrdtoolkit/scattering.py` и `xrdtoolkit/chemistry.py`.

Запуск:

    python3 tools/gen_core_tables.py

Результат (перезаписывается):

    core/src/space_groups.cpp
    core/src/element_tables.cpp
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from xrdtoolkit.chemistry import ATOMIC_MASSES  # noqa: E402
from xrdtoolkit.scattering import ATOMIC_NUMBER, CROMER_MANN  # noqa: E402

SG_PATH = ROOT / "xrdtoolkit" / "data" / "space_groups.json"
ATTENUATION_PATH = ROOT / "xrdtoolkit" / "data" / "attenuation.json"


def short_symbol(hm: str) -> str:
    """Короткий символ: ``P 1 21/c 1`` → ``P 21/c``."""
    parts = hm.split()
    if len(parts) == 5 and parts[1] == "1" and parts[3] == "1":
        parts = [parts[0], parts[2]]
    return " ".join(parts)


def normalize_symbol(text: str) -> str:
    """Нормализованный символ для поиска: без пробелов и подчёркиваний."""
    value = re.sub(r"[\s_]+", "", str(text or "").strip().upper())
    return value.split(":")[0]


def centering_of(entry: dict) -> str:
    hm = entry.get("hm", "").strip()
    ext = entry.get("ext", " ").strip().upper()
    if ext in {"R", "H"}:
        return "R"
    if hm and hm[0].upper() in "PABCIFR":
        return hm[0].upper()
    return "P"


def setting_note(ext: str, qualifier: str) -> str:
    notes = []
    if ext.upper() == "H":
        notes.append("гексагональные оси")
    elif ext.upper() == "R":
        notes.append("ромбоэдрические оси")
    elif ext in ("1", "2"):
        notes.append(f"начало координат {ext}")
    if qualifier:
        if qualifier[0] in "abc":
            note = f"уникальная ось {qualifier[0]}"
            if len(qualifier) > 1 and qualifier[1].isdigit():
                note += f", выбор ячейки {qualifier[1]}"
            notes.append(note)
        elif "-" in qualifier:
            notes.append(f"преобразование {qualifier}")
    return ", ".join(notes)


def label_of(entry: dict) -> str:
    label = short_symbol(entry.get("hm", ""))
    note = setting_note(entry.get("ext", " ") or " ", entry.get("qualifier", "") or "")
    return f"{label} ({note})" if note else label


def cxx_string(text: str) -> str:
    escaped = text.replace("\\", "\\\\").replace('"', '\\"')
    return f'"{escaped}"'


def gen_space_groups() -> None:
    data = json.loads(SG_PATH.read_text(encoding="utf-8"))
    groups = data["groups"]

    sym_pool: list[tuple] = []
    sym_index: dict[tuple, int] = {}
    cen_pool: list[tuple] = []
    cen_index: dict[tuple, int] = {}
    # Плоские списки индексов пула: по ним каждая установка ссылается на свои
    # операции (индексы в пуле не обязаны идти подряд).
    sym_refs: list[int] = []
    cen_refs: list[int] = []

    entries = []
    for entry in groups:
        syms = []
        for code, t0, t1, t2 in entry["sym"]:
            key = (code, t0, t1, t2)
            if key not in sym_index:
                sym_index[key] = len(sym_pool)
                sym_pool.append(key)
            syms.append(sym_index[key])
        cens = []
        for c0, c1, c2 in entry["cen"]:
            key = (c0, c1, c2)
            if key not in cen_index:
                cen_index[key] = len(cen_pool)
                cen_pool.append(key)
            cens.append(cen_index[key])
        entries.append({
            "number": int(entry["number"]),
            "hm": entry["hm"].strip(),
            "ext": (entry.get("ext", " ") or " ").strip(),
            "qualifier": (entry.get("qualifier", "") or "").strip(),
            "hall": (entry.get("hall", "") or "").strip(),
            "basisop": int(entry.get("basisop", 0) or 0),
            "centering": centering_of(entry),
            "label": label_of(entry),
            "sym_ref_offset": len(sym_refs),
            "sym_count": len(syms),
            "cen_ref_offset": len(cen_refs),
            "cen_count": len(cens),
        })
        sym_refs.extend(syms)
        cen_refs.extend(cens)

    # карта «символ → (номер группы, индекс установки)»: первое совпадение выигрывает
    symbols: list[tuple[str, int, int]] = []
    seen: dict[str, int] = {}
    counts: dict[int, int] = {}
    for entry in entries:
        number = entry["number"]
        setting = counts.get(number, 0)
        counts[number] = setting + 1
        key = normalize_symbol(short_symbol(entry["hm"]))
        if not key or key in seen:
            continue
        seen[key] = len(symbols)
        symbols.append((key, number, setting))

    hall_symbols: list[tuple[str, int, int]] = []
    hall_seen: dict[str, int] = {}
    counts = {}
    for entry in entries:
        number = entry["number"]
        setting = counts.get(number, 0)
        counts[number] = setting + 1
        key = normalize_symbol(entry["hall"])
        if not key or key in hall_seen:
            continue
        hall_seen[key] = len(hall_symbols)
        hall_symbols.append((key, number, setting))

    L: list[str] = []
    add = L.append
    add("/**")
    add(" * @file space_groups.cpp")
    add(" * @brief Таблица пространственных групп (International Tables).")
    add(" *")
    add(" * Файл СГЕНЕРИРОВАН скриптом tools/gen_core_tables.py из")
    add(" * xrdtoolkit/data/space_groups.json (источник — gemmi). Правки вручную")
    add(" * не сохраняются: изменения вносятся в генератор.")
    add(" */")
    add("")
    add('#include "xrd/space_groups.hpp"')
    add("")
    add("#include <algorithm>")
    add("#include <map>")
    add("#include <stdexcept>")
    add("")
    add("namespace xrd {")
    add("namespace {")
    add("")
    add("/// Знаменатель переносов (1/24 — стандарт International Tables).")
    add("constexpr int kDen = 24;")
    add("")
    add("/// Одна запись операции: код поворота (9 знаков) и перенос (1/24).")
    add("struct SgSym {")
    add("    const char* code;")
    add("    signed char t0, t1, t2;")
    add("};")
    add("")
    add("/// Перенос центрировки (1/24).")
    add("struct SgCen {")
    add("    signed char c0, c1, c2;")
    add("};")
    add("")
    add("/// Запись таблицы: одна установка пространственной группы.")
    add("struct SgEntry {")
    add("    int number;")
    add("    const char* hm;")
    add("    char ext;")
    add("    const char* qualifier;")
    add("    const char* hall;")
    add("    int basisop;")
    add("    const char* centering;")
    add("    const char* label;")
    add("    int symRefOffset;")
    add("    int symCount;")
    add("    int cenRefOffset;")
    add("    int cenCount;")
    add("};")
    add("")
    add("/// Индексы операций установки в пулах (номера в пуле не идут подряд).")
    add("const short kSymRefs[] = {")
    for value in sym_refs:
        add(f"    {value},")
    add("};")
    add("")
    add("const short kCenRefs[] = {")
    for value in cen_refs:
        add(f"    {value},")
    add("};")
    add("")
    add("/// Соответствие «символ → (номер группы, индекс установки)».")
    add("struct SgSymbol {")
    add("    const char* symbol;")
    add("    int number;")
    add("    int setting;")
    add("};")
    add("")
    add("const SgSym kSym[] = {")
    for code, t0, t1, t2 in sym_pool:
        add(f"    {{{cxx_string(code)}, {t0}, {t1}, {t2}}},")
    add("};")
    add("")
    add("const SgCen kCen[] = {")
    for c0, c1, c2 in cen_pool:
        add(f"    {{{c0}, {c1}, {c2}}},")
    add("};")
    add("")
    add("const SgEntry kEntries[] = {")
    for entry in entries:
        add("    {{{number}, {hm}, {ext}, {qual}, {hall}, {basisop}, {centering}, "
            "{label}, {soff}, {scount}, {coff}, {ccount}}},".format(
                number=entry["number"],
                hm=cxx_string(entry["hm"]),
                ext=("'" + entry["ext"] + "'") if entry["ext"] else "' '",
                qual=cxx_string(entry["qualifier"]),
                hall=cxx_string(entry["hall"]),
                basisop=entry["basisop"],
                centering=cxx_string(entry["centering"]),
                label=cxx_string(entry["label"]),
                soff=entry["sym_ref_offset"],
                scount=entry["sym_count"],
                coff=entry["cen_ref_offset"],
                ccount=entry["cen_count"],
            ))
    add("};")
    add("")
    add("const SgSymbol kSymbols[] = {")
    for key, number, setting in symbols:
        add(f"    {{{cxx_string(key)}, {number}, {setting}}},")
    add("};")
    add("")
    add("const SgSymbol kHallSymbols[] = {")
    for key, number, setting in hall_symbols:
        add(f"    {{{cxx_string(key)}, {number}, {setting}}},")
    add("};")
    add("")
    add("}  // namespace")
    add("")
    add("namespace {")
    add("")
    add("/// Строит полный набор операций установки.")
    add("std::vector<SymOp> buildOperations(const SgEntry& entry) {")
    add("    std::vector<SymOp> ops;")
    add("    for (int i = 0; i < entry.symCount; ++i) {")
    add("        const SgSym& sym = kSym[kSymRefs[entry.symRefOffset + i]];")
    add("        int rot[9] = {0};")
    add("        for (int r = 0; r < 3; ++r) {")
    add("            for (int c = 0; c < 3; ++c) {")
    add("                const char ch = sym.code[r * 3 + c];")
    add("                rot[r * 3 + c] = (ch == '+') ? 1 : ((ch == '-') ? -1 : 0);")
    add("            }")
    add("        }")
    add("        for (int j = 0; j < entry.cenCount; ++j) {")
    add("            const SgCen& cen = kCen[kCenRefs[entry.cenRefOffset + j]];")
    add("            SymOp op;")
    add("            for (int k = 0; k < 9; ++k) op.rot[k] = rot[k];")
    add("            op.trans[0] = ((sym.t0 + cen.c0 + kDen) % kDen) / 24.0;")
    add("            op.trans[1] = ((sym.t1 + cen.c1 + kDen) % kDen) / 24.0;")
    add("            op.trans[2] = ((sym.t2 + cen.c2 + kDen) % kDen) / 24.0;")
    add("            ops.push_back(op);")
    add("        }")
    add("    }")
    add("    return ops;")
    add("}")
    add("")
    add("/// Нормализация символа для поиска группы.")
    add("std::string normalizeSymbol(const std::string& text) {")
    add("    std::string out;")
    add("    for (const char ch : text) {")
    add("        if (ch == ' ' || ch == '\t' || ch == '_') continue;")
    add("        if (ch == ':') break;")
    add("        out.push_back(static_cast<char>(std::toupper(")
    add("            static_cast<unsigned char>(ch))));")
    add("    }")
    add("    return out;")
    add("}")
    add("")
    add("}  // namespace")
    add("")
    add("const std::vector<SpaceGroupSetting>& settingsFor(int number) {")
    add("    static std::map<int, std::vector<SpaceGroupSetting>> cache;")
    add("    const auto it = cache.find(number);")
    add("    if (it != cache.end()) return it->second;")
    add("    std::vector<SpaceGroupSetting> found;")
    add("    for (const SgEntry& entry : kEntries) {")
    add("        if (entry.number != number) continue;")
    add("        SpaceGroupSetting setting;")
    add("        setting.number = entry.number;")
    add("        setting.hm = entry.hm;")
    add("        setting.ext = entry.ext;")
    add("        setting.qualifier = entry.qualifier;")
    add("        setting.hall = entry.hall;")
    add("        setting.basisop = entry.basisop;")
    add("        setting.centering = entry.centering;")
    add("        setting.label = entry.label;")
    add("        setting.operations = buildOperations(entry);")
    add("        found.push_back(setting);")
    add("    }")
    add("    return cache.emplace(number, std::move(found)).first->second;")
    add("}")
    add("")
    add("SpaceGroupSetting standardSetting(int number) {")
    add("    const std::vector<SpaceGroupSetting>& items = settingsFor(number);")
    add("    if (items.empty()) {")
    add("        throw std::out_of_range(\"неизвестная пространственная группа: \" +")
    add("                             std::to_string(number));")
    add("    }")
    add("    return items.front();")
    add("}")
    add("")
    add("std::vector<SymOp> operationsFor(int number, int setting) {")
    add("    const std::vector<SpaceGroupSetting>& items = settingsFor(number);")
    add("    if (setting < 0 || static_cast<std::size_t>(setting) >= items.size()) {")
    add("        return std::vector<SymOp>();")
    add("    }")
    add("    return items[static_cast<std::size_t>(setting)].operations;")
    add("}")
    add("")
    add("std::string centeringOf(int number, int setting) {")
    add("    const std::vector<SpaceGroupSetting>& items = settingsFor(number);")
    add("    if (setting < 0 || static_cast<std::size_t>(setting) >= items.size()) {")
    add("        return \"P\";")
    add("    }")
    add("    return items[static_cast<std::size_t>(setting)].centering;")
    add("}")
    add("")
    add("bool spaceGroupNumberFromSymbol(const std::string& symbol, int& number,")
    add("                                 int& setting) {")
    add("    const std::string key = normalizeSymbol(symbol);")
    add("    if (key.empty()) return false;")
    add("    for (const SgSymbol& item : kSymbols) {")
    add("        if (key == item.symbol) {")
    add("            number = item.number;")
    add("            setting = item.setting;")
    add("            return true;")
    add("        }")
    add("    }")
    add("    for (const SgSymbol& item : kHallSymbols) {")
    add("        if (key == item.symbol) {")
    add("            number = item.number;")
    add("            setting = item.setting;")
    add("            return true;")
    add("        }")
    add("    }")
    add("    return false;")
    add("}")
    add("")
    add("std::string spaceGroupSymbol(int number, int setting) {")
    add("    const std::vector<SpaceGroupSetting>& items = settingsFor(number);")
    add("    if (setting < 0 || static_cast<std::size_t>(setting) >= items.size()) {")
    add("        return std::string();")
    add("    }")
    add("    return items[static_cast<std::size_t>(setting)].hm;")
    add("}")
    add("")
    add("}  // namespace xrd")
    add("")

    target = ROOT / "core" / "src" / "space_groups.cpp"
    target.write_text("\n".join(L), encoding="utf-8")
    print(f"записан {target} ({len(L)} строк, установок {len(entries)}, "
          f"операций {len(sym_pool)}, символов {len(symbols)})")


def gen_elements() -> None:
    L: list[str] = []
    add = L.append
    add("/**")
    add(" * @file element_tables.cpp")
    add(" * @brief Коэффициенты Кромера–Манна, атомные номера и массы.")
    add(" *")
    add(" * Файл СГЕНЕРИРОВАН скриптом tools/gen_core_tables.py из")
    add(" * xrdtoolkit/scattering.py (International Tables Vol. C, 6.1.1.4) и")
    add(" * xrdtoolkit/chemistry.py. Правки вручную не сохраняются.")
    add(" */")
    add("")
    add('#include "xrd/scattering.hpp"')
    add("")
    add("#include <algorithm>")
    add("")
    add("namespace xrd {")
    add("namespace {")
    add("")
    add("/// Элемент: символ, атомный номер, масса (г/моль) и коэффициенты.")
    add("struct ElementRow {")
    add("    const char* symbol;")
    add("    int z;")
    add("    double mass;")
    add("    double a1, a2, a3, a4, c;")
    add("    double b1, b2, b3, b4;")
    add("};")
    add("")
    add("const ElementRow kElements[] = {")
    for symbol in sorted(CROMER_MANN, key=lambda s: ATOMIC_NUMBER.get(s, 999)):
        a1, a2, a3, a4, c, b1, b2, b3, b4 = CROMER_MANN[symbol]
        mass = ATOMIC_MASSES.get(symbol, 0.0)
        add("    {{{sym}, {z}, {mass}, {a1}, {a2}, {a3}, {a4}, {c}, "
            "{b1}, {b2}, {b3}, {b4}}},".format(
                sym=cxx_string(symbol), z=ATOMIC_NUMBER.get(symbol, 0), mass=mass,
                a1=a1, a2=a2, a3=a3, a4=a4, c=c, b1=b1, b2=b2, b3=b3, b4=b4,
            ))
    add("};")
    add("")
    add("}  // namespace")
    add("")
    add("const ElementScattering* findElement(const std::string& symbol) {")
    add("    for (const ElementRow& row : kElements) {")
    add("        if (symbol == row.symbol) {")
    add("            static thread_local ElementScattering cached;")
    add("            cached.symbol = row.symbol;")
    add("            cached.z = row.z;")
    add("            cached.mass = row.mass;")
    add("            cached.a[0] = row.a1; cached.a[1] = row.a2;")
    add("            cached.a[2] = row.a3; cached.a[3] = row.a4;")
    add("            cached.c = row.c;")
    add("            cached.b[0] = row.b1; cached.b[1] = row.b2;")
    add("            cached.b[2] = row.b3; cached.b[3] = row.b4;")
    add("            return &cached;")
    add("        }")
    add("    }")
    add("    return nullptr;")
    add("}")
    add("")
    add("}  // namespace xrd")
    add("")

    target = ROOT / "core" / "src" / "element_tables.cpp"
    target.write_text("\n".join(L), encoding="utf-8")
    print(f"записан {target} ({len(CROMER_MANN)} элементов)")


def gen_attenuation() -> None:
    """Переносит таблицу NIST XCOM (attenuation.json) в ядро C++."""
    data = json.loads(ATTENUATION_PATH.read_text(encoding="utf-8"))
    elements = data["elements"]

    points: list[tuple] = []
    rows = []
    for symbol in sorted(elements, key=lambda s: int(elements[s]["z"])):
        entry = elements[symbol]
        mu = entry["mu"]
        offset = len(points)
        for pair in mu:
            # в таблице NIST энергия записана в МэВ — переводим в кэВ,
            # как это делает эталонный Python-конвейер
            points.append((float(pair[0]) * 1000.0, float(pair[1])))
        rows.append((symbol, int(entry["z"]), offset, len(mu)))

    L: list[str] = []
    add = L.append
    add("/**")
    add(" * @file absorption.cpp")
    add(" * @brief Массовые коэффициенты поглощения (NIST XCOM) и поправка на поглощение.")
    add(" *")
    add(" * Таблица перенесена в ядро скриптом tools/gen_core_tables.py из")
    add(" * xrdtoolkit/data/attenuation.json (NIST Hubbell & Seltzer, таблица 3).")
    add(" * Интерполяция между узлами — логарифмическая, как в самом XCOM.")
    add(" */")
    add("")
    add('#include "xrd/absorption.hpp"')
    add("")
    add('#include "xrd/reference.hpp"')
    add('#include "xrd/scattering.hpp"')
    add("")
    add("#include <algorithm>")
    add("#include <cmath>")
    add("#include <map>")
    add("")
    add("namespace xrd {")
    add("namespace {")
    add("")
    add("/// Узел таблицы: энергия (кэВ) и μ/ρ (см²/г).")
    add("struct AttenPoint {")
    add("    double energy_keV;")
    add("    double mu;")
    add("};")
    add("")
    add("/// Элемент: символ, атомный номер, начало и число узлов.")
    add("struct AttenElement {")
    add("    const char* symbol;")
    add("    int z;")
    add("    int offset;")
    add("    int count;")
    add("};")
    add("")
    add("const AttenPoint kAttenPoints[] = {")
    for energy, mu in points:
        add(f"    {{{energy!r}, {mu!r}}},")
    add("};")
    add("")
    add(f"const int kAttenPointCount = {len(points)};")
    add("")
    add("const AttenElement kAttenElements[] = {")
    for symbol, z, offset, count in rows:
        add(f"    {{{cxx_string(symbol)}, {z}, {offset}, {count}}},")
    add("};")
    add("")
    add(f"const int kAttenElementCount = {len(rows)};")
    add("")
    add("/// Таблица элементов ищется по символу (линейный поиск: 92 элемента).")
    add("const AttenElement* findAttenElement(const std::string& symbol) {")
    add("    for (int i = 0; i < kAttenElementCount; ++i) {")
    add("        if (symbol == kAttenElements[i].symbol) return &kAttenElements[i];")
    add("    }")
    add("    return nullptr;")
    add("}")
    add("")
    add("/// Интерполяция в логарифмических координатах с учётом краёв таблицы.")
    add("double interpolate(const AttenPoint* points, int count, double energy_keV) {")
    add("    if (count == 0) return 0.0;")
    add("    if (count == 1) return points[0].mu;")
    add("    int index = 0;")
    add("    for (int i = 0; i < count; ++i) {")
    add("        if (points[i].energy_keV <= energy_keV) index = i;")
    add("    }")
    add("    // ровно на абсорбционном крае: в таблице две строки с одной энергией —")
    add("    // берём значение «за краем»")
    add("    if (index + 1 < count && points[index + 1].energy_keV == points[index].energy_keV &&")
    add("        std::abs(energy_keV - points[index].energy_keV) < 1e-12) {")
    add("        return points[index + 1].mu;")
    add("    }")
    add("    int left = index;")
    add("    int right = index + 1;")
    add("    if (index >= count - 1) {")
    add("        if (std::abs(energy_keV - points[count - 1].energy_keV) < 1e-12) {")
    add("            return points[count - 1].mu;")
    add("        }")
    add("        left = count - 2;")
    add("        right = count - 1;")
    add("    }")
    add("    const double e1 = points[left].energy_keV;")
    add("    const double e2 = points[right].energy_keV;")
    add("    const double v1 = points[left].mu;")
    add("    const double v2 = points[right].mu;")
    add("    if (e1 <= 0.0 || e2 <= 0.0 || v1 <= 0.0 || v2 <= 0.0) {")
    add("        return (std::abs(energy_keV - e1) < std::abs(energy_keV - e2)) ? v1 : v2;")
    add("    }")
    add("    const double ratio = (std::log(energy_keV) - std::log(e1)) /")
    add("                         (std::log(e2) - std::log(e1));")
    add("    return std::exp(std::log(v1) + ratio * (std::log(v2) - std::log(v1)));")
    add("}")
    add("")
    add("}  // namespace")
    add("")
    add("double energyFromWavelength(double wavelength_A) {")
    add("    if (!(wavelength_A > 0.0)) return 0.0;")
    add("    return kPlanckKeVAngstrom / wavelength_A;")
    add("}")
    add("")
    add("bool hasAttenuationData(const std::string& symbol) {")
    add("    return findAttenElement(symbol) != nullptr;")
    add("}")
    add("")
    add("double muOverRho(const std::string& symbol, double energy_keV) {")
    add("    if (!(energy_keV > 0.0)) return 0.0;")
    add("    const AttenElement* element = findAttenElement(symbol);")
    add("    if (element == nullptr) return 0.0;")
    add("    return interpolate(kAttenPoints + element->offset, element->count, energy_keV);")
    add("}")
    add("")
    add("double muOverRhoFromWavelength(const std::string& symbol, double wavelength_A) {")
    add("    return muOverRho(symbol, energyFromWavelength(wavelength_A));")
    add("}")
    add("")
    add("double phaseMuOverRho(const std::string& formula, double wavelength_A) {")
    add("    std::map<std::string, double> counts;")
    add("    std::string error;")
    add("    if (!parseFormula(formula, counts, error) || counts.empty()) return 0.0;")
    add("    double total_mass = 0.0;")
    add("    std::map<std::string, double> masses;")
    add("    for (const auto& item : counts) {")
    add("        const double mass = atomicMass(item.first) * item.second;")
    add("        masses[item.first] = mass;")
    add("        total_mass += mass;")
    add("    }")
    add("    if (!(total_mass > 0.0)) return 0.0;")
    add("    double result = 0.0;")
    add("    for (const auto& item : counts) {")
    add("        const double share = masses[item.first] / total_mass;")
    add("        result += share * muOverRhoFromWavelength(item.first, wavelength_A);")
    add("    }")
    add("    return result;")
    add("}")
    add("")
    add("double absorptionCorrection(double mu_over_rho) {")
    add("    return 1.0 / (1.0 + mu_over_rho);")
    add("}")
    add("")
    add("}  // namespace xrd")
    add("")

    target = ROOT / "core" / "src" / "absorption.cpp"
    target.write_text("\n".join(L), encoding="utf-8")
    print(f"записан {target} ({len(rows)} элементов, {len(points)} узлов)")


if __name__ == "__main__":
    gen_space_groups()
    gen_elements()
    gen_attenuation()
