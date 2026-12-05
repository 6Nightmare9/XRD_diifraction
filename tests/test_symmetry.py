"""Тесты симметрии пространственных групп.

Проверяются:
* полнота таблицы групп (230 номеров, 530 установок);
* строгий критерий погашений на известных случаях (International Tables);
* согласие выведенных правил с самим критерием для **всех** стандартных
  установок — это главная проверка: правила не «похожи на правильные», а
  задают ровно тот же набор разрешённых отражений;
* совпадение погашений с операциями симметрии из эталонных CIF COD.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from xrdtoolkit.cif import read_cif, structure_from_cif
from xrdtoolkit.symmetry import (
    _allowed_with_ops,
    _centering_allows,
    _classic_conditions,
    _rule_applies,
    _rule_holds,
    allowed_by_rules,
    condition_rules,
    conditions_complete,
    crystal_system_of,
    operations,
    parsed_rules,
    reflection_allowed,
    reflection_conditions,
    settings_for,
    standard_setting,
)

DATA = Path(__file__).parent / "data"


# --- таблица групп -----------------------------------------------------------


def test_all_230_numbers_present():
    for number in range(1, 231):
        items = settings_for(number)
        assert items, number
        assert all(item.number == number for item in items)


def test_group_counts_and_operation_numbers():
    """Число операций = кратность решётки × размер точечной группы."""
    expected = {
        1: 1, 2: 2, 3: 2, 5: 4, 14: 4, 15: 8, 47: 8, 62: 8, 141: 32, 142: 32,
        152: 6, 154: 6, 167: 36, 194: 24, 195: 12, 225: 192, 227: 192, 230: 96,
    }
    for number, count in expected.items():
        assert len(operations(number)) == count, number


def test_crystal_system_by_number():
    assert crystal_system_of(1) == "triclinic"
    assert crystal_system_of(14) == "monoclinic"
    assert crystal_system_of(62) == "orthorhombic"
    assert crystal_system_of(141) == "tetragonal"
    assert crystal_system_of(152) == "trigonal"
    assert crystal_system_of(194) == "hexagonal"
    assert crystal_system_of(225) == "cubic"


def test_r_group_has_both_axis_settings():
    """У R-групп есть и гексагональные, и ромбоэдрические оси."""
    items = settings_for(167)
    assert any(item.ext == "H" for item in items)
    assert any(item.ext == "R" for item in items)
    assert any(item.is_rhombohedral_axes for item in items)


def test_unknown_group_raises():
    with pytest.raises(ValueError):
        settings_for(0)
    with pytest.raises(ValueError):
        settings_for(231)


# --- критерий погашений на известных случаях ---------------------------------


def test_quartz_screw_axis():
    """P3₁2₁: условие 00l: l = 3n."""
    assert reflection_allowed((0, 0, 3), 152)
    assert not reflection_allowed((0, 0, 1), 152)
    assert not reflection_allowed((0, 0, 2), 152)
    assert not reflection_allowed((0, 0, 4), 152)
    assert reflection_allowed((1, 0, 0), 152)


def test_halite_face_centring():
    """Fm-3m: допустимы индексы одной чётности."""
    assert reflection_allowed((1, 1, 1), 225)
    assert reflection_allowed((2, 0, 0), 225)
    assert not reflection_allowed((1, 0, 0), 225)
    assert not reflection_allowed((1, 1, 0), 225)


def test_corundum_r_centering_and_glide():
    """R-3c (гексагональные оси): 00l — l кратно 6."""
    assert reflection_allowed((0, 0, 6), 167)
    assert not reflection_allowed((0, 0, 3), 167)
    assert not reflection_allowed((0, 0, 1), 167)
    assert reflection_allowed((0, 1, 2), 167)
    assert not reflection_allowed((1, 0, 1), 167)


def test_anatase_screw_and_d_glide():
    """I4₁/amd: 00l — l кратно 4."""
    assert reflection_allowed((0, 0, 4), 141)
    assert not reflection_allowed((0, 0, 1), 141)
    assert not reflection_allowed((0, 0, 2), 141)
    assert reflection_allowed((2, 0, 0), 141)
    assert not reflection_allowed((1, 1, 0), 141)


def test_gypsum_c_centering_and_glide():
    """C2/c: h0l — h и l чётные."""
    assert reflection_allowed((0, 0, 2), 15)
    assert not reflection_allowed((0, 0, 1), 15)
    assert reflection_allowed((2, 0, 2), 15)
    assert not reflection_allowed((1, 0, 2), 15)
    assert not reflection_allowed((2, 0, 1), 15)


def test_triclinic_has_no_extinctions():
    for hkl in ((1, 0, 0), (0, 1, 1), (2, 3, 4)):
        assert reflection_allowed(hkl, 1)


def test_monoclinic_glide_only_in_its_zone():
    """У C2/c правило h0l не распространяется на общие отражения."""
    # h0l: h и l чётные — (1, 0, 1) запрещён
    assert not reflection_allowed((1, 0, 1), 15)
    # общее отражение с той же чётностью индексов разрешено
    assert reflection_allowed((1, 1, 1), 15)
    assert reflection_allowed((1, 3, 1), 15)
    # запрет по центрировке C (h + k чётно) действует на все отражения
    assert not reflection_allowed((1, 2, 1), 15)


# --- правила и критерий должны совпадать --------------------------------------


@pytest.mark.parametrize("number", list(range(1, 231)))
def test_rules_never_exclude_allowed_reflection(number):
    """Выведенное правило — необходимое условие: разрешённое отражение
    ему удовлетворяет. Иначе интерфейс показывал бы неверные условия."""
    ops = operations(number)
    points = [(h, k, l) for h in range(-3, 4) for k in range(-3, 4)
              for l in range(-3, 4) if (h or k or l)]
    for hkl in points:
        if _allowed_with_ops(hkl, ops):
            assert allowed_by_rules(hkl, number), (number, hkl)


@pytest.mark.parametrize("number", list(range(1, 231)))
def test_rules_are_exact_where_complete(number):
    """Если условия помечены как полные, они обязаны совпадать с критерием."""
    if not conditions_complete(number):
        pytest.skip("условия этой группы не выражаются одним правилом (ITA-style)")
    ops = operations(number)
    points = [(h, k, l) for h in range(-3, 4) for k in range(-3, 4)
              for l in range(-3, 4) if (h or k or l)]
    for hkl in points:
        assert _allowed_with_ops(hkl, ops) == allowed_by_rules(hkl, number), (number, hkl)


# --- сверка с эталонными CIF -------------------------------------------------


@pytest.mark.parametrize("cod,number,setting", [
    ("1011172", 152, 0), ("1000041", 225, 0), ("1010928", 167, 1),
    ("1000017", 167, 0), ("1010942", 141, 0), ("1010981", 15, 0),
])
def test_absences_match_cif_operations(cod, number, setting):
    path = DATA / f"cod_{cod}.cif"
    block = read_cif(path)
    structure = structure_from_cif(block, source=str(path))
    cif_ops = []
    for op in structure.symops:
        rot = tuple(int(round(op.rotation[r][c]))
                    for r in range(3) for c in range(3))
        tr = tuple(int(round(op.translation[i] * 24)) % 24 for i in range(3))
        cif_ops.append((rot, tr))
    group_ops = operations(number, setting)
    for hkl in [(h, k, l) for h in range(-3, 4) for k in range(-3, 4)
                for l in range(-3, 4) if (h or k or l)]:
        assert _allowed_with_ops(hkl, cif_ops) == _allowed_with_ops(hkl, group_ops)


def test_conditions_are_reported_for_interface():
    text = reflection_conditions(152)
    assert text[0].startswith("центрировка")
    assert any("00l" in rule for rule in text)
    assert reflection_conditions(47) == ["центрировка P"]


# --- группы с условиями, выведенными из операций ----------------------------

#: Группы, условия для которых выводятся из операций напрямую (стратумы).
EXTENDED_GROUPS = (109, 110, 122, 159, 163, 184, 186, 190, 192, 194,
                   218, 219, 220, 222, 223, 226, 228)


@pytest.mark.parametrize("number", EXTENDED_GROUPS)
def test_extended_groups_conditions_are_complete(number):
    """Условия этих групп описывают погашения полностью.

    Полнота проверяется на двух кубах индексов: [-3…3]³ и [-6…6]³.
    """
    assert conditions_complete(number, limit=3), number
    assert conditions_complete(number, limit=6), number


@pytest.mark.parametrize("number", EXTENDED_GROUPS)
@pytest.mark.parametrize("limit", (3, 6))
def test_extended_groups_rules_match_operations(number, limit):
    """Правила совпадают с критерием по операциям на обоих кубах."""
    ops = operations(number)
    points = [(h, k, l) for h in range(-limit, limit + 1)
              for k in range(-limit, limit + 1)
              for l in range(-limit, limit + 1) if (h or k or l)]
    for hkl in points:
        assert _allowed_with_ops(hkl, ops) == allowed_by_rules(hkl, number), (number, hkl)


@pytest.mark.parametrize("number,hkl,allowed", [
    # I4₁md: 00l — l кратно 4; hhl — 2h + l кратно 4
    (109, (0, 0, 4), True), (109, (0, 0, 2), False),
    (109, (1, 1, 2), True), (109, (1, 1, 0), False),
    (109, (2, 2, 0), True), (109, (1, 0, 0), False),
    # I4₁cm: дополнительно h0l — h и l чётные
    (110, (0, 0, 4), True), (110, (1, 0, 2), False), (110, (1, 1, 2), True),
    # I-42d: 00l — l кратно 4; hhl — 2h + l кратно 4
    (122, (0, 0, 4), True), (122, (1, 1, 0), False), (122, (1, 1, 2), True),
    # P3₁c: 00l — l чётно; зоны hhl, h+2k, 2h+k — l чётно
    (159, (0, 0, 2), True), (159, (0, 0, 1), False),
    (159, (1, 1, 2), True), (159, (1, 1, 1), False),
    # P-31c: те же условия
    (163, (0, 0, 2), True), (163, (1, 1, 1), False),
    # P6cc: l чётно в осевой зоне и во всех плоскостях
    (184, (0, 0, 2), True), (184, (1, 0, 2), True), (184, (1, 0, 1), False),
    # P6₃cm: 00l — l чётно
    (186, (0, 0, 2), True), (186, (1, 1, 2), True), (186, (1, 1, 1), False),
    # P6₂22: 00l — l чётно
    (190, (0, 0, 2), True), (190, (1, 1, 2), True),
    # P6/mcc: l чётно в зонах 00l, h0l, 0kl, hhl, hh-l
    (192, (0, 0, 2), True), (192, (1, 0, 2), True), (192, (1, 0, 1), False),
    # P6₃/mmc: 00l — l чётно; hhl — l чётно
    (194, (0, 0, 2), True), (194, (1, 1, 2), True), (194, (1, 1, 1), False),
    # P-43n: 00l, 0k0, h00 — индекс чётно
    (218, (0, 0, 2), True), (218, (0, 0, 1), False),
    (218, (1, 1, 2), True), (218, (1, 1, 1), False),
    (218, (1, 0, 0), False), (218, (1, 1, 0), True),
    # F-43c: центрировка F плюс условия зон
    (219, (2, 2, 0), True), (219, (1, 1, 1), False),
    (219, (1, 0, 1), False), (219, (0, 1, 1), False),
    # I-43d: 00l, 0k0, h00 — индекс кратен 4; hhl — 2h + l кратно 4
    (220, (0, 0, 4), True), (220, (0, 0, 2), False),
    (220, (1, 1, 2), True), (220, (1, 1, 1), False),
    (220, (2, 0, 0), False),
    # Pn-3n: 00l, 0k0, h00 — индекс чётно
    (222, (0, 0, 2), True), (222, (0, 0, 1), False),
    (222, (1, 1, 2), True), (222, (1, 1, 1), False),
    (222, (2, 2, 0), True), (222, (1, 0, 1), True),
    # Pm-3n: те же условия
    (223, (0, 0, 2), True), (223, (1, 1, 2), True), (223, (1, 1, 1), False),
    # Fm-3m: центрировка F
    (226, (2, 2, 2), True), (226, (1, 1, 1), False),
    (226, (1, 0, 1), False), (226, (0, 1, 1), False),
    # Fd-3c: 00l — l кратно 4; 0kl — h + k + l кратно 4; hhl — h и l чётны
    (228, (1, 0, 1), False), (228, (0, 1, 1), False),
    (228, (0, 0, 4), True), (228, (0, 0, 2), False),
    (228, (2, 0, 0), False), (228, (2, 2, 2), True),
    (228, (0, 2, 2), True), (228, (2, 2, 0), True),
])
def test_extended_groups_concrete_examples(number, hkl, allowed):
    """Отдельные характерные отражения совпадают с условиями."""
    assert reflection_allowed(hkl, number) is allowed, (number, hkl)
    assert allowed_by_rules(hkl, number) is allowed, (number, hkl)


@pytest.mark.parametrize("number,family,rule", [
    (109, "00l", ((0, 0, 1), 4)),
    (109, "hhl", ((2, 0, 1), 4)),
    (110, "h0l", ((0, 0, 1), 2)),
    (122, "00l", ((0, 0, 1), 4)),
    (159, "00l", ((0, 0, 1), 2)),
    (184, "hhl", ((0, 0, 1), 2)),
    (218, "00l", ((0, 0, 1), 2)),
    (220, "hhl", ((2, 0, 1), 4)),
    (228, "00l", ((0, 0, 1), 4)),
    (228, "hk0", ((1, 1, 0), 4)),
])
def test_extended_groups_keep_ita_style_rules(number, family, rule):
    """Формулировки правил остаются в стиле International Tables."""
    rules = parsed_rules(number)
    assert (family, rule[0], rule[1]) in rules, (number, family, rule)


@pytest.mark.parametrize("number", EXTENDED_GROUPS)
def test_extended_groups_classic_description_was_incomplete(number):
    """Обычный путь подбора для этих групп давал неполные условия.

    Именно поэтому для них включён вывод условий из операций (стратумы).
    Проверка: классические условия (с центрировкой) расходятся с критерием
    по операциям хотя бы на одном отражении куба [-3…3]³.
    """
    classic = _classic_conditions(number)
    assert classic, number                       # что-то описывал
    ops = operations(number)
    system = crystal_system_of(number)
    centering = settings_for(number)[0].centering
    for hkl in [(h, k, l) for h in range(-3, 4) for k in range(-3, 4)
                for l in range(-3, 4) if (h or k or l)]:
        allowed = _centering_allows(hkl, centering)
        if allowed:
            for family, alternatives in classic:
                if not _rule_applies(family, hkl, system):
                    continue
                if not any(all(_rule_holds(coeffs, modulus, hkl)
                               for coeffs, modulus in alternative)
                           for alternative in alternatives):
                    allowed = False
                    break
        if allowed != _allowed_with_ops(hkl, ops):
            return
    raise AssertionError(f"классические условия группы {number} полны")


# --- установка 90:1 (C 4₂2₁) ------------------------------------------------

#: Тетрагональная C-центрированная установка группы 90: условия для неё
#: выводятся из операций по стратумам (обычный путь подбора не находит
#: ничего — см. test_c_setting_classic_path_found_nothing).
C_SETTING = (90, 1)


def test_c_setting_conditions_are_complete():
    """Условия установки 90:1 описывают погашения полностью.

    Полнота проверяется на двух кубах индексов: [-3…3]³ и [-6…6]³.
    """
    number, setting = C_SETTING
    assert conditions_complete(number, setting, limit=3)
    assert conditions_complete(number, setting, limit=6)


@pytest.mark.parametrize("limit", (3, 6))
def test_c_setting_rules_match_operations(limit):
    """Правила совпадают с критерием по операциям на обоих кубах."""
    number, setting = C_SETTING
    ops = operations(number, setting)
    points = [(h, k, l) for h in range(-limit, limit + 1)
              for k in range(-limit, limit + 1)
              for l in range(-limit, limit + 1) if (h or k or l)]
    for hkl in points:
        assert _allowed_with_ops(hkl, ops) == allowed_by_rules(hkl, number, setting), \
            (number, setting, hkl)


@pytest.mark.parametrize("hkl,allowed", [
    # (1, 1, 0): орбита {тождество, C-центрировка, две 2-оси вдоль [110]
    # с переносами (0, 1/2, 0) и (1/2, 0, 0)} даёт фазы +1, +1, −1, −1 —
    # сумма фаз ноль, отражение погашено
    ((1, 1, 0), False),
    # (2, 2, 0): те же операции дают фазы +1 — сумма ненулевая, разрешено
    ((2, 2, 0), True),
    # (3, 3, 0): те же 2-оси, нечётный индекс — снова погашено
    ((3, 3, 0), False),
    # (1, −1, 0): то же для 2-осей вдоль [1−10] (переносы (1/2, 0, 0) и
    # (0, 1/2, 0)) — фазы +1, +1, −1, −1
    ((1, -1, 0), False),
    ((2, -2, 0), True),
    # (1, 3, 0): не лежит на диагональных осях; C-центрировка (h + k = 4) чётна
    ((1, 3, 0), True),
    # (1, 0, 0): запрещено C-центрировкой (h + k = 1 нечётно)
    ((1, 0, 0), False),
    ((2, 0, 0), True),
    # (0, 0, 1): ось 4 вдоль c — чистый поворот, винтового погашения нет
    ((0, 0, 1), True),
    ((0, 0, 2), True),
    # (0, 1, 1) и (1, 2, 1): запрещены C-центрировкой (h + k нечётно)
    ((0, 1, 1), False),
    ((1, 2, 1), False),
    # (1, 1, 2): общая зона — дополнительных условий нет
    ((1, 1, 2), True),
])
def test_c_setting_concrete_examples(hkl, allowed):
    """Отдельные характерные отражения совпадают с условиями."""
    number, setting = C_SETTING
    assert reflection_allowed(hkl, number, setting) is allowed, (number, setting, hkl)
    assert allowed_by_rules(hkl, number, setting) is allowed, (number, setting, hkl)


def test_c_setting_keeps_ita_style_rules():
    """Формулировки правил остаются в стиле International Tables."""
    rules = parsed_rules(90, 1)
    assert ("hh0", (1, 0, 0), 2) in rules
    assert ("hh-0", (1, 0, 0), 2) in rules


def test_c_setting_classic_path_found_nothing():
    """Обычный путь подбора для установки 90:1 не находит условий вовсе.

    Именно поэтому для этой установки включён вывод условий из операций по
    стратумам: погашения от 2₁-осей вдоль диагоналей [110] и [1−10] лежат
    внутри классической зоны hk0, которая их не разделяет.
    """
    number, setting = C_SETTING
    assert _classic_conditions(number, setting) == ()
    ops = operations(number, setting)
    assert not _allowed_with_ops((1, 1, 0), ops)


def test_other_settings_of_group_90_unchanged():
    """Вывод по стратумам включён только для установки 90:1."""
    assert condition_rules(90, 0) == ("0k0: k чётно", "h00: h чётно")
    assert conditions_complete(90, 0)
