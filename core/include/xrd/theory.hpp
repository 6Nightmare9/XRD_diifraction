#pragma once

// ---------------------------------------------------------------------------
// Теоретический расчёт порошкового паттерна: по химическому составу
// (формула + пространственная группа + параметры ячейки) и по структуре
// (CIF или встроенный шаблон).
//
// Расчёт живёт в ядре (core/src/theory.cpp) — поэтому окно Qt5 и командная
// строка получают один и тот же результат, а вторая копия научной формулы
// не появляется. Используются общие модули ядра:
//
//   * core/src/reference.cpp   — разбор формулы, молярная масса,
//     порошковые линии по структуре (|F|²·LP·m);
//   * core/src/space_groups.cpp — операции симметрии и установки групп
//     (систематические погашения считаются по операциям, без своей таблицы);
//   * core/src/crystal.cpp     — метрический тензор и d(hkl);
//   * core/src/scattering.cpp  — коэффициенты рассеяния f₀(s);
//   * core/src/profile.cpp     — угол Брэгга по d;
//   * core/src/engine.cpp      — профиль псевдо-Войга (нормирован на площадь).
//
// Два режима:
//
//   * «formula_group_cell» — состав, группа и ячейка; интенсивности — оценка
//     по модели «средней структуры» (I ∝ m·Z·Σf²·LP), без координат атомов;
//   * «structure» — структура из CIF или из встроенного шаблона; интенсивности
//     настоящие: |F(hkl)|² с учётом симметрии, заселённостей и изотропных
//     тепловых факторов.
//
// Происхождение структуры, принятые допущения и расхождения (например, если
// состав в CIF не совпадает с формулой из запроса) возвращаются в
// TheoryResult::structure_provenance, assumptions и warnings.
// ---------------------------------------------------------------------------

#include <string>
#include <vector>

#include "xrd/engine.hpp"
#include "xrd/spectrum.hpp"

namespace xrd {

/// Запрос теоретического расчёта.
struct TheoryRequest {
    std::string formula;                 ///< например "SrCo2Fe16O27"
    std::string space_group;             ///< "194" или "P6_3/mmc"
    double cell_a = 0.0, cell_c = 0.0;  ///< для гексагональной установки a и c
    std::string cif_path;                ///< источник структуры: CIF (непусто — полный расчёт)
    std::string structure_template;      ///< шаблон структуры для формулы+группы (например W-гексаферрит)
    double wavelength_A = 1.54184;
    double two_theta_min_deg = 5.0, two_theta_max_deg = 95.0;
    double step_deg = 0.02;
    double fwhm_deg = 0.15;
    bool doublet = false;                ///< Cu Kα1+Kα2: два положения одного отражения
    double doublet_ratio = 0.5;
    /// Вторая длина волны дублета, Å (0 — взять пресет Cu Kα2 по отношению
    /// к wavelength_A). Задаётся для пользовательского дублета.
    double wavelength2_A = 0.0;
    /// Готовый спектр излучения (компоненты).
    ///
    /// Если список задан, он полностью определяет излучение расчёта: теория,
    /// поиск фаз и уточнение получают один и тот же набор компонент. Если
    /// список пуст, спектр собирается из wavelength_A / doublet /
    /// doublet_ratio / wavelength2_A.
    std::vector<SpectrumComponent> spectrum;
};

/// Одно отражение теоретического паттерна.
///
/// Для дублета Kα1/Kα2 одно отражение даёт две записи: component = 0 (Kα1)
/// и component = 1 (Kα2). Обе записи описывают один hkl с общей площадью:
/// сумма их area равна площади одиночной линии, а intensity поделены в
/// отношении компонент (Kα2 : Kα1 = doublet_ratio).
struct TheoryReflection {
    int h = 0, k = 0, l = 0;
    double d_A = 0.0;
    double two_theta_deg = 0.0;
    double intensity = 0.0;          ///< относительная интенсивность, % (0…100)
    bool systematic_absent = false;  ///< отражение погашено систематически
    // --- расширения (необязательные; ядро ими пользуется) ---
    int component = 0;      ///< компонент излучения: 0 — Kα1, 1 — Kα2
    double area = 0.0;      ///< интегральная площадь компонента (условные единицы)
    int multiplicity = 1;   ///< число плоскостей в семействе отражения
};

/// Результат теоретического расчёта.
struct TheoryResult {
    std::vector<TheoryReflection> reflections;   ///< разрешённые линии (штриховая диаграмма)
    std::vector<double> profile;         ///< непрерывный профиль (интенсивность по сетке)
    std::vector<double> two_theta_deg;   ///< сетка профиля
    double wavelength_A = 0.0;
    std::string mode;                    ///< "formula_group_cell" | "structure"
    std::string structure_provenance;    ///< откуда взята структура и что изменено
    std::vector<std::string> assumptions;/// допущения модели (например, распределение катионов по позициям)
    std::vector<std::string> warnings;
    bool ok = false;
    std::string error;
    // --- расширения (необязательные) ---
    std::vector<TheoryReflection> absent_reflections;  ///< семейства, погашенные систематически
    int space_group_number = 0;      ///< номер пространственной группы
    std::string space_group_symbol;  ///< символ группы (символ Холла–Мaatена)
    std::string space_group_label;   ///< подпись установки
    std::string crystal_system;      ///< "hexagonal", "cubic" …
    std::string centering;           ///< тип центрировки (P, F, R …)
    Cell cell;                       ///< параметры ячейки, по которым считали
    double molar_mass = 0.0;         ///< молярная масса формулы, г/моль
    double volume_A3 = 0.0;          ///< объём ячейки, Å³
    int z = 0;                       ///< число формульных единиц в ячейке
    double doublet_ratio = 0.0;      ///< отношение интенсивностей Kα2 : Kα1 (0 — без дублета)
    double wavelength2_A = 0.0;      ///< длина волны второй компоненты (0 — без дублета)
    /// Спектр, по которому считан результат (компоненты излучения).
    std::vector<SpectrumComponent> spectrum;
    /// Пояснение по излучению: откуда взяты длины волн и отношения.
    std::string radiation_note;
};

/// Теоретический расчёт по запросу.
///
/// Расчёт не бросает исключений: при проблемах заполнены error и warnings,
/// а ok = false.
TheoryResult calculateTheory(const TheoryRequest& request);

/// Список встроенных шаблонов структур: ключ и название.
/// Ключ передаётся в TheoryRequest::structure_template.
std::vector<std::pair<std::string, std::string>> theoryStructureTemplates();

/// Спектр излучения по запросу.
///
/// Если в запросе задан готовый список компонент, он возвращается без
/// изменений — это и есть «один источник излучения» для теории, поиска фаз
/// и уточнения. Иначе спектр собирается из wavelength_A, doublet,
/// doublet_ratio и wavelength2_A.
/// @param request запрос теоретического расчёта
/// @param note    пояснение по излучению (что взято и откуда)
std::vector<SpectrumComponent> theorySpectrum(const TheoryRequest& request,
                                               std::string& note);

}  // namespace xrd
