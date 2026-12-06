#pragma once

// Слой отображения наблюдаемых групп.
//
// Общий контракт (docs/CONTRACT_GROUPS_RU.md) различает три сущности:
// наблюдаемую группу (что измерено), компоненту модели внутри группы (чем
// программа предлагает описать группу) и решение по группе с причиной.
//
// Типы ObservedGroup и GroupComponent реализует исполнитель B в ядре
// (core/include/xrd/analysis_types.hpp). Пока их нет в этом worktree, слой
// отображения собирает группы из УЖЕ доступного API ядра:
//
//   * xrd::CurveComponent      — компоненты совместной подгонки по всей
//     кривой (xrd::fitEmpiricalCurve): центр, высота, FWHM, площадь,
//     источник параметров и признак неоднозначности с причиной;
//   * xrd::Peak                — наблюдаемые пики (ядро ищет их по I_smooth);
//   * xrd::ProfileComputation  — единый результат расчёта: I_corr, I_smooth,
//     I_fit, остатки и качество.
//
// Ничего не пересчитывается: слой отображения только читает числа ядра и
// сопоставляет их с наблюдаемыми максимумами.
//
// ТОЧКА ПОДКЛЮЧЕНИЯ. Функция adaptCoreGroups() — единственное место, где
// типы ядра сопоставляются с типами отображения. Она устроена так, что как
// только в xrd::ProfileComputation появится поле groups (тип
// xrd::ObservedGroup от исполнителя B), слой отображения начнёт брать группы
// прямо из ядра: поля контракта совпадают по именам и смыслу один в один,
// поэтому переключение происходит без правок остального кода. Пока поля нет,
// группы собираются из компонент совместной подгонки.
//
// Спектральная связь (Kα1/Kα2) — по контракту: спектральные компоненты
// одного отражения связаны общим reflection_id и нормированы отношением
// spectral_ratio и НЕ считаются независимыми свидетельствами. Положения
// спектральных линий считает ядро (xrd::dSpacing, xrd::twoThetaBragg), окно
// только сопоставляет их с компонентами групп.

#include <cstddef>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "xrd/full_curve.hpp"
#include "xrd/peaks.hpp"
#include "xrd/profile.hpp"
#include "xrd/spectrum.hpp"

namespace xrdqt {

/// Компонента модели внутри группы.
///
/// Поля повторяют контракт GroupComponent (docs/CONTRACT_GROUPS_RU.md)
/// один в один: имена и смысл менять нельзя.
struct GroupComponentView {
    std::string id;                 ///< устойчивый идентификатор компоненты
    double two_theta_deg = 0.0;     ///< центр компоненты, ° 2θ
    double height = 0.0;            ///< высота, counts
    double fwhm_deg = 0.0;          ///< ширина на половине высоты, ° 2θ
    double area = 0.0;              ///< интегральная площадь, counts·° 2θ
    std::string parameter_source;   ///< "detected" | "initial" | "manual" | "spectral"
    bool reliable = true;           ///< индивидуальные параметры определены надёжно
    std::string reliability_reason; ///< почему ненадёжно (пусто — надёжно)
    std::string reflection_id;      ///< общее для спектральных компонент одного hkl
    std::string spectral_component; ///< "Kalpha1" | "Kalpha2" | "" (не спектральная)
    double spectral_ratio = 0.0;    ///< I(λ₂)/I(λ₁) для спектральных компонент
    std::string phase_id;           ///< фаза-кандидат (если компонента отнесена к фазе)
    std::vector<int> hkl;           ///< кристаллографическое отражение
};

/// Наблюдаемая группа на экспериментальной сетке.
///
/// Поля повторяют контракт ObservedGroup (docs/CONTRACT_GROUPS_RU.md)
/// один в один: имена и смысл менять нельзя.
struct ObservedGroupView {
    std::size_t index = 0;               ///< номер группы в порядке 2θ
    double two_theta_deg = 0.0;          ///< центр наблюдаемого максимума
    double intensity = 0.0;              ///< высота наблюдаемого максимума, counts
    double fwhm_deg = 0.0;               ///< наблюдаемая ширина, ° 2θ
    std::size_t first_point = 0;         ///< индекс первой точки группы
    std::size_t last_point = 0;          ///< индекс последней точки группы
    std::vector<std::size_t> points;     ///< точки группы на полной сетке
    std::vector<GroupComponentView> components;  ///< предложенные компоненты модели
    std::string chosen_model;            ///< "single" | "extended"
    std::string alternative_model;       ///< альтернатива, если рассматривалась
    std::string decision_reason;         ///< почему принята именно эта модель
    bool ambiguous = false;              ///< индивидуальные параметры неоднозначны
    std::string ambiguity_reason;
    double total_area = 0.0;             ///< суммарная площадь группы (устойчивая)
    double total_area_uncertainty = 0.0; ///< неопределённость суммарной площади
};

/// Положение спектральной линии отражения (для связи Kα1/Kα2).
///
/// Положение считает ядро (xrd::dSpacing + xrd::twoThetaBragg по спектру
/// излучения образца); слой отображения только сопоставляет линии с
/// компонентами групп.
struct SpectralLine {
    std::string reflection_id;      ///< устойчивый идентификатор отражения
    std::string phase_id;           ///< фаза-владелец отражения
    std::vector<int> hkl;           ///< индексы отражения
    std::size_t spectral_index = 0; ///< индекс компоненты спектра излучения
    std::string spectral_component; ///< "Kalpha1" | "Kalpha2" | ""
    double two_theta_deg = 0.0;     ///< положение линии, ° 2θ
    double ratio = 0.0;             ///< I(λ₂)/I(λ₁) для этой линии
};

/// Исходные данные для сборки групп.
///
/// Это числа, посчитанные ядром: слой отображения ничего не пересчитывает,
/// а только сопоставляет.
struct GroupSource {
    /// Компоненты совместной подгонки (xrd::CurveComponent).
    std::vector<xrd::CurveComponent> components;
    /// Наблюдаемые пики, найденные ядром по I_smooth.
    std::vector<xrd::Peak> peaks;
    /// Сетка 2θ (полная, без учёта маски).
    std::vector<double> x;
    /// Сигнал за вычетом фона I_corr (по полной сетке).
    std::vector<double> corrected;
    /// Спектральные линии отражений активных фаз (если фазы приняты).
    std::vector<SpectralLine> spectral_lines;
};

/// Решение по группе одним словом (для подписи в интерфейсе).
///
/// * "одна компонента" — данных достаточно для одной компоненты;
/// * "несколько компонент" — максимум описан несколькими различимыми
///   компонентами;
/// * "неоднозначно" — форма сложнее одиночной, но индивидуальные параметры
///   неоднозначны.
std::string groupDecisionKey(const ObservedGroupView& group);

/// Подпись решения по группе на русском.
std::string groupDecisionLabel(const ObservedGroupView& group);

/// Подпись принятой модели: "одна компонента" или "несколько компонент".
std::string groupModelLabel(const std::string& chosen_model);

/// Собирает наблюдаемые группы из результатов ядра.
///
/// Группы строятся по компонентам совместной подгонки: компоненты, которые
/// перекрываются (критерий ядра: расстояние между центрами меньше суммы
/// половин ширин), относятся к одному наблюдаемому максимуму. Признак
/// «неоднозначно» и причина неоднозначности берутся из ядра: оно помечает
/// компоненты с вырожденной ковариационной матрицей и перекрывающиеся
/// компоненты.
std::vector<ObservedGroupView> buildObservedGroups(const GroupSource& source);


/// Признак наличия у результата расчёта поля groups.
///
/// Проверка сделана через void_t: проект собирается как C++17, где
/// выражения requires ещё недоступны. Поле groups появится в ядре вместе с
/// типом xrd::ObservedGroup (исполнитель B) — и тогда слой отображения
/// начнёт брать группы прямо из результата расчёта.
template <typename Computation, typename = void>
struct HasCoreGroups : std::false_type {};

template <typename Computation>
struct HasCoreGroups<
    Computation,
    std::void_t<decltype(std::declval<const Computation&>().groups.size())>>
    : std::true_type {};

/// ТОЧКА ПОДКЛЮЧЕНИЯ к типам исполнителя B.
///
/// Если в xrd::ProfileComputation появится поле groups (тип
/// xrd::ObservedGroup), группы берутся прямо из него. Пока такого поля нет,
/// берутся компоненты совместной подгонки, и группы собираются функцией
/// buildObservedGroups().
///
/// Шаблон параметризован намеренно: непроверяемая ветка в шаблоне не
/// инстанцируется, поэтому окно собирается и без типов исполнителя B.
template <typename Computation>
std::vector<ObservedGroupView> adaptCoreGroups(const Computation& computation,
                                                const GroupSource& fallback) {
    if constexpr (HasCoreGroups<Computation>::value) {
        // Ядро отдаёт готовые группы: сопоставляем их по контракту.
        std::vector<ObservedGroupView> out;
        for (const auto& core_group : computation.groups) {
            ObservedGroupView group;
            group.index = static_cast<std::size_t>(core_group.index);
            group.two_theta_deg = core_group.two_theta_deg;
            group.intensity = core_group.intensity;
            group.fwhm_deg = core_group.fwhm_deg;
            group.first_point = core_group.first_point;
            group.last_point = core_group.last_point;
            group.points = core_group.points;
            group.chosen_model = core_group.chosen_model;
            group.alternative_model = core_group.alternative_model;
            group.decision_reason = core_group.decision_reason;
            group.ambiguous = core_group.ambiguous;
            group.ambiguity_reason = core_group.ambiguity_reason;
            group.total_area = core_group.total_area;
            group.total_area_uncertainty = core_group.total_area_uncertainty;
            for (const auto& core_component : core_group.components) {
                GroupComponentView component;
                component.id = core_component.id;
                component.two_theta_deg = core_component.two_theta_deg;
                component.height = core_component.height;
                component.fwhm_deg = core_component.fwhm_deg;
                component.area = core_component.area;
                component.parameter_source = core_component.parameter_source;
                component.reliable = core_component.reliable;
                component.reliability_reason = core_component.reliability_reason;
                component.reflection_id = core_component.reflection_id;
                component.spectral_component = core_component.spectral_component;
                component.spectral_ratio = core_component.spectral_ratio;
                component.phase_id = core_component.phase_id;
                component.hkl = core_component.hkl;
                group.components.push_back(component);
            }
            out.push_back(group);
        }
        return out;
    } else {
        // Типов исполнителя B в этом worktree ещё нет: группы собираются
        // из компонент совместной подгонки.
        (void)computation;
        return buildObservedGroups(fallback);
    }
}

}  // namespace xrdqt
