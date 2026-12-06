#pragma once

// ---------------------------------------------------------------------------
// Ранжирование кандидатов и последовательное уточнение многофазного набора.
//
// Роль модуля: решить, какие фазы добавлять в уточнение, и после каждого
// добавления заново оценить оставшиеся кандидаты. Логика решения (пороги
// улучшения Rwp, число уникальных совпадений, формулировки причин и порядок
// в списке) живёт здесь в единственном экземпляре: и окно, и командная
// строка обращаются к этим функциям, поэтому формула не может разойтись
// между путями.
//
// Состояние измерения — одна структура FitInput. Пробная подгонка кандидата
// и итоговое уточнение берут из неё одни и те же интенсивности, маску, фон,
// ручные пики, спектр и веса, поэтому Rwp пробной подгонки и Rwp итогового
// уточнения считаются в одной шкале.
//
// Для фоновых задач окна состояние несёт идентификатор образца и ревизию
// настроек: результат, пришедший после правки настроек, не должен затирать
// актуальный (см. Bridge::isCurrent).
// ---------------------------------------------------------------------------

#include <string>
#include <vector>

#include "xrd/analysis_types.hpp"
#include "xrd/engine.hpp"
#include "xrd/peaks.hpp"
#include "xrd/spectrum.hpp"

namespace xrd {

/// Пороги решения при ранжировании.
struct RankingPolicy {
    /// Минимальное улучшение Rwp для рекомендации, процентные пункты.
    double min_delta_rwp_percent_points = 1.0;
    /// Минимальное число независимых свидетельств: РАЗНЫХ экспериментальных
    /// пиков, впервые объяснённых кандидатом относительно активной модели.
    /// Число совпавших теоретических отражений порогом не является: два
    /// hkl, попавшие в один пик, — одно свидетельство, а не два.
    int min_exclusive_matches = 2;
    /// Максимальное различие улучшений Rwp (п.п.), при котором два кандидата
    /// считаются НЕРАЗЛИЧИМЫМИ: тогда ни один из них не помечается
    /// «recommended», оба получают решение «ambiguous» с указанием партнёра.
    double ambiguity_delta_rwp_percent_points = 0.25;
};

/// Что даёт добавление кандидата в уточнение.
struct PhaseSuggestion {
    std::string phase_id;
    std::string name;
    /// Решение: recommended | ambiguous | rejected | active | excluded.
    std::string decision;
    /// Причина решения — показывается и для рекомендованных, и для отклонённых.
    std::string decision_reason;
    /// Причина исключения (если кандидат исключён из сопоставления).
    std::string exclusion_reason;
    /// Rwp активного набора до добавления кандидата.
    double rwp_before = 0.0;
    /// Rwp совместной подгонки «активные фазы + кандидат».
    double rwp_after = 0.0;
    /// Изменение Rwp (доли единицы).
    double delta_rwp = 0.0;
    /// Изменение Rwp в процентных пунктах.
    double delta_rwp_percent_points = 0.0;
    /// Rwp базовой модели «только фон».
    double rwp_base = 0.0;
    /// Совпадений линий фазы с пиками образца (число совпавших
    /// теоретических отражений; два hkl, попавшие в один пик, дают здесь 2).
    int n_matched = 0;
    /// Число совпавших теоретических отражений (явное имя n_matched).
    int n_matched_reflections = 0;
    /// Число РАЗНЫХ экспериментальных пиков, с которыми сопоставлены
    /// отражения фазы.
    int n_matched_peaks = 0;
    /// Число независимых свидетельств (историческое имя n_exclusive) —
    /// равно n_newly_explained: решение принимается по этому числу.
    int n_exclusive = 0;
    /// Пиков, впервые объяснённых этой фазой (число независимых
    /// свидетельств в пользу фазы).
    int n_newly_explained = 0;
    /// Сильные эталонные линии без наблюдаемого соответствия.
    std::vector<UnmatchedRef> unmatched_ref;
    /// Наблюдаемые пики, не объяснённые ни активными фазами, ни кандидатом.
    std::vector<UnmatchedObs> unmatched_obs;
    // --- карточка кандидата: РАЗНЫЕ счётчики ---
    /// Источник структуры фазы (путь к CIF).
    std::string source;
    /// Ожидаемые линии эталона в измеренном диапазоне 2θ (все линии).
    int n_expected_lines = 0;
    /// Из них — сильные (интенсивность выше порога output_threshold).
    int n_expected_strong_lines = 0;
    /// Сильные линии эталона без наблюдаемого пика.
    int n_unmatched_ref = 0;
    /// Наблюдаемые пики без объяснения.
    int n_unmatched_obs = 0;
    /// Совпавшие линии эталона (положение, отклонение, интенсивность).
    std::vector<MatchedRef> matched_ref;
    /// Кандидаты, неразличимые по улучшению Rwp (пусто — различим).
    std::string ambiguous_with;
};

/// Результат переоценки кандидатов под текущим активным набором.
struct RankingSession {
    /// Была ли посчитана подгонка активного набора.
    bool has_active_fit = false;
    /// Rwp активного набора (до добавления кандидата).
    double rwp_active = 0.0;
    /// Rwp базовой модели «только фон».
    double rwp_base = 0.0;
    /// Предложения по кандидатам (порядок как в отчёте о ранжировании).
    std::vector<PhaseSuggestion> suggestions;
    /// Есть ли кандидат, проходящий правило остановки (его можно добавлять).
    bool has_recommended = false;
    /// Текст правила остановки: какие условия проверены и что решило.
    std::string stop_rule;
};

/// Массовая доля фазы (результат количественного анализа).
struct PhaseMassFraction {
    std::string phase_id;
    double w_percent = 0.0;
    bool has_w = false;
    std::string status;
    std::string reason;
};

/// Свойства фазы активного набора.
struct PhaseProperties {
    std::string phase_id;
    std::string name;
    /// Ячейка фазы (уточнённая, если уточнение уже выполнялось).
    Cell cell;
    /// Объём ячейки, Å³ (0 — неизвестен).
    double cell_volume_A3 = 0.0;
    /// Численная определимость: доля подтверждённых сильных линий (0…1).
    /// Отрицательное значение — определимость неизвестна.
    double quantifiable = -1.0;
    /// Подтверждённых линий фазы.
    int n_matched = 0;
    /// Сильных линий эталона (по которым считается определимость).
    int n_strong_lines = 0;
    /// Вклад фазы в профиль: доля площади её пиков, %.
    double contribution_percent = 0.0;
    /// Известен ли вклад.
    bool has_contribution = false;
    /// Массовая доля фазы, %.
    double mass_percent = 0.0;
    /// Определена ли массовая доля.
    bool has_mass = false;
    /// Статус количественного анализа (пусто — анализ не выполнялся).
    std::string mass_status;
    /// Причина, по которой доля недоступна.
    std::string mass_reason;
    // --- уточняемые параметры фазы (этап 6) ---
    /// Независимые параметры решётки фазы (что уточняется при включённом
    /// уточнении ячейки).
    std::vector<std::string> cell_parameters;
    /// Уточнялась ли ячейка в этом прогоне.
    bool cell_refined = false;
    /// Параметры решётки, которые уточнялись в этом прогоне (пусто —
    /// ячейка зафиксирована). Это НЕ то же самое, что cell_parameters:
    /// cell_parameters — что уточняется при включённом уточнении, а здесь
    /// только то, что действительно уточнялось.
    std::vector<std::string> refined_cell_parameters;
    /// Параметры решётки, зафиксированные симметрией (заданы соотношением
    /// симметрии системы).
    std::vector<std::string> symmetry_fixed_cell_parameters;
    /// Параметры решётки, зафиксированные пользователем (уточнение ячейки
    /// выключено).
    std::vector<std::string> user_fixed_cell_parameters;
    /// Параметры решётки, зафиксированные спецификацией фазы в модели.
    std::vector<std::string> phase_spec_fixed_cell_parameters;
    /// Ограничения симметрии, приложенные к ячейке фазы.
    std::vector<std::string> symmetry_constraints;
    /// Откуда взяты начальные значения параметров (CIF, эталон, ручной ввод).
    std::string initial_values_source;
    /// Параметры, которые данные не позволяют устойчиво уточнить.
    std::vector<std::string> unstable_parameters;
    /// Причина, по которой параметры неустойчивы.
    std::string unstable_reason;
    /// Подробности по каждому параметру решётки (все шесть): начальное и
    /// конечное значения, фактический статус (refined / fixed / unstable)
    /// и причина.
    std::vector<CellParameterResult> cell_parameter_details;
    /// Число отражений фазы в модели (не число уточняемых параметров).
    int n_reflections = 0;
    /// Число параметров решётки фазы, которые уточнялись в прогоне.
    int n_refined_parameters = 0;
};

namespace ranking {

/// Правило остановки последовательного подбора фаз.
///
/// Проверяются четыре условия (текст правила — в поле text):
///   1) улучшение Rwp при совместной пробной подгонке не меньше порога;
///   2) улучшение положительно (совместная подгонка не ухудшила модель);
///   3) есть не меньше min_exclusive_matches РАЗНЫХ экспериментальных пиков,
///      которые впервые объяснены ТОЛЬКО этим кандидатом (иначе улучшение
///      получено перераспределением площади перекрывающихся линий);
///   4) кандидат не неразличим с другим кандидатом, прошедшим пороги.
/// Когда таких кандидатов нет — подбор останавливается: дальнейшее добавление
/// фаз улучшение не подтверждает.
struct StopRule {
    /// Текст правила: какие условия проверяются.
    std::string text;
    /// Есть ли кандидат, который можно добавить в уточнение.
    bool has_recommended = false;
    /// Причина остановки (пусто — подбор можно продолжать).
    std::string reason;
};

/// Правило остановки по оценкам кандидатов.
StopRule stopRule(const std::vector<CandidateEvaluation>& evaluations,
                  const RankingPolicy& policy);

/// Ранжирование кандидатов по пробной подгонке.
///
/// Логика перенесена из engine.cpp без изменения формул: для каждого
/// кандидата выполняется совместная подгонка «активные фазы + кандидат» при
/// одинаковых маске, диапазоне 2θ, модели фона, спектре и схеме весов;
/// результаты сортируются по решению, затем по улучшению Rwp.
///
/// @param min_delta_rwp_percent_points минимальное улучшение Rwp (п.п.)
/// @param min_exclusive_matches        минимальное число независимых
///                                      свидетельств (разных новых пиков)
/// @param unmatched_ref                (необязательно) сильные эталонные линии без наблюдаемого соответствия
/// @param unmatched_obs                (необязательно) наблюдаемые пики без объяснения
/// @param options                      (необязательно) фон, пики и веса состояния
/// @param ambiguity_delta_rwp_percent_points порог неразличимости кандидатов, п.п.
std::vector<CandidateEvaluation> rankCandidates(
    const std::vector<double>& x,
    const std::vector<double>& y,
    const std::vector<ReferencePhase>& active,
    const std::vector<ReferencePhase>& candidates,
    const std::vector<SpectrumComponent>& spectrum,
    const RefineConfig& cfg,
    const std::vector<double>* sigma = nullptr,
    double min_delta_rwp_percent_points = 1.0,
    int min_exclusive_matches = 2,
    std::vector<std::vector<UnmatchedRef>>* unmatched_ref = nullptr,
    std::vector<std::vector<UnmatchedObs>>* unmatched_obs = nullptr,
    const TrialOptions& options = TrialOptions(),
    double ambiguity_delta_rwp_percent_points = 0.25);

/// Rwp базовой модели «только фон».
///
/// Реализация осталась в engine.cpp рядом с расчётом остаточного фона:
/// она опирается на базис Лежандра и решатель линейных систем движка.
double backgroundOnlyRwp(const std::vector<double>& x,
                         const std::vector<double>& y,
                         const std::vector<double>& weights,
                         const std::vector<double>& background_offset,
                         const RefineConfig& cfg);

/// Подгонка из состояния измерения.
///
/// Использует тот же срез данных, маску, фон, спектр и схему весов, что и
/// пробная оценка кандидатов, поэтому Rwp обоих расчётов в одной шкале.
RefineResult fit(const FitInput& input, const std::vector<ReferencePhase>& phases);

/// Переоценка кандидатов под текущим активным набором.
///
/// @param input       состояние измерения (одно для всех кандидатов)
/// @param active      активные фазы (уже добавленные в уточнение)
/// @param candidates  кандидаты, которые оцениваются заново
/// @param policy      пороги решения
/// @param active_fit  (необязательно) уже посчитанная подгонка активного
///                    набора — чтобы не считать её второй раз
RankingSession rankWithFitInput(const FitInput& input,
                                const std::vector<ReferencePhase>& active,
                                const std::vector<ReferencePhase>& candidates,
                                const RankingPolicy& policy = RankingPolicy(),
                                const RefineResult* active_fit = nullptr);

/// Последовательное уточнение: совместная подгонка активного набора и
/// повторная оценка оставшихся кандидатов под него.
///
/// Именно это происходит после того, как пользователь добавил фазу:
/// активный набор уточняется совместно, а оставшиеся кандидаты оцениваются
/// заново — с новым Rwp до, новым улучшением и новыми совпадениями.
struct SequentialResult {
    /// Удалось ли посчитать совместную подгонку активного набора.
    bool has_fit = false;
    /// Совместная подгонка активного набора.
    RefineResult fit;
    /// Переоценённые кандидаты.
    RankingSession session;
    /// Свойства активных фаз (ячейка, объём, определимость, вклад, доля).
    std::vector<PhaseProperties> properties;
};

SequentialResult refineActiveSet(const FitInput& input,
                                  const std::vector<ReferencePhase>& active,
                                  const std::vector<ReferencePhase>& candidates,
                                  const std::vector<PhaseMassFraction>& masses = {},
                                  const RankingPolicy& policy = RankingPolicy());

/// Свойства активных фаз: ячейка, объём, численная определимость, вклад
/// в профиль и массовая доля.
std::vector<PhaseProperties> phaseProperties(const FitInput& input,
                                              const std::vector<ReferencePhase>& active,
                                              const RefineResult& refinement,
                                              const std::vector<PhaseMassFraction>& masses = {});

}  // namespace ranking
}  // namespace xrd
