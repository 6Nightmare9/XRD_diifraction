#pragma once

// ---------------------------------------------------------------------------
// Количественный анализ по Хиллу–Хоуарду.
//
// Массовая доля фазы в сумме включённых кристаллических фаз:
//
//     w_i = (S_i / RIR_i) / Σ_j (S_j / RIR_j)
//
// Здесь S_i — масштабный коэффициент фазы (подгонка рассчитанных
// интегральных площадей к эталонным интенсивностям, нормированным на 100
// внутри фазы), а RIR_i — коэффициент рассеяния фазы в соглашении I/Ic
// (корунд = 100): это рассеивающая способность фазы на единицу массы, и
// именно она связывает наблюдаемую интенсивность с массовой долей.
//
// Формула S_i / RIR_i верна при любом RIR, заданном относительно корундума:
// общий множитель в знаменателе сокращается. Значение RIR должно быть
// именно коэффициентом рассеяния *между* фазами; относительные интенсивности
// внутри одной фазы для этого не годятся.
//
// Если коэффициент рассеяния фазы неизвестен, её массовая доля не
// определяется: значение — null с конкретной причиной, а нормировка идёт
// по сумме фаз с известным коэффициентом.
// ---------------------------------------------------------------------------

#include <string>
#include <vector>

#include "xrd/engine.hpp"

namespace xrd {

/// Массовая доля одной фазы.
struct PhaseQuantity {
    std::string phase_id;
    std::string name;
    double scale = 0.0;          ///< масштабный коэффициент S_i
    bool has_scale = false;
    double rir = 0.0;            ///< коэффициент рассеяния (I/Ic)
    bool has_rir = false;
    std::string rir_source;      ///< источник коэффициента («structure», «powcod»)
    bool has_rir_source = false;  ///< указан ли источник коэффициента рассеяния
    bool has_w = false;          ///< определена ли массовая доля
    double w_percent = 0.0;      ///< массовая доля, %
    std::string status;          ///< «ok» или «unavailable»
    std::string reason;          ///< причина, если доля недоступна
};

/// Итог количественного анализа.
struct Quantification {
    std::string mode = "rir";
    std::string measure = "area";
    std::string scale_fit = "least_squares";
    double denominator = 0.0;
    std::string denominator_definition;
    std::string basis;
    /// База нормировки коэффициента рассеяния: «I/Ic, корунд = 100».
    std::string rir_basis = "I/Ic, корунд = 100";
    bool complete = true;        ///< у всех фаз известен коэффициент рассеяния
    std::vector<PhaseQuantity> phases;
    std::vector<std::string> notes;
    std::vector<std::string> rir_sources;  ///< источники коэффициентов рассеяния
};

/// Считает массовые доли по набору фаз и результату уточнения.
///
/// @param phases  эталонные фазы (нужны коэффициент рассеяния и эталонные
///                интенсивности)
/// @param fits    сводка уточнения по фазам (масштабный коэффициент S_i)
Quantification quantifyPhases(const std::vector<ReferencePhase>& phases,
                              const std::vector<PhaseFit>& fits);

}  // namespace xrd
