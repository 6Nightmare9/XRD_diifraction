/**
 * @file quantify.cpp
 * @brief Количественный анализ по Хиллу–Хоуарду.
 *
 * Формула и формулировки причин — как в эталонном Python-конвейере
 * (xrdtoolkit/analyze.py, функция quantify): w_i ∝ S_i / RIR_i.
 */

#include "xrd/quantify.hpp"

#include <algorithm>
#include <cmath>

namespace xrd {

namespace {
/// Причина для фазы без коэффициента рассеяния.
const char* kMissingRirReason =
    "в базе эталонов нет коэффициента рассеяния (I/Ic) для этой фазы — её "
    "массовая доля недоступна; коэффициент можно добавить из POW COD или "
    "рассчитать по структуре";
}  // namespace

Quantification quantifyPhases(const std::vector<ReferencePhase>& phases,
                              const std::vector<PhaseFit>& fits) {
    Quantification result;
    result.denominator_definition =
        "сумма включённых кристаллических фаз (с известным коэффициентом "
        "рассеяния)";
    result.basis =
        "Хилл—Хоуард: w_i ∝ S_i / RIR_i, где RIR — коэффициент рассеяния "
        "в соглашении I/Ic (корунд = 100)";
    // База нормировки коэффициента рассеяния: I/Ic относительно корунда.
    result.rir_basis = "I/Ic, корунд = 100";

    std::vector<std::string> missing_rir;
    std::vector<std::string> rir_sources;   // переносится в результат в конце

    for (std::size_t i = 0; i < phases.size(); ++i) {
        const ReferencePhase& phase = phases[i];
        PhaseQuantity row;
        row.phase_id = phase.phase_id;
        row.name = phase.name;
        // масштабный коэффициент — из сводки уточнения
        for (std::size_t k = 0; k < fits.size(); ++k) {
            if (fits[k].phase_id != phase.phase_id) continue;
            row.scale = fits[k].scale_factor;
            row.has_scale = fits[k].has_scale_factor;
            break;
        }
        // Причина недоступности берётся из модели, если она там указана:
        // пустое значение — это «коэффициента нет», а не «файл сломан».
        row.reason = phase.rir_reason;
        if (phase.has_rir && phase.rir > 0.0) {
            row.rir = phase.rir;
            row.has_rir = true;
            // Источник коэффициента рассеяния не выдумывается: если он не
            // указан, в списке источников его не будет (как в эталонном
            // Python-конвейере, где пустой rir_source просто не попадает в набор).
            row.rir_source = phase.rir_source;
            row.has_rir_source = !phase.rir_source.empty();
            if (!phase.rir_source.empty()) rir_sources.push_back(phase.rir_source);
        }
        result.phases.push_back(row);
    }

    double denominator = 0.0;
    for (std::size_t i = 0; i < result.phases.size(); ++i) {
        PhaseQuantity& row = result.phases[i];
        if (!row.has_rir) {
            row.status = "unavailable";
            if (row.reason.empty()) row.reason = kMissingRirReason;
            missing_rir.push_back(row.phase_id);
            continue;
        }
        row.status = "pending";
        denominator += row.scale / row.rir;
    }
    result.denominator = denominator;
    // Полнота калибровки: массовая доля в образце определяется только если
    // коэффициент рассеяния известен у ВСЕХ включённых фаз. Иначе доля
    // одной калиброванной фазы выдавалась бы за 100 % образца, что неверно.
    const bool complete = missing_rir.empty();

    for (std::size_t i = 0; i < result.phases.size(); ++i) {
        PhaseQuantity& row = result.phases[i];
        if (row.status != "pending") continue;
        if (denominator > 0.0) {
            row.w_percent_known_only = 100.0 * (row.scale / row.rir) / denominator;
            row.has_w_known_only = true;
            if (complete) {
                row.w_percent = row.w_percent_known_only;
                row.has_w = true;
                row.status = "ok";
            } else {
                row.status = "unavailable";
                row.reason =
                    "доля в образце не определена: коэффициент рассеяния "
                    "(I/Ic) известен не у всех фаз, нормировка по образцу "
                    "невозможна; показана только доля среди калиброванных фаз";
            }
        } else {
            row.status = "unavailable";
            row.reason = "нулевой знаменатель нормировки — доли не определены";
        }
    }

    if (!missing_rir.empty()) {
        std::string note =
            "массовые доли в образце не определены: коэффициент рассеяния "
            "(I/Ic) отсутствует у фаз ";
        for (std::size_t i = 0; i < missing_rir.size(); ++i) {
            if (i > 0) note += ", ";
            note += missing_rir[i];
        }
        note +=
            ". Для калиброванных фаз показана только доля среди фаз с "
            "известным коэффициентом (w_percent_known_only) — это НЕ доля в "
            "образце. Чтобы получить доли в образце, нужен коэффициент "
            "рассеяния каждой включённой фазы (например, из POW COD) или "
            "валидная модель количественного анализа";
        result.notes.push_back(note);
        result.complete = false;
        result.denominator_definition =
            "сумма фаз с известным коэффициентом рассеяния (доли в образце "
            "не нормированы)";
    }
    std::sort(rir_sources.begin(), rir_sources.end());
    rir_sources.erase(std::unique(rir_sources.begin(), rir_sources.end()), rir_sources.end());
    if (rir_sources.size() > 1) {
        std::string note = "коэффициенты рассеяния взяты из разных источников (";
        for (std::size_t i = 0; i < rir_sources.size(); ++i) {
            if (i > 0) note += ", ";
            note += rir_sources[i];
        }
        note += "): их абсолютные масштабы могут различаться, результат следует "
                "считать ориентировочным";
        result.notes.push_back(note);
    }
    result.rir_sources = rir_sources;
    return result;
}

}  // namespace xrd
