/**
 * @file test_quantify.cpp
 * @brief Проверки поглощения (NIST XCOM) и количественного анализа.
 *
 * Проверяются: массовый коэффициент поглощения элемента и вещества,
 * поправочный множитель поглощения и формула Хилла–Хоуарда для массовых
 * долей (включая случай, когда коэффициент рассеяния фазы неизвестен).
 */

#include "test_main.hpp"

#include "xrd/absorption.hpp"
#include "xrd/quantify.hpp"

#include <cmath>

namespace {

/// Опорное значение NIST: μ/ρ алюминия при 8 кэВ, см²/г.
constexpr double kAlMuAt8KeV = 50.33;
/// Опорное значение NIST: μ/ρ кислорода при 8 кэВ, см²/г.
constexpr double kOMuAt8KeV = 11.63;
/// Энергия Cu Kα для λ = 1,5406 Å, кэВ.
constexpr double kCuKAlphaKeV = 8.047786474957826;

}  // namespace

TEST(absorption_element_mu_over_rho) {
    CHECK_NEAR(xrd::muOverRho("Al", 8.0), kAlMuAt8KeV, 1e-6);
    CHECK_NEAR(xrd::muOverRho("O", 8.0), kOMuAt8KeV, 1e-2);
    CHECK(xrd::muOverRho("Al", 8.0) > xrd::muOverRho("O", 8.0));
    // интерполяция между узлами — логарифмическая
    const double between = xrd::muOverRho("Al", 9.0);
    CHECK(between < xrd::muOverRho("Al", 8.0));
    CHECK(between > xrd::muOverRho("Al", 10.0));
    // неизвестный элемент и некорректная энергия
    CHECK_NEAR(xrd::muOverRho("Xx", 8.0), 0.0, 1e-12);
    CHECK_NEAR(xrd::muOverRho("Al", -1.0), 0.0, 1e-12);
    CHECK(xrd::hasAttenuationData("Fe"));
    CHECK(!xrd::hasAttenuationData("Xx"));
    // перевод длины волны в энергию
    CHECK_NEAR(xrd::energyFromWavelength(1.5406), kCuKAlphaKeV, 1e-9);
}

TEST(absorption_phase_mu_over_rho) {
    // Al2O3 при Cu Kα: взвешивание по массовым долям элементов
    const double mu = xrd::phaseMuOverRho("Al2 O3", 1.5406);
    CHECK_NEAR(mu, 31.5559259, 1e-4);
    // поправка на поглощение: 1/(1+μ/ρ)
    CHECK_NEAR(xrd::absorptionCorrection(mu), 1.0 / (1.0 + mu), 1e-12);
    CHECK_NEAR(xrd::absorptionCorrection(0.0), 1.0, 1e-12);
    // неразборная формула
    CHECK_NEAR(xrd::phaseMuOverRho("Xx2", 1.5406), 0.0, 1e-12);
}

TEST(quantify_hill_howard_two_phases) {
    std::vector<xrd::ReferencePhase> phases;
    std::vector<xrd::PhaseFit> fits;

    xrd::ReferencePhase first;
    first.phase_id = "A";
    first.name = "Фаза A";
    first.rir = 100.0;
    first.has_rir = true;
    phases.push_back(first);

    xrd::ReferencePhase second;
    second.phase_id = "B";
    second.name = "Фаза B";
    second.rir = 200.0;
    second.has_rir = true;
    phases.push_back(second);

    xrd::PhaseFit fit_a;
    fit_a.phase_id = "A";
    fit_a.scale_factor = 10.0;
    fit_a.has_scale_factor = true;
    fits.push_back(fit_a);

    xrd::PhaseFit fit_b;
    fit_b.phase_id = "B";
    fit_b.scale_factor = 20.0;
    fit_b.has_scale_factor = true;
    fits.push_back(fit_b);

    const xrd::Quantification quant = xrd::quantifyPhases(phases, fits);
    CHECK_EQ(quant.phases.size(), static_cast<std::size_t>(2));
    // S_A/RIR_A = 0.1 и S_B/RIR_B = 0.1 → доли поровну
    if (quant.phases.size() == 2) {
        CHECK(quant.phases[0].has_w);
        CHECK(quant.phases[1].has_w);
        CHECK_NEAR(quant.phases[0].w_percent, 50.0, 1e-12);
        CHECK_NEAR(quant.phases[1].w_percent, 50.0, 1e-12);
        CHECK_NEAR(quant.phases[0].w_percent + quant.phases[1].w_percent, 100.0, 1e-12);
    }
    CHECK(quant.complete);
    CHECK_NEAR(quant.denominator, 0.2, 1e-12);
    CHECK(quant.notes.empty());
}

TEST(quantify_missing_rir_is_unavailable) {
    std::vector<xrd::ReferencePhase> phases;
    std::vector<xrd::PhaseFit> fits;

    xrd::ReferencePhase known;
    known.phase_id = "A";
    known.rir = 100.0;
    known.has_rir = true;
    phases.push_back(known);

    xrd::ReferencePhase unknown;
    unknown.phase_id = "B";
    phases.push_back(unknown);

    xrd::PhaseFit fit_a;
    fit_a.phase_id = "A";
    fit_a.scale_factor = 10.0;
    fit_a.has_scale_factor = true;
    fits.push_back(fit_a);

    xrd::PhaseFit fit_b;
    fit_b.phase_id = "B";
    fit_b.scale_factor = 10.0;
    fit_b.has_scale_factor = true;
    fits.push_back(fit_b);

    const xrd::Quantification quant = xrd::quantifyPhases(phases, fits);
    CHECK_EQ(quant.phases.size(), static_cast<std::size_t>(2));
    if (quant.phases.size() == 2) {
        // Калибрована только одна фаза: её доля в ОБРАЗЦЕ не определена —
        // нормировка шла бы только по калиброванным фазам. Поэтому 100 %
        // массы образца фаза A не получает (требование ТЗ, этап 6).
        CHECK(!quant.phases[0].has_w);
        CHECK_STR_EQ(quant.phases[0].status, "unavailable");
        CHECK(quant.phases[0].reason.find("не определена") != std::string::npos);
        // Показана только доля среди фаз с известным коэффициентом.
        CHECK(quant.phases[0].has_w_known_only);
        CHECK_NEAR(quant.phases[0].w_percent_known_only, 100.0, 1e-12);
        // у фазы без коэффициента рассеяния доля не определяется
        CHECK(!quant.phases[1].has_w);
        CHECK_STR_EQ(quant.phases[1].status, "unavailable");
        CHECK(!quant.phases[1].reason.empty());
    }
    CHECK(!quant.complete);
    CHECK_EQ(quant.notes.size(), static_cast<std::size_t>(1));
    CHECK(quant.notes[0].find("B") != std::string::npos);
}

TEST(quantify_zero_denominator) {
    std::vector<xrd::ReferencePhase> phases;
    std::vector<xrd::PhaseFit> fits;
    xrd::ReferencePhase phase;
    phase.phase_id = "A";
    phase.rir = 100.0;
    phase.has_rir = true;
    phases.push_back(phase);
    xrd::PhaseFit fit;
    fit.phase_id = "A";
    fit.scale_factor = 0.0;
    fit.has_scale_factor = true;
    fits.push_back(fit);

    const xrd::Quantification quant = xrd::quantifyPhases(phases, fits);
    CHECK_EQ(quant.phases.size(), static_cast<std::size_t>(1));
    if (quant.phases.size() == 1) {
        CHECK(!quant.phases[0].has_w);
        CHECK_STR_EQ(quant.phases[0].status, "unavailable");
        CHECK(quant.phases[0].reason.find("нулевой знаменатель") != std::string::npos);
    }
}

TEST(quantify_rir_source_is_not_invented) {
    std::vector<xrd::ReferencePhase> phases;
    std::vector<xrd::PhaseFit> fits;

    xrd::ReferencePhase from_table;
    from_table.phase_id = "A";
    from_table.rir = 100.0;
    from_table.has_rir = true;
    from_table.rir_source = "powcod";
    phases.push_back(from_table);

    xrd::ReferencePhase no_source;
    no_source.phase_id = "B";
    no_source.rir = 100.0;
    no_source.has_rir = true;   // коэффициент есть, источник не указан
    phases.push_back(no_source);

    xrd::PhaseFit fit_a;
    fit_a.phase_id = "A";
    fit_a.scale_factor = 10.0;
    fit_a.has_scale_factor = true;
    fits.push_back(fit_a);

    xrd::PhaseFit fit_b;
    fit_b.phase_id = "B";
    fit_b.scale_factor = 10.0;
    fit_b.has_scale_factor = true;
    fits.push_back(fit_b);

    const xrd::Quantification quant = xrd::quantifyPhases(phases, fits);
    // Источник не выдумывается: в списке только реально указанный.
    CHECK_EQ(quant.rir_sources.size(), static_cast<std::size_t>(1));
    if (quant.rir_sources.size() == 1) {
        CHECK_STR_EQ(quant.rir_sources[0], "powcod");
    }
    // Раз источник один, предупреждения о разных источниках нет.
    CHECK(quant.notes.empty());
    if (quant.phases.size() == 2) {
        CHECK_STR_EQ(quant.phases[0].rir_source, "powcod");
        CHECK(quant.phases[1].rir_source.empty());
    }

    // Два разных указанных источника — предупреждение появляется.
    phases[1].rir_source = "structure";
    const xrd::Quantification mixed = xrd::quantifyPhases(phases, fits);
    CHECK_EQ(mixed.rir_sources.size(), static_cast<std::size_t>(2));
    CHECK_EQ(mixed.notes.size(), static_cast<std::size_t>(1));
    if (!mixed.notes.empty()) {
        CHECK(mixed.notes[0].find("powcod") != std::string::npos);
        CHECK(mixed.notes[0].find("structure") != std::string::npos);
    }
}

TEST(quantify_contract_mode_is_rir) {
    // Расчёт по S_i / RIR_i обязан называться RIR: это имя режима и в
    // отчёте, и в интерфейсе.
    std::vector<xrd::ReferencePhase> phases;
    std::vector<xrd::PhaseFit> fits;
    xrd::ReferencePhase phase;
    phase.phase_id = "A";
    phase.rir = 100.0;
    phase.has_rir = true;
    phases.push_back(phase);
    xrd::PhaseFit fit;
    fit.phase_id = "A";
    fit.scale_factor = 1.0;
    fit.has_scale_factor = true;
    fits.push_back(fit);

    const xrd::Quantification quant = xrd::quantifyPhases(phases, fits);
    CHECK_STR_EQ(quant.mode, "rir");
    CHECK_STR_EQ(quant.measure, "area");
    CHECK_STR_EQ(quant.scale_fit, "least_squares");
    // База нормировки коэффициента рассеяния указана явно.
    CHECK_STR_EQ(quant.rir_basis, "I/Ic, корунд = 100");
    // Основание расчёта — формула Хилла–Хоуарда.
    CHECK(quant.basis.find("Хилл") != std::string::npos);
    CHECK(quant.basis.find("RIR") != std::string::npos);
    // Знаменатель нормировки определён словами.
    CHECK(!quant.denominator_definition.empty());
    CHECK(quant.denominator_definition.find("сумма") != std::string::npos);
}

TEST(quantify_contract_rir_source_flag) {
    std::vector<xrd::ReferencePhase> phases;
    std::vector<xrd::PhaseFit> fits;

    xrd::ReferencePhase with_source;
    with_source.phase_id = "A";
    with_source.rir = 100.0;
    with_source.has_rir = true;
    with_source.rir_source = "structure";
    phases.push_back(with_source);

    xrd::ReferencePhase without_source;
    without_source.phase_id = "B";
    without_source.rir = 46.0;
    without_source.has_rir = true;
    phases.push_back(without_source);

    xrd::PhaseFit fit_a;
    fit_a.phase_id = "A";
    fit_a.scale_factor = 10.0;
    fit_a.has_scale_factor = true;
    fits.push_back(fit_a);
    xrd::PhaseFit fit_b;
    fit_b.phase_id = "B";
    fit_b.scale_factor = 4.6;
    fit_b.has_scale_factor = true;
    fits.push_back(fit_b);

    const xrd::Quantification quant = xrd::quantifyPhases(phases, fits);
    if (quant.phases.size() == 2) {
        CHECK(quant.phases[0].has_rir_source);
        CHECK(!quant.phases[1].has_rir_source);
        CHECK(quant.phases[1].rir_source.empty());
    }
    // Источник, которого нет, в перечень источников не попадает.
    CHECK_EQ(quant.rir_sources.size(), static_cast<std::size_t>(1));
}

TEST(quantify_contract_missing_calibration_reason) {
    std::vector<xrd::ReferencePhase> phases;
    std::vector<xrd::PhaseFit> fits;
    xrd::ReferencePhase phase;
    phase.phase_id = "БЕЗ-RIR";
    phases.push_back(phase);
    xrd::PhaseFit fit;
    fit.phase_id = "БЕЗ-RIR";
    fit.scale_factor = 1.0;
    fit.has_scale_factor = true;
    fits.push_back(fit);

    const xrd::Quantification quant = xrd::quantifyPhases(phases, fits);
    if (quant.phases.size() == 1) {
        CHECK(!quant.phases[0].has_w);
        CHECK_STR_EQ(quant.phases[0].status, "unavailable");
        // Причина называет, чего именно не хватает.
        CHECK(quant.phases[0].reason.find("рассеяния") != std::string::npos);
        CHECK(quant.phases[0].reason.find("недоступна") != std::string::npos);
    }
    CHECK(!quant.complete);
    CHECK_EQ(quant.notes.size(), static_cast<std::size_t>(1));
    if (!quant.notes.empty()) {
        CHECK(quant.notes[0].find("БЕЗ-RIR") != std::string::npos);
    }
}

TEST(quantify_contract_hill_howard_seventy_thirty) {
    // Эталонный случай смеси 70/30: S_1 / RIR_1 = S_2 / RIR_2 при
    // RIR = 100 и 46 даёт доли 70 и 30 процентов.
    std::vector<xrd::ReferencePhase> phases;
    std::vector<xrd::PhaseFit> fits;

    xrd::ReferencePhase first;
    first.phase_id = "SYN-NACL";
    first.rir = 100.0;
    first.has_rir = true;
    first.rir_source = "reference_db";
    phases.push_back(first);

    xrd::ReferencePhase second;
    second.phase_id = "SYN-QZ";
    second.rir = 46.0;
    second.has_rir = true;
    second.rir_source = "reference_db";
    phases.push_back(second);

    // S_1 = 13.924, S_2 = 2.7564 — масштабные коэффициенты из подгонки
    // эталонной смеси (см. docs и пример demo_mix_70_30).
    xrd::PhaseFit fit_a;
    fit_a.phase_id = "SYN-NACL";
    fit_a.scale_factor = 13.924;
    fit_a.has_scale_factor = true;
    fits.push_back(fit_a);
    xrd::PhaseFit fit_b;
    fit_b.phase_id = "SYN-QZ";
    fit_b.scale_factor = 2.7564;
    fit_b.has_scale_factor = true;
    fits.push_back(fit_b);

    const xrd::Quantification quant = xrd::quantifyPhases(phases, fits);
    CHECK(quant.complete);
    if (quant.phases.size() == 2) {
        CHECK(quant.phases[0].has_w);
        CHECK(quant.phases[1].has_w);
        CHECK_NEAR(quant.phases[0].w_percent, 70.0, 0.5);
        CHECK_NEAR(quant.phases[1].w_percent, 30.0, 0.5);
    }
}
