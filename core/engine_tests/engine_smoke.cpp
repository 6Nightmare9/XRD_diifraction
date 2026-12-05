/**
 * @file engine_smoke.cpp
 * @brief Независимая проверка движка полнопрофильного уточнения.
 *
 * Собственный простой раннер: не зависит от общей тестовой инфраструктуры
 * core/tests, чтобы часть движка собиралась и проверялась самостоятельно.
 */

#include "xrd/engine.hpp"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

int failures = 0;

void check(bool condition, const char* message) {
    if (!condition) {
        ++failures;
        std::printf("[ПРОВАЛ] %s\n", message);
    }
}

void checkNear(double value, double expected, double tolerance, const char* message) {
    if (!(std::fabs(value - expected) <= tolerance)) {
        ++failures;
        std::printf("[ПРОВАЛ] %s: получено %.12g, ожидалось %.12g\n", message, value, expected);
    }
}

xrd::ReferencePhase makePhase(const std::string& id, double a) {
    xrd::ReferencePhase phase;
    phase.phase_id = id;
    phase.name = id;
    phase.system = xrd::CrystalSystem::Cubic;
    phase.cell.a = a;
    phase.cell.b = a;
    phase.cell.c = a;
    const int hkl[][3] = {{1, 1, 1}, {2, 0, 0}, {2, 2, 0}, {3, 1, 1}, {2, 2, 2}};
    const double intensities[] = {100.0, 55.0, 32.0, 16.0, 8.0};
    for (std::size_t i = 0; i < 5; ++i) {
        xrd::Hkl h;
        h.h = hkl[i][0];
        h.k = hkl[i][1];
        h.l = hkl[i][2];
        phase.hkl.push_back(h);
        phase.reference_intensities.push_back(intensities[i]);
    }
    return phase;
}

}  // namespace

int main() {
    // 1. Кристаллография.
    xrd::Cell cell;
    cell.a = 5.64;
    cell.b = 5.64;
    cell.c = 5.64;
    xrd::Hkl hkl;
    hkl.h = 1;
    hkl.k = 1;
    hkl.l = 1;
    checkNear(xrd::dSpacing(xrd::CrystalSystem::Cubic, cell, hkl), 5.64 / std::sqrt(3.0), 1e-12,
              "d_spacing для кубической ячейки");
    double two_theta = 0.0;
    check(xrd::twoThetaBragg(3.2562555182, 1.5406, two_theta), "Брэгг: наблюдаемое отражение");
    check(!xrd::twoThetaBragg(0.4, 1.5406, two_theta), "Брэгг: отражение вне диапазона");

    // 2. Уточление модельного профиля.
    const xrd::ReferencePhase phase = makePhase("A", 5.64);
    std::vector<xrd::SpectrumComponent> spectrum;
    xrd::SpectrumComponent primary;
    primary.wavelength_A = 1.5406;
    primary.intensity_ratio = 1.0;
    spectrum.push_back(primary);

    std::vector<double> x, y, background;
    for (int i = 0; i <= 3000; ++i) {
        const double angle = 10.0 + 0.02 * i;
        x.push_back(angle);
        background.push_back(40.0 + 0.04 * angle);
    }
    y = background;
    for (std::size_t k = 0; k < phase.hkl.size(); ++k) {
        const double d = xrd::dSpacing(phase.system, phase.cell, phase.hkl[k]);
        double center = 0.0;
        if (!xrd::twoThetaBragg(d, 1.5406, center)) continue;
        const double area = phase.reference_intensities[k] * 3.0;
        for (std::size_t i = 0; i < x.size(); ++i) {
            y[i] += area * xrd::pseudoVoigt(x[i], center, 0.12, 0.5);
        }
    }

    xrd::RefineConfig cfg;
    cfg.method = "le_bail";
    cfg.width_model = "constant_fwhm";
    cfg.background_mode = "model";
    cfg.weights_scheme = "unit";
    cfg.refine_zero_shift = true;
    cfg.refine_cell = true;
    cfg.cell_rel_bounds = 0.02;
    cfg.refine_fwhm = true;
    cfg.fwhm_deg = 0.12;
    cfg.fwhm_min = 0.05;
    cfg.fwhm_max = 0.4;
    cfg.mixing = 0.5;
    cfg.inner_iterations = 8;
    cfg.max_iterations = 60;

    const xrd::RefineResult result =
        xrd::refinePattern(x, y, {phase}, spectrum, cfg, nullptr, &background);
    check(result.optimizer.status == "converged", "статус уточнения");
    check(result.metrics.Rwp < 0.05, "Rwp модельного профиля");
    check(result.n_observations == static_cast<int>(x.size()), "число наблюдений");
    check(!result.history.empty(), "журнал итераций непуст");
    check(!result.metrics.has_chi2, "при единичных весах χ² недоступна");
    check(!result.metrics.chi2_reason.empty(), "указана причина недоступности χ²");

    // 3. Ранжирование кандидатов.
    const std::vector<xrd::CandidateEvaluation> evaluations = xrd::rankCandidates(
        x, y, {phase}, {makePhase("B", 5.40)}, spectrum, cfg, nullptr, 1.0, 2);
    check(evaluations.size() == 1, "число оценок кандидатов");
    if (!evaluations.empty()) {
        check(!evaluations.front().decision.empty(), "решение по кандидату");
        check(!evaluations.front().decision_reason.empty(), "причина решения");
    }

    if (failures == 0) {
        std::printf("Проверки движка уточнения пройдены.\n");
        return 0;
    }
    std::printf("Провалено проверок: %d\n", failures);
    return 1;
}
