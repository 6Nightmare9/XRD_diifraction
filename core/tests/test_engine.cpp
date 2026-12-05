/**
 * @file test_engine.cpp
 * @brief Проверки полнопрофильного движка уточнения и ранжирования кандидатов.
 *
 * Профили для проверок строятся той же моделью, что использует движок:
 * d(hkl) → 2θ по Брэггу → псевдо-Войг, нормированный на единичную площадь.
 */

#include "test_main.hpp"

#include "xrd/engine.hpp"

#include <cmath>
#include <string>
#include <vector>

namespace {

/// Параметры модельной фазы: кубическая ячейка a = 5,64 Å.
xrd::ReferencePhase makePhase(const std::string& id, double a) {
  xrd::ReferencePhase phase;
  phase.phase_id = id;
  phase.name = id;
  phase.system = xrd::CrystalSystem::Cubic;
  phase.cell.a = a;
  phase.cell.b = a;
  phase.cell.c = a;
  const int hkl[][3] = {{1, 1, 1}, {2, 0, 0}, {2, 2, 0}, {3, 1, 1}, {2, 2, 2},
                        {4, 0, 0}, {3, 3, 1}, {4, 2, 0}, {4, 2, 2}, {5, 1, 1}};
  const double intensities[] = {100.0, 55.0, 32.0, 16.0, 8.0, 6.0, 4.0, 3.0, 2.0, 1.5};
  for (std::size_t i = 0; i < 10; ++i) {
    xrd::Hkl h;
    h.h = hkl[i][0];
    h.k = hkl[i][1];
    h.l = hkl[i][2];
    phase.hkl.push_back(h);
    phase.reference_intensities.push_back(intensities[i]);
  }
  phase.rir = 100.0;
  phase.has_rir = true;
  return phase;
}

/// Спектр: одна компонента (Kα1) либо дублет (Kα1 + Kα2).
std::vector<xrd::SpectrumComponent> makeSpectrum(bool doublet) {
  std::vector<xrd::SpectrumComponent> spectrum;
  xrd::SpectrumComponent primary;
  primary.wavelength_A = 1.5406;
  primary.intensity_ratio = 1.0;
  primary.role = "primary";
  spectrum.push_back(primary);
  if (doublet) {
    xrd::SpectrumComponent secondary = primary;
    secondary.wavelength_A = 1.5444;
    secondary.intensity_ratio = 0.5;
    secondary.role = "secondary";
    spectrum.push_back(secondary);
  }
  return spectrum;
}

/// Модельный профиль: фон + пики одной фазы.
struct Model {
  std::vector<double> x, y, background;
};

Model buildProfile(const xrd::ReferencePhase& phase,
                   const std::vector<xrd::SpectrumComponent>& spectrum,
                   double fwhm_deg = 0.12, double scale = 120.0) {
  Model model;
  // Диапазон 2θ перекрывает все линии модельной фазы (10–80°).
  for (int i = 0; i <= 3500; ++i) {
    const double angle = 10.0 + 0.02 * i;
    model.x.push_back(angle);
    model.background.push_back(50.0 + 0.05 * angle);
  }
  model.y = model.background;
  for (std::size_t k = 0; k < phase.hkl.size(); ++k) {
    const double d = xrd::dSpacing(phase.system, phase.cell, phase.hkl[k]);
    if (d <= 0.0) {
      continue;
    }
    const double area = phase.reference_intensities[k] * scale;
    for (std::size_t c = 0; c < spectrum.size(); ++c) {
      double two_theta = 0.0;
      if (!xrd::twoThetaBragg(d, spectrum[c].wavelength_A, two_theta)) {
        continue;
      }
      double total = 0.0;
      for (const auto& comp : spectrum) {
        total += comp.intensity_ratio;
      }
      const double share = spectrum[c].intensity_ratio / total;
      for (std::size_t i = 0; i < model.x.size(); ++i) {
        model.y[i] += area * share *
                      xrd::pseudoVoigt(model.x[i], two_theta, fwhm_deg, 0.5);
      }
    }
  }
  return model;
}

}  // namespace

TEST(engine_d_spacing_and_bragg_are_consistent) {
  xrd::ReferencePhase phase = makePhase("SYN-NACL", 5.64);
  xrd::Hkl h;
  h.h = 1;
  h.k = 1;
  h.l = 1;
  const double d = xrd::dSpacing(phase.system, phase.cell, h);
  CHECK_NEAR(d, 5.64 / std::sqrt(3.0), 1e-9);
  double two_theta = 0.0;
  CHECK(xrd::twoThetaBragg(d, 1.5406, two_theta));
  CHECK_NEAR(two_theta, 27.3667, 1e-3);
  double back = 0.0;
  CHECK(xrd::twoThetaBragg(d, 1.5406, back));
  CHECK_NEAR(back, two_theta, 1e-12);
}

TEST(engine_refine_recovers_cell_parameter) {
  const xrd::ReferencePhase phase = makePhase("SYN-NACL", 5.64);
  const auto spectrum = makeSpectrum(false);
  const Model model = buildProfile(phase, spectrum);

  xrd::RefineConfig cfg;
  cfg.refine_cell = true;
  cfg.fwhm_deg = 0.12;
  const xrd::RefineResult result =
      xrd::refinePattern(model.x, model.y, {phase}, spectrum, cfg, nullptr,
                         &model.background);
  CHECK_EQ(result.phases.size(), std::size_t(1));
  if (!result.phases.empty()) {
    const double a = result.phases[0].cell.a;
    CHECK(std::fabs(a - 5.64) / 5.64 < 0.01);
  }
  CHECK(result.metrics.Rwp < 0.10);
  CHECK(result.n_observations == static_cast<int>(model.x.size()));
}

TEST(engine_metrics_without_sigma_report_reason) {
  const xrd::ReferencePhase phase = makePhase("SYN-NACL", 5.64);
  const auto spectrum = makeSpectrum(false);
  const Model model = buildProfile(phase, spectrum);
  xrd::RefineConfig cfg;
  const xrd::RefineResult result =
      xrd::refinePattern(model.x, model.y, {phase}, spectrum, cfg);
  CHECK(!result.metrics.has_chi2);
  CHECK(!result.metrics.chi2_reason.empty());
  CHECK(!result.metrics.has_chi2_red);
  CHECK(!result.metrics.chi2_red_reason.empty());
  CHECK(!result.metrics.has_GOF);
  CHECK(!result.metrics.GOF_reason.empty());
  CHECK(!result.metrics.has_Rexp);
  CHECK(!result.metrics.Rexp_reason.empty());
  CHECK(result.metrics.Rwp >= 0.0);
  // Единичные веса: SSE и weighted_SSE совпадают, схема подписана.
  CHECK_STR_EQ(result.metrics.weights_scheme, xrd::kWeightsUnit);
  CHECK(!result.metrics.weights_scheme_label.empty());
  CHECK_STR_EQ(result.weights_scheme, xrd::kWeightsUnit);
  CHECK_NEAR(result.metrics.SSE, result.metrics.weighted_SSE, 1e-9);
}

TEST(engine_reports_optimizer_stop_condition) {
  // Статус, фактическое условие остановки, итерации и параметры на границах
  // показываются отдельно; подпись условия не подменяет сообщение движка.
  const xrd::ReferencePhase phase = makePhase("SYN-NACL", 5.64);
  const auto spectrum = makeSpectrum(false);
  const Model model = buildProfile(phase, spectrum);
  xrd::RefineConfig cfg;
  const xrd::RefineResult result =
      xrd::refinePattern(model.x, model.y, {phase}, spectrum, cfg);
  CHECK(!result.optimizer.status.empty());
  CHECK(!result.optimizer.stop_reason.empty());
  CHECK(!result.optimizer.message.empty());
  CHECK(!result.optimizer.stop_reason_label.empty());
  CHECK(!result.optimizer.stop_criterion.empty());
  CHECK(result.optimizer.label_matches_message);
  CHECK(result.optimizer.label_discrepancy.empty());
  CHECK(result.optimizer.n_iterations >= 0);
  CHECK(result.optimizer.gtol > 0.0);
  CHECK(result.optimizer.ftol > 0.0);
  CHECK(result.optimizer.xtol > 0.0);
  // Подпись и машинное имя условия остановки согласованы с сообщением.
  if (result.optimizer.stop_reason == "xtol" ||
      result.optimizer.stop_reason == "ftol" ||
      result.optimizer.stop_reason == "gtol") {
    CHECK(result.optimizer.message.find(result.optimizer.stop_reason) != std::string::npos);
  }
}

TEST(engine_doublet_shares_one_area_per_reflection) {
  const xrd::ReferencePhase phase = makePhase("SYN-NACL", 5.64);
  const auto single = makeSpectrum(false);
  const auto doublet = makeSpectrum(true);

  xrd::RefineConfig cfg;
  const xrd::RefineResult one =
      xrd::refinePattern(buildProfile(phase, single).x,
                         buildProfile(phase, single).y, {phase}, single, cfg);
  const Model model = buildProfile(phase, doublet);
  const xrd::RefineResult two =
      xrd::refinePattern(model.x, model.y, {phase}, doublet, cfg);

  // На одно hkl при двух компонентах спектра — две записи с общим
  // идентификатором отражения; суммарная площадь одна.
  std::vector<std::pair<std::string, double>> sums;
  std::vector<std::pair<double, double>> parts;   // (Kα1, Kα2) по первому hkl
  for (const auto& refl : two.reflections) {
    bool found = false;
    for (auto& item : sums) {
      if (item.first == refl.reflection_id) {
        item.second += refl.intensity;
        found = true;
        break;
      }
    }
    if (!found) {
      sums.emplace_back(refl.reflection_id, refl.intensity);
    }
    if (std::fabs(refl.two_theta_deg - 27.3667) < 0.6 && parts.size() < 2) {
      parts.emplace_back(refl.two_theta_deg, refl.intensity);
    }
  }
  CHECK_EQ(sums.size(), one.reflections.size());
  // Суммарная площадь отражения при дублете совпадает с одночастотным
  // случаем в пределах нескольких процентов: при двух компонентах линия
  // разложена иначе, поэтому перераспределение перекрывающихся линий
  // немного другое (в строгом смысле суммы не равны).
  for (std::size_t i = 0; i < sums.size() && i < one.reflections.size(); ++i) {
    CHECK_NEAR(sums[i].second, one.reflections[i].intensity, 0.05 * one.reflections[i].intensity);
  }
  // Компоненты расходятся по углу (расщепление дублета) и делят площадь
  // в отношении нормированных отношений интенсивностей 1 : 0,5.
  CHECK_EQ(parts.size(), std::size_t(2));
  if (parts.size() == 2) {
    CHECK(std::fabs(parts[0].first - parts[1].first) > 0.02);
    const double total = parts[0].second + parts[1].second;
    const double share = parts[1].second / total;
    CHECK_NEAR(share, 0.5 / 1.5, 0.02);
  }
}

TEST(engine_rank_recommends_matching_phase) {
  const xrd::ReferencePhase truth = makePhase("SYN-NACL", 5.64);
  const auto spectrum = makeSpectrum(false);
  const Model model = buildProfile(truth, spectrum);

  xrd::ReferencePhase other = makePhase("SYN-OTHER", 4.25);   // чужая ячейка
  xrd::RefineConfig cfg;
  std::vector<std::vector<xrd::UnmatchedRef>> unmatched_ref;
  std::vector<std::vector<xrd::UnmatchedObs>> unmatched_obs;
  const std::vector<xrd::CandidateEvaluation> evaluations = xrd::rankCandidates(
      model.x, model.y, {}, {truth, other}, spectrum, cfg, nullptr, 1.0, 2,
      &unmatched_ref, &unmatched_obs);

  CHECK_EQ(evaluations.size(), std::size_t(2));
  if (evaluations.size() != 2) {
    return;
  }
  const xrd::CandidateEvaluation& good = evaluations[0];
  const xrd::CandidateEvaluation& bad = evaluations[1];
  CHECK_STR_EQ(good.phase_id, "SYN-NACL");
  CHECK(good.decision == "recommended");
  CHECK(!good.decision_reason.empty());
  CHECK(good.delta_rwp_percent_points > 0.0);
  CHECK(bad.decision != "recommended");
  CHECK(!bad.decision_reason.empty());
}
