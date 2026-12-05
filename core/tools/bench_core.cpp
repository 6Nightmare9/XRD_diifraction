// Замер вычислительного ядра: чтение профиля, фон, пики, полнопрофильное
// уточнение. Печатает JSON с миллисекундами на этап и с пропускной
// способностью (тысяч точек в секунду) — по ней проверяется требование
// «не менее 60 тыс. точек в секунду».

#include "xrd/profile.hpp"
#include "xrd/background.hpp"
#include "xrd/peaks.hpp"
#include "xrd/engine.hpp"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

using Clock = std::chrono::steady_clock;

static double seconds(Clock::time_point a, Clock::time_point b) {
  return std::chrono::duration<double>(b - a).count();
}

/// Модельная фаза для замера уточнения: кубическая ячейка a = 5,64 Å.
static xrd::ReferencePhase modelPhase() {
  xrd::ReferencePhase phase;
  phase.phase_id = "BENCH-NACL";
  phase.name = "bench";
  phase.system = xrd::CrystalSystem::Cubic;
  phase.cell.a = phase.cell.b = phase.cell.c = 5.64;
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
  return phase;
}

int main(int argc, char** argv) {
  const std::string path = argc > 1 ? argv[1] : "../legacy_mdi/examples/SrW_N5_synthetic.mdi";
  const int rounds = 3;
  double t_profile = 0, t_background = 0, t_peaks = 0, t_refine = 0, t_io = 0;
  size_t n = 0;
  xrd::RefineConfig refine_cfg;
  refine_cfg.refine_cell = true;
  std::vector<xrd::SpectrumComponent> spectrum;
  xrd::SpectrumComponent component;
  component.wavelength_A = 1.54184;
  spectrum.push_back(component);
  const std::vector<xrd::ReferencePhase> phases = {modelPhase()};

  for (int i = 0; i < rounds; ++i) {
    auto t0 = Clock::now();
    xrd::ProfileRead read = xrd::readMdiFile(path);
    auto t1 = Clock::now();
    t_profile += seconds(t0, t1);

    // Отдельно — чистое чтение файла: на сетевом хранилище оно занимает
    // заметную долю времени, и её надо отличать от разбора.
    {
      auto io0 = Clock::now();
      std::ifstream raw(path, std::ios::binary);
      std::string buffer;
      raw.seekg(0, std::ios::end);
      const std::streamoff bytes = raw.tellg();
      raw.seekg(0, std::ios::beg);
      buffer.resize(static_cast<std::size_t>(bytes));
      raw.read(&buffer[0], bytes);
      t_io += seconds(io0, Clock::now());
    }

    xrd::BackgroundConfig cfg;
    cfg.degree = 8; cfg.iterations = 12; cfg.exclude_sigma = 1.5;
    std::vector<double> bg = xrd::computeBackground(read.profile.two_theta_deg,
                                                     read.profile.intensity, {}, cfg, {});
    auto t2 = Clock::now();
    t_background += seconds(t1, t2);
    std::vector<double> corrected(read.profile.intensity.size(), 0.0);
    for (size_t k = 0; k < corrected.size(); ++k) corrected[k] = read.profile.intensity[k] - bg[k];
    xrd::PeakConfig pc;
    std::vector<double> det = xrd::savgolSmooth(read.profile.intensity, 11, 3);
    std::vector<xrd::Peak> peaks = xrd::detectPeaks(read.profile.two_theta_deg,
                                                    read.profile.intensity, corrected, det,
                                                    bg, pc, 1.54184);
    auto t3 = Clock::now();
    t_peaks += seconds(t2, t3);
    xrd::RefineResult result = xrd::refinePattern(read.profile.two_theta_deg,
                                                   read.profile.intensity, phases,
                                                   spectrum, refine_cfg, nullptr, &bg);
    auto t4 = Clock::now();
    t_refine += seconds(t3, t4);
    (void)result;
    n = read.profile.size();
  }
  const double io_ms = t_io * 1000.0 / rounds;
  const double p_ms = t_profile * 1000.0 / rounds;
  const double parse_ms = p_ms - io_ms > 0.0 ? p_ms - io_ms : 0.0;
  const double b_ms = t_background * 1000.0 / rounds;
  const double k_ms = t_peaks * 1000.0 / rounds;
  const double r_ms = t_refine * 1000.0 / rounds;
  const double total_ms = p_ms + b_ms + k_ms + r_ms;
  std::printf("{\"points\": %zu, \"io_ms\": %.3f, \"profile_ms\": %.3f, "
              "\"parse_ms\": %.3f, \"background_ms\": %.3f, "
              "\"peaks_ms\": %.3f, \"refine_ms\": %.3f, \"total_ms\": %.3f, "
              "\"profile_kpts\": %.1f, \"background_kpts\": %.1f, \"peaks_kpts\": %.1f, "
              "\"refine_kpts\": %.1f, \"total_kpts\": %.1f}\n",
              n, io_ms, p_ms, parse_ms, b_ms, k_ms, r_ms, total_ms,
              p_ms > 0.0 ? n / p_ms * 1000.0 / 1000.0 : 0.0,
              b_ms > 0.0 ? n / b_ms * 1000.0 / 1000.0 : 0.0,
              k_ms > 0.0 ? n / k_ms * 1000.0 / 1000.0 : 0.0,
              r_ms > 0.0 ? n / r_ms * 1000.0 / 1000.0 : 0.0,
              total_ms > 0.0 ? n / total_ms * 1000.0 / 1000.0 : 0.0);
  return 0;
}
