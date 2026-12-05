// Сглаживание, поиск пиков, ширина на половине высоты, SNR.
#pragma once

#include <string>
#include <vector>

namespace xrd {

/// Параметры поиска пиков.
struct PeakConfig {
  std::string threshold_mode = "fraction";  ///< fraction | absolute
  double min_height_fraction = 0.02;        ///< доля максимума сигнала
  double min_height_absolute = 0.0;         ///< порог в counts
  double min_prominence_fraction = 0.02;     ///< доля максимума по значимости
  double min_distance_deg = 0.3;            ///< минимальное расстояние между пиками, ° 2θ
  double smoothing_window_points = 11;      ///< окно сглаживания (точки)
  int smoothing_polyorder = 3;
};

/// Найденный пик.
struct Peak {
  int index = 0;
  double two_theta_deg = 0.0;
  double intensity = 0.0;
  double prominence = 0.0;
  double fwhm_deg = 0.0;
  double left_base_two_theta_deg = 0.0;
  double right_base_two_theta_deg = 0.0;
  double d_A = 0.0;
  double snr_before = 0.0;
  double snr_after = 0.0;
  double intensity_raw = 0.0;
  double background = 0.0;
  double intensity_corrected = 0.0;
};

/// Сглаживание Savitzky–Golay (края — интерполяцией по крайним окнам).
std::vector<double> savgolSmooth(const std::vector<double>& y, int window_points,
                                  int polyorder);

/// Оценка шума точки по соседним разностям: σ ≈ MAD(Δy)/√2.
double noiseSigmaFromDifferences(const std::vector<double>& y);

/// Робастная оценка шума: 1.4826·MAD.
double noiseSigmaMad(const std::vector<double>& y);

/// Во сколько раз сглаживание подавило шум (0…1).
double estimateNoiseGain(const std::vector<double>& before,
                         const std::vector<double>& after);

/// Ищет пики в сигнале детекции.
/// x — углы, y — исходный сигнал, corrected — сигнал после вычитания фона,
/// detection — сглаженный сигнал, background — вычтенный фон.
std::vector<Peak> detectPeaks(const std::vector<double>& x,
                               const std::vector<double>& y,
                               const std::vector<double>& corrected,
                               const std::vector<double>& detection,
                               const std::vector<double>& background,
                               const PeakConfig& config, double wavelength_A);

}  // namespace xrd
