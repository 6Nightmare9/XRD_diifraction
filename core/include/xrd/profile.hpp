// Профиль измерения: данные, спектр излучения, проверки.
#pragma once

#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "xrd/spectrum.hpp"

namespace xrd {

/// Профиль измерения: углы, интенсивности, необязательные неопределённости.
struct Profile {
  std::string sample_id;
  std::string source_path;
  std::string source_kind;                  ///< mdi | text
  std::vector<double> two_theta_deg;
  std::vector<double> intensity;
  std::vector<double> sigma;                ///< пусто, если столбца σ нет
  bool has_sigma = false;
  std::string sigma_reason;                 ///< причина отсутствия σ
  std::vector<std::string> header_lines;    ///< исходный заголовок файла
  std::map<std::string, std::string> header_fields;  ///< распознанные поля заголовка
  std::vector<std::string> unrecognized_header_lines; ///< нераспознанные строки заголовка
  std::string tail_raw;                     ///< маркер хвоста файла (например "-1 0 0")
  std::vector<std::string> tail_lines;      ///< все строки хвоста, начиная с маркера
  bool has_tail = false;
  std::string anode;                        ///< символ анода, если разобран
  std::optional<bool> monochromator;        ///< признак монохроматора: нет — значение неизвестно
  std::optional<std::size_t> declared_n_points;  ///< число точек, заявленное в заголовке
  std::string wavelength_reason;            ///< почему длина волны неизвестна
  std::vector<SpectrumComponent> spectrum;

  std::size_t size() const { return two_theta_deg.size(); }
  double two_theta_min() const;
  double two_theta_max() const;
  double step_mean() const;
  /// Равномерность сетки: максимальное отклонение шага от среднего.
  double grid_deviation() const;
  bool uniform(double tol = 1e-6) const { return grid_deviation() <= tol * step_mean(); }
  /// Длина волны из заголовка файла, если она разобрана.
  std::optional<double> wavelength_A() const;
};

/// Результат чтения профиля.
struct ProfileRead {
  Profile profile;
  std::vector<std::string> warnings;
  std::string error;  ///< непусто — файл не прочитан, причина готова
};

/// Читает профиль: .mdi — заголовок STOE, остальное — текстовые форматы.
ProfileRead readProfileFile(const std::string& path);

/// Читает файл STOE .mdi (заголовок + тело интенсивностей без σ).
/// Правила разбора — по спецификации legacy_mdi/mdi_format.md.
ProfileRead readMdiFile(const std::string& path);

/// Читает текстовый профиль: колонки 2θ/интенсивность[/σ], заголовок из #.
ProfileRead readTextProfile(const std::string& path);

/// Допуск записи числа в заголовке: половина младшего разряда.
/// Для «0.0200» это 5e-5, для «5.000» — 5e-4; значение в экспоненциальной
/// записи задаёт относительную погрешность.
double mdiRecordingTolerance(const std::string& text, double value);

/// Результат проверки согласованности заголовка .mdi.
///
/// Проверяется связка четырёх величин: начало 2θ, конец 2θ, шаг и заявленное
/// число точек. Значения в заголовке записаны с 3–5 знаками, поэтому
/// сравнение проводится с допуском, который учитывает точность записи.
struct MdiHeaderConsistency {
  bool consistent = false;           ///< согласованы ли начало, конец, шаг и число точек
  std::size_t expected_points = 0;   ///< число точек, которое дают диапазон и шаг
  double expected_points_raw = 0.0;  ///< то же без округления
  double tolerance_points = 0.0;     ///< допуск по числу точек (с учётом точности записи)
  double tolerance_deg = 0.0;        ///< допуск по углу последней точки, °
  double last_point_deg = 0.0;       ///< start + (N − 1)·step
  std::string error;                 ///< понятное сообщение с числами (пусто, если согласовано)
  std::string warning;               ///< предупреждение о расхождении в пределах допуска
};

/// Проверяет согласованность «начало — конец — шаг — заявленное число точек».
/// Тексты значений берутся как они записаны в заголовке: по ним определяется
/// точность записи и, следовательно, допуск.
MdiHeaderConsistency checkMdiHeaderConsistency(const std::string& start_text,
                                                const std::string& step_text,
                                                const std::string& end_text,
                                                std::size_t declared_points);

/// Обрезает профиль по диапазону 2θ.
Profile cropProfile(const Profile& profile, double min_deg, double max_deg,
                    int min_points = 50);

/// Межплоскостное расстояние по Брэггу для угла 2θ.
double braggD(double two_theta_deg, double wavelength_A);

/// Угол 2θ по Брэггу; false, если sinθ вне [−1, 1].
bool twoThetaFromD(double d_A, double wavelength_A, double& two_theta_deg);

}  // namespace xrd
