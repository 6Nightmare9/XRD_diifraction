#include "xrd/background.hpp"

#include <algorithm>
#include <cmath>

#include "xrd/linalg.hpp"

namespace xrd {
namespace {

/// Скользящее среднее с уменьшенным окном по краям.
std::vector<double> movingAverage(const std::vector<double>& y, int window) {
  if (window < 3 || y.empty()) return y;
  if (window % 2 == 0) window += 1;
  const int half = window / 2;
  const int n = static_cast<int>(y.size());
  std::vector<double> out(y.size());
  std::vector<double> cumulative(y.size() + 1, 0.0);
  for (int i = 0; i < n; ++i) cumulative[i + 1] = cumulative[i] + y[i];
  for (int i = 0; i < n; ++i) {
    const int lo = std::max(0, i - half);
    const int hi = std::min(n, i + half + 1);
    out[i] = (cumulative[hi] - cumulative[lo]) / static_cast<double>(hi - lo);
  }
  return out;
}

/// Монотонная кубическая интерполяция PCHIP (как scipy PchipInterpolator).
std::vector<double> pchipSlopes(const std::vector<double>& x,
                                 const std::vector<double>& y) {
  const size_t n = x.size();
  std::vector<double> d(n, 0.0);
  // Нет опорных точек или опорная точка одна: наклоны не определены,
  // фон считается постоянным. Раньше при n == 1 читались h[1] и delta[1]
  // вне пустых векторов — окно падало при первом щелчке «Править опорные
  // точки».
  if (n < 2) return d;
  std::vector<double> h(n - 1, 0.0);
  std::vector<double> delta(n - 1, 0.0);
  for (size_t i = 0; i + 1 < n; ++i) {
    h[i] = x[i + 1] - x[i];
    delta[i] = (y[i + 1] - y[i]) / h[i];
  }
  if (n == 2) {
    d[0] = d[1] = delta[0];
    return d;
  }
  for (size_t i = 1; i + 1 < n; ++i) {
    if (delta[i - 1] * delta[i] <= 0.0) {
      d[i] = 0.0;
    } else {
      const double w1 = 2.0 * h[i] + h[i - 1];
      const double w2 = h[i] + 2.0 * h[i - 1];
      d[i] = (w1 + w2) / (w1 / delta[i - 1] + w2 / delta[i]);
    }
  }
  // краевые наклоны по формуле Фрида
  const double slope0 = ((2.0 * h[0] + h[1]) * delta[0] - h[0] * delta[1]) /
                         (h[0] + h[1]);
  d[0] = (slope0 > 0.0) ? slope0 : 0.0;
  const double slopen = ((2.0 * h[n - 2] + h[n - 3]) * delta[n - 2] -
                         h[n - 2] * delta[n - 3]) /
                        (h[n - 2] + h[n - 3]);
  d[n - 1] = (slopen > 0.0) ? slopen : 0.0;
  return d;
}

}  // namespace

namespace {

/// Медиана выборки (как numpy.median: среднее двух средних при чётном числе).
double medianOf(std::vector<double> values) {
  if (values.empty()) return 0.0;
  std::sort(values.begin(), values.end());
  const size_t n = values.size();
  if (n % 2 == 1) return values[n / 2];
  return 0.5 * (values[n / 2 - 1] + values[n / 2]);
}

/// Взвешенная подгонка полинома по базису Лежандра: возвращает коэффициенты.
bool fitLegendre(const std::vector<std::vector<double>>& design,
                  const std::vector<double>& values,
                  const std::vector<double>& weights,
                  std::vector<double>& coefficients) {
  if (design.empty() || design.front().empty()) return false;
  const size_t m = design.front().size();
  std::vector<double> normal(m * m, 0.0);
  std::vector<double> rhs(m, 0.0);
  for (size_t i = 0; i < design.size(); ++i) {
    const double weight = weights.empty() ? 1.0 : weights[i];
    if (weight <= 0.0) continue;
    for (size_t r = 0; r < m; ++r) {
      rhs[r] += weight * design[i][r] * values[i];
      for (size_t c = 0; c < m; ++c) {
        normal[r * m + c] += weight * design[i][r] * design[i][c];
      }
    }
  }
  return solveLinearSystem(normal, rhs, coefficients);
}

}  // namespace

std::vector<double> backgroundPolynomial(const std::vector<double>& x,
                                          const std::vector<double>& y,
                                          const std::vector<double>& weights,
                                          int degree, int iterations,
                                          double exclude_sigma) {
  const size_t n = std::min(x.size(), y.size());
  std::vector<double> background(n, 0.0);
  if (n == 0) return background;
  const int deg =
      std::min(std::max(1, degree), static_cast<int>(std::max<size_t>(1, n - 1)));
  const size_t m = static_cast<size_t>(deg) + 1;

  // Базис Лежандра на [−1, 1] по всей сетке.
  std::vector<std::vector<double>> design(n, std::vector<double>(m, 0.0));
  const double span = (x[n - 1] > x[0]) ? (x[n - 1] - x[0]) : 0.0;
  for (size_t i = 0; i < n; ++i) {
    const double t = (span > 0.0) ? 2.0 * (x[i] - x[0]) / span - 1.0 : 0.0;
    double p0 = 1.0;
    design[i][0] = p0;
    if (deg >= 1) {
      double p1 = t;
      design[i][1] = p1;
      for (int k = 2; k <= deg; ++k) {
        const double pk = ((2.0 * k - 1.0) * t * p1 - (k - 1.0) * p0) / k;
        design[i][k] = pk;
        p0 = p1;
        p1 = pk;
      }
    }
  }

  // Итеративное исключение пиков: точки выше подгонки отбрасываются,
  // масштаб шума — робастная оценка MAD по остаткам.
  std::vector<bool> keep(n, true);
  const int rounds = std::max(1, iterations);
  std::vector<double> coefficients;
  bool fitted = false;
  for (int iteration = 0; iteration < rounds; ++iteration) {
    std::vector<std::vector<double>> rows;
    std::vector<double> values;
    std::vector<double> row_weights;
    for (size_t i = 0; i < n; ++i) {
      if (!keep[i]) continue;
      rows.push_back(design[i]);
      values.push_back(y[i]);
      row_weights.push_back(weights.empty() ? 1.0 : weights[i]);
    }
    if (rows.size() < m) break;
    if (!fitLegendre(rows, values, row_weights, coefficients)) break;
    fitted = true;
    for (size_t i = 0; i < n; ++i) {
      double value = 0.0;
      for (size_t r = 0; r < m; ++r) value += coefficients[r] * design[i][r];
      background[i] = value;
    }
    std::vector<double> residuals(n, 0.0);
    for (size_t i = 0; i < n; ++i) residuals[i] = y[i] - background[i];
    const double median = medianOf(residuals);
    std::vector<double> deviations(n, 0.0);
    for (size_t i = 0; i < n; ++i) deviations[i] = std::fabs(residuals[i] - median);
    const double scale = 1.4826 * medianOf(deviations);
    if (scale <= 0.0) break;
    std::vector<bool> next(n, false);
    std::size_t kept = 0;
    for (size_t i = 0; i < n; ++i) {
      next[i] = residuals[i] < exclude_sigma * scale;
      if (next[i]) ++kept;
    }
    if (kept < m + 1) break;
    if (next == keep) {
      keep = next;
      break;
    }
    keep = next;
  }

  if (!fitted) {
    // Не удалось получить промежуточную подгонку — считаем по всем точкам.
    std::vector<double> values(y.begin(), y.begin() + static_cast<long>(n));
    std::vector<double> row_weights;
    if (!weights.empty()) {
      row_weights.assign(weights.begin(), weights.begin() + static_cast<long>(n));
    }
    if (fitLegendre(design, values, row_weights, coefficients)) {
      for (size_t i = 0; i < n; ++i) {
        double value = 0.0;
        for (size_t r = 0; r < m; ++r) value += coefficients[r] * design[i][r];
        background[i] = value;
      }
    }
    return background;
  }

  // Финальная подгонка по оставшимся точкам.
  std::vector<std::vector<double>> rows;
  std::vector<double> values;
  std::vector<double> row_weights;
  for (size_t i = 0; i < n; ++i) {
    if (!keep[i]) continue;
    rows.push_back(design[i]);
    values.push_back(y[i]);
    row_weights.push_back(weights.empty() ? 1.0 : weights[i]);
  }
  if (!rows.empty() && fitLegendre(rows, values, row_weights, coefficients)) {
    for (size_t i = 0; i < n; ++i) {
      double value = 0.0;
      for (size_t r = 0; r < m; ++r) value += coefficients[r] * design[i][r];
      background[i] = value;
    }
  }
  return background;
}

std::vector<double> backgroundSnip(const std::vector<double>& x,
                                   const std::vector<double>& y, int iterations,
                                   double window_deg) {
  std::vector<double> background = y;
  if (x.size() < 5) return background;
  const double span = x.back() - x.front();
  if (span <= 0.0) return background;
  double step = 0.0;
  for (size_t i = 1; i < x.size(); ++i) step += x[i] - x[i - 1];
  step /= static_cast<double>(x.size() - 1);
  int window_points = static_cast<int>(std::lround(window_deg / std::max(step, 1e-9)));
  window_points = std::min(window_points, static_cast<int>(x.size()));
  if (window_points % 2 == 0) window_points -= 1;
  window_points = std::max(3, window_points);
  const int total = std::max(1, iterations);
  for (int iteration = 0; iteration < total; ++iteration) {
    const double fraction = static_cast<double>(iteration + 1) / static_cast<double>(total);
    int w = static_cast<int>(std::lround(3.0 + (window_points - 3.0) * std::min(1.0, fraction)));
    if (w % 2 == 0) w += 1;
    const std::vector<double> smoothed = movingAverage(background, w);
    for (size_t i = 0; i < background.size(); ++i) {
      background[i] = std::min(background[i], smoothed[i]);
    }
  }
  return background;
}

namespace {

/// Интерполяция по опорным точкам: значения и наклоны для трёх видов.
class AnchorInterpolator {
 public:
  AnchorInterpolator(const std::vector<BackgroundAnchor>& anchors,
                     const std::string& kind)
      : x_(), y_(), kind_(kind) {
    for (const BackgroundAnchor& anchor : anchors) {
      x_.push_back(anchor.two_theta_deg);
      y_.push_back(anchor.intensity);
    }
    if (kind_ == "pchip") {
      slopes_ = pchipSlopes(x_, y_);
    } else if (kind_ == "cubic") {
      buildNaturalSpline();
    }
  }

  bool empty() const { return x_.size() < 2; }
  size_t size() const { return x_.size(); }

  double value(double query) const {
    if (x_.empty()) return 0.0;
    if (x_.size() == 1) return y_[0];
    if (query <= x_.front()) {
      if (kind_ == "extrapolate" || boundary_ == "extrapolate") {
        return y_.front() + slopeAtFront() * (query - x_.front());
      }
      return y_.front();
    }
    if (query >= x_.back()) {
      if (kind_ == "extrapolate" || boundary_ == "extrapolate") {
        return y_.back() + slopeAtBack() * (query - x_.back());
      }
      return y_.back();
    }
    size_t i = 0;
    while (i + 2 < x_.size() && x_[i + 1] < query) ++i;
    const double h = x_[i + 1] - x_[i];
    const double t = (h > 0.0) ? (query - x_[i]) / h : 0.0;
    if (kind_ == "linear") {
      return y_[i] + t * (y_[i + 1] - y_[i]);
    }
    if (kind_ == "pchip") {
      const double t2 = t * t;
      const double t3 = t2 * t;
      const double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
      const double h10 = t3 - 2.0 * t2 + t;
      const double h01 = -2.0 * t3 + 3.0 * t2;
      const double h11 = t3 - t2;
      return h00 * y_[i] + h10 * h * slopes_[i] + h01 * y_[i + 1] +
             h11 * h * slopes_[i + 1];
    }
    // естественный кубический сплайн
    const double a = y_[i];
    const double b = b_[i];
    const double c = c_[i];
    const double d = d_[i];
    return a + b * (query - x_[i]) + c * (query - x_[i]) * (query - x_[i]) +
           d * (query - x_[i]) * (query - x_[i]) * (query - x_[i]);
  }

  void setBoundary(const std::string& boundary) { boundary_ = boundary; }

 private:
  double slopeAtFront() const {
    if (kind_ == "pchip" && !slopes_.empty()) return slopes_.front();
    if (kind_ == "cubic" && !b_.empty()) return b_.front();
    return (y_.size() > 1) ? (y_[1] - y_[0]) / (x_[1] - x_[0]) : 0.0;
  }
  double slopeAtBack() const {
    if (kind_ == "pchip" && !slopes_.empty()) return slopes_.back();
    if (kind_ == "cubic" && !b_.empty()) return b_.back();
    return (y_.size() > 1) ? (y_.back() - y_[y_.size() - 2]) /
                                  (x_.back() - x_[x_.size() - 2])
                            : 0.0;
  }
  void buildNaturalSpline() {
    const size_t n = x_.size();
    b_.assign(n, 0.0);
    c_.assign(n, 0.0);
    d_.assign(n, 0.0);
    if (n < 3) return;
    std::vector<double> h(n - 1, 0.0);
    for (size_t i = 0; i + 1 < n; ++i) h[i] = x_[i + 1] - x_[i];
    std::vector<double> alpha(n, 0.0);
    for (size_t i = 1; i + 1 < n; ++i) {
      alpha[i] = 3.0 * ((y_[i + 1] - y_[i]) / h[i] - (y_[i] - y_[i - 1]) / h[i - 1]);
    }
    std::vector<double> l(n, 0.0);
    std::vector<double> mu(n, 0.0);
    std::vector<double> z(n, 0.0);
    l[0] = 1.0;
    for (size_t i = 1; i + 1 < n; ++i) {
      l[i] = 2.0 * (x_[i + 1] - x_[i - 1]) - h[i - 1] * mu[i - 1];
      mu[i] = h[i] / l[i];
      z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i];
    }
    l[n - 1] = 1.0;
    for (size_t j = n - 1; j-- > 0;) {
      c_[j] = z[j] - mu[j] * c_[j + 1];
      b_[j] = (y_[j + 1] - y_[j]) / h[j] - h[j] * (c_[j + 1] + 2.0 * c_[j]) / 3.0;
      d_[j] = (c_[j + 1] - c_[j]) / (3.0 * h[j]);
    }
  }

  std::vector<double> x_;
  std::vector<double> y_;
  std::string kind_;
  std::string boundary_ = "clamp";
  std::vector<double> slopes_;
  std::vector<double> b_;
  std::vector<double> c_;
  std::vector<double> d_;
};

}  // namespace

std::vector<double> backgroundManual(const std::vector<double>& x,
                                     const std::vector<BackgroundAnchor>& anchors,
                                     const std::string& interpolation,
                                     const std::string& boundary) {
  std::vector<double> background(x.size(), 0.0);
  if (anchors.empty() || x.empty()) return background;
  AnchorInterpolator interpolator(anchors, interpolation);
  interpolator.setBoundary(boundary);
  for (size_t i = 0; i < x.size(); ++i) {
    background[i] = interpolator.value(x[i]);
  }
  return background;
}

std::vector<double> computeBackground(const std::vector<double>& x,
                                      const std::vector<double>& y,
                                      const std::vector<double>& weights,
                                      const BackgroundConfig& config,
                                      const std::vector<BackgroundAnchor>& anchors) {
  if (config.method == "snip") {
    return backgroundSnip(x, y, config.snip_iterations, config.snip_window_deg);
  }
  if (config.method == "manual") {
    return backgroundManual(x, anchors, config.interpolation, config.boundary);
  }
  return backgroundPolynomial(x, y, weights, config.degree, config.iterations,
                              config.exclude_sigma);
}

}  // namespace xrd
