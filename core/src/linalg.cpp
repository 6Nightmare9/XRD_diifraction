#include "xrd/linalg.hpp"

#include <cmath>

namespace xrd {

bool solveLinearSystem(std::vector<double> a, std::vector<double> b,
                       std::vector<double>& solution) {
  const size_t n = b.size();
  if (a.size() != n * n) return false;
  for (size_t col = 0; col < n; ++col) {
    size_t pivot = col;
    double best = std::fabs(a[col * n + col]);
    for (size_t row = col + 1; row < n; ++row) {
      const double value = std::fabs(a[row * n + col]);
      if (value > best) {
        best = value;
        pivot = row;
      }
    }
    if (best < 1e-14) return false;
    if (pivot != col) {
      for (size_t k = 0; k < n; ++k) {
        std::swap(a[col * n + k], a[pivot * n + k]);
      }
      std::swap(b[col], b[pivot]);
    }
    const double diagonal = a[col * n + col];
    for (size_t row = col + 1; row < n; ++row) {
      const double factor = a[row * n + col] / diagonal;
      if (factor == 0.0) continue;
      a[row * n + col] = 0.0;
      for (size_t k = col + 1; k < n; ++k) {
        a[row * n + k] -= factor * a[col * n + k];
      }
      b[row] -= factor * b[col];
    }
  }
  solution.assign(n, 0.0);
  for (size_t row = n; row-- > 0;) {
    double sum = b[row];
    for (size_t k = row + 1; k < n; ++k) {
      sum -= a[row * n + k] * solution[k];
    }
    const double diagonal = a[row * n + row];
    if (std::fabs(diagonal) < 1e-14) return false;
    solution[row] = sum / diagonal;
  }
  return true;
}

bool leastSquares(const std::vector<std::vector<double>>& design,
                  const std::vector<double>& values,
                  std::vector<double>& solution) {
  const size_t n = values.size();
  if (design.empty()) return false;
  const size_t m = design.front().size();
  if (m == 0 || n < m) return false;
  std::vector<double> normal(m * m, 0.0);
  std::vector<double> rhs(m, 0.0);
  for (size_t i = 0; i < n; ++i) {
    for (size_t r = 0; r < m; ++r) {
      const double dr = design[i][r];
      rhs[r] += dr * values[i];
      for (size_t c = 0; c < m; ++c) {
        normal[r * m + c] += dr * design[i][c];
      }
    }
  }
  return solveLinearSystem(normal, rhs, solution);
}

std::vector<double> legendreDesign(const std::vector<double>& x, int degree) {
  std::vector<double> design;
  design.reserve(x.size() * static_cast<size_t>(degree + 1));
  const double low = x.empty() ? -1.0 : x.front();
  const double high = x.empty() ? 1.0 : x.back();
  const double span = (high > low) ? (high - low) : 1.0;
  for (const double value : x) {
    const double t = 2.0 * (value - low) / span - 1.0;
    double p0 = 1.0;
    design.push_back(p0);
    if (degree >= 1) {
      double p1 = t;
      design.push_back(p1);
      for (int k = 2; k <= degree; ++k) {
        const double pk = ((2.0 * k - 1.0) * t * p1 - (k - 1.0) * p0) / k;
        design.push_back(pk);
        p0 = p1;
        p1 = pk;
      }
    }
  }
  return design;
}

}  // namespace xrd
