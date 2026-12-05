/**
 * @file crystal.cpp
 * @brief Метрический тензор, межплоскостные расстояния, выбор системы.
 *
 * Реализация перенесена из эталонного Python-конвейера
 * (xrdtoolkit/crystal.py) без изменений: значения G и d(hkl) в ядре C++ и
 * в эталоне совпадают.
 */

#include "xrd/crystal.hpp"

#include <cmath>
#include <limits>

namespace xrd {

namespace {
/// Градусы в радианы.
constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;
}  // namespace

void metricTensor(CrystalSystem system, const Cell& cell, double g[3][3]) {
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) g[i][j] = 0.0;
    }
    const double a = cell.a;
    const double b = cell.b;
    const double c = cell.c;
    const double alpha = cell.alpha;
    const double beta = cell.beta;
    const double gamma = cell.gamma;
    switch (system) {
        case CrystalSystem::Cubic:
            g[0][0] = a * a; g[1][1] = a * a; g[2][2] = a * a;
            g[0][1] = g[0][2] = g[1][0] = g[1][2] = g[2][0] = g[2][1] = 0.0;
            break;
        case CrystalSystem::Tetragonal:
            g[0][0] = a * a; g[1][1] = a * a; g[2][2] = c * c;
            g[0][1] = g[0][2] = g[1][0] = g[1][2] = g[2][0] = g[2][1] = 0.0;
            break;
        case CrystalSystem::Orthorhombic:
            g[0][0] = a * a; g[1][1] = b * b; g[2][2] = c * c;
            g[0][1] = g[0][2] = g[1][0] = g[1][2] = g[2][0] = g[2][1] = 0.0;
            break;
        case CrystalSystem::Hexagonal:
            g[0][0] = a * a; g[1][1] = a * a; g[2][2] = c * c;
            g[0][1] = g[1][0] = -0.5 * a * a;
            g[0][2] = g[1][2] = g[2][0] = g[2][1] = 0.0;
            break;
        case CrystalSystem::Rhombohedral: {
            const double ca = std::cos(alpha * kDeg2Rad);
            g[0][0] = a * a; g[1][1] = a * a; g[2][2] = a * a;
            g[0][1] = g[1][0] = a * a * ca;
            g[0][2] = g[2][0] = a * a * ca;
            g[1][2] = g[2][1] = a * a * ca;
            break;
        }
        case CrystalSystem::Monoclinic:
        case CrystalSystem::Triclinic: {
            const double ca = std::cos(alpha * kDeg2Rad);
            const double cb = std::cos(beta * kDeg2Rad);
            const double cg = std::cos(gamma * kDeg2Rad);
            g[0][0] = a * a;
            g[1][1] = b * b;
            g[2][2] = c * c;
            g[0][1] = g[1][0] = a * b * cg;
            g[0][2] = g[2][0] = a * c * cb;
            g[1][2] = g[2][1] = b * c * ca;
            break;
        }
    }
}

bool invertMetric(const double g[3][3], double inv[3][3]) {
    const double c00 = g[1][1] * g[2][2] - g[1][2] * g[2][1];
    const double c01 = g[0][2] * g[2][1] - g[0][1] * g[2][2];
    const double c02 = g[0][1] * g[1][2] - g[0][2] * g[1][1];
    const double det = g[0][0] * c00 + g[0][1] * c01 + g[0][2] * c02;
    if (std::abs(det) < 1e-300) return false;
    const double id = 1.0 / det;
    inv[0][0] = c00 * id;
    inv[1][1] = (g[0][0] * g[2][2] - g[0][2] * g[2][0]) * id;
    inv[2][2] = (g[0][0] * g[1][1] - g[0][1] * g[1][0]) * id;
    inv[0][1] = inv[1][0] = c01 * id;
    inv[0][2] = inv[2][0] = c02 * id;
    inv[1][2] = inv[2][1] = (g[0][2] * g[1][0] - g[0][0] * g[1][2]) * id;
    return true;
}

double dSpacingFromMetric(const double g[3][3], const Hkl& hkl) {
    double inv[3][3];
    if (!invertMetric(g, inv)) return 0.0;
    const double h = static_cast<double>(hkl.h);
    const double k = static_cast<double>(hkl.k);
    const double l = static_cast<double>(hkl.l);
    const double inv_d2 = h * (inv[0][0] * h + inv[0][1] * k + inv[0][2] * l) +
                          k * (inv[1][0] * h + inv[1][1] * k + inv[1][2] * l) +
                          l * (inv[2][0] * h + inv[2][1] * k + inv[2][2] * l);
    if (!(inv_d2 > 0.0)) return 0.0;
    return 1.0 / std::sqrt(inv_d2);
}

double cellVolume(CrystalSystem system, const Cell& cell) {
    double g[3][3];
    metricTensor(system, cell, g);
    const double det = g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1]) -
                       g[0][1] * (g[0][1] * g[2][2] - g[0][2] * g[2][1]) +
                       g[0][2] * (g[0][1] * g[1][2] - g[0][2] * g[1][1]);
    return (det > 0.0) ? std::sqrt(det) : std::numeric_limits<double>::quiet_NaN();
}

CrystalSystem crystalSystemFromNumber(int number) {
    if (number <= 2) return CrystalSystem::Triclinic;
    if (number <= 15) return CrystalSystem::Monoclinic;
    if (number <= 74) return CrystalSystem::Orthorhombic;
    if (number <= 142) return CrystalSystem::Tetragonal;
    if (number <= 194) return CrystalSystem::Hexagonal;
    return CrystalSystem::Cubic;
}

std::string crystalSystemNameByNumber(int number) {
    if (number <= 2) return "triclinic";
    if (number <= 15) return "monoclinic";
    if (number <= 74) return "orthorhombic";
    if (number <= 142) return "tetragonal";
    if (number <= 167) return "trigonal";
    if (number <= 194) return "hexagonal";
    return "cubic";
}

namespace {
/// Тригональная группа в ромбоэдрических осях (α = β = γ ≠ 90°)?
bool rhombohedralAxes(const Cell& cell) {
    return std::abs(cell.alpha - cell.beta) < 1.0 &&
           std::abs(cell.beta - cell.gamma) < 1.0 &&
           std::abs(cell.alpha - 90.0) > 1.0;
}
}  // namespace

CrystalSystem crystalSystemFor(const std::string& name, const Cell& cell) {
    if (name == "triclinic") return CrystalSystem::Triclinic;
    if (name == "monoclinic") return CrystalSystem::Monoclinic;
    if (name == "orthorhombic") return CrystalSystem::Orthorhombic;
    if (name == "tetragonal") return CrystalSystem::Tetragonal;
    if (name == "hexagonal") return CrystalSystem::Hexagonal;
    if (name == "rhombohedral") return CrystalSystem::Rhombohedral;
    if (name == "trigonal") {
        return rhombohedralAxes(cell) ? CrystalSystem::Rhombohedral
                                      : CrystalSystem::Hexagonal;
    }
    return CrystalSystem::Cubic;
}

CrystalSystem crystalSystemFromCell(const Cell& cell) {
    const double eps = 1e-4;
    const bool alpha90 = std::fabs(cell.alpha - 90.0) < eps;
    const bool beta90 = std::fabs(cell.beta - 90.0) < eps;
    const bool gamma90 = std::fabs(cell.gamma - 90.0) < eps;
    const bool gamma120 = std::fabs(cell.gamma - 120.0) < eps;
    const bool ab_equal = std::fabs(cell.a - cell.b) < eps;
    const bool abc_equal = ab_equal && std::fabs(cell.a - cell.c) < eps;
    if (abc_equal && alpha90 && beta90 && gamma90) return CrystalSystem::Cubic;
    if (ab_equal && alpha90 && beta90 && gamma90 && !abc_equal) {
        return CrystalSystem::Tetragonal;
    }
    if (ab_equal && alpha90 && beta90 && gamma120) return CrystalSystem::Hexagonal;
    if (abc_equal && std::fabs(cell.alpha - cell.beta) < eps &&
        std::fabs(cell.beta - cell.gamma) < eps && !alpha90) {
        return CrystalSystem::Rhombohedral;
    }
    return CrystalSystem::Triclinic;
}

CrystalSystem crystalSystemFor(int number, const Cell& cell) {
    if (number >= 143 && number <= 167) {
        return rhombohedralAxes(cell) ? CrystalSystem::Rhombohedral
                                      : CrystalSystem::Hexagonal;
    }
    return crystalSystemFromNumber(number);
}

}  // namespace xrd
