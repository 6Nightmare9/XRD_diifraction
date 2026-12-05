#pragma once

// ---------------------------------------------------------------------------
// Кристаллографические помощники: метрический тензор, межплоскостные
// расстояния, кристаллическая система.
//
// Метрический тензор и правила выбора системы совпадают с эталонным
// Python-конвейером (xrdtoolkit/crystal.py), поэтому d(hkl) в ядре и в
// эталоне совпадают.
// ---------------------------------------------------------------------------

#include <string>

#include "xrd/engine.hpp"

namespace xrd {

/// Метрический тензор G (Å²) для системы и параметров ячейки.
void metricTensor(CrystalSystem system, const Cell& cell, double g[3][3]);

/// Обратный метрический тензор.
/// @return false, если тензор вырожден.
bool invertMetric(const double g[3][3], double inv[3][3]);

/// Межплоскостное расстояние d(hkl) по метрическому тензору, Å.
/// @return 0, если отражение вырождено или d не существует.
double dSpacingFromMetric(const double g[3][3], const Hkl& hkl);

/// Кристаллическая система по номеру пространственной группы.
/// Тригональные группы (143…167) трактуются как гексагональные оси;
/// для ромбоэдрических установок используйте crystalSystemFor.
CrystalSystem crystalSystemFromNumber(int number);

/// Имя кристаллической системы по номеру группы
/// (для 143…167 — «trigonal», как в эталонном конвейере).
std::string crystalSystemNameByNumber(int number);

/// Система по имени и параметрам ячейки.
///
/// Для «trigonal» установка оси выбирается по геометрии ячейки:
/// γ = 120° → гексагональные оси, α = β = γ ≠ 90° → ромбоэдрические.
/// Это правило совпадает с xrdtoolkit.cif.trigonal_setting.
CrystalSystem crystalSystemFor(const std::string& name, const Cell& cell);

/// Система по номеру группы и геометрии ячейки (с учётом осей).
CrystalSystem crystalSystemFor(int number, const Cell& cell);

}  // namespace xrd
