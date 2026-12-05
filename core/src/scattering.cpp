/**
 * @file scattering.cpp
 * @brief Недисперсионная часть атомного рассеивающего фактора f₀(s).
 *
 * Используются коэффициенты Кромера–Манна (International Tables Vol. C,
 * табл. 6.1.1.4), перенесённые в ядро скриптом tools/gen_core_tables.py.
 * Формула та же, что в эталонном конвейере:
 *
 *     f₀(s) = c + Σ aᵢ·exp(−bᵢ·s²),   s = sinθ/λ, 1/Å
 *
 * Для элемента, которого нет в таблице, возвращается приближение
 * f₀ ≈ Z·exp(−8s²), чтобы расчёт не прерывался.
 */

#include "xrd/scattering.hpp"

#include <cmath>

namespace xrd {

double scatteringFactor(const std::string& symbol, double s_over_lambda) {
    const double s2 = s_over_lambda * s_over_lambda;
    const ElementScattering* element = findElement(symbol);
    if (element == nullptr) {
        const double z = static_cast<double>(atomicNumber(symbol));
        return z * std::exp(-8.0 * s2);
    }
    double value = element->c;
    for (int i = 0; i < 4; ++i) {
        value += element->a[i] * std::exp(-element->b[i] * s2);
    }
    return value;
}

int atomicNumber(const std::string& symbol) {
    const ElementScattering* element = findElement(symbol);
    return element ? element->z : 0;
}

double atomicMass(const std::string& symbol) {
    const ElementScattering* element = findElement(symbol);
    return element ? element->mass : 0.0;
}

}  // namespace xrd
