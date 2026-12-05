#pragma once

// ---------------------------------------------------------------------------
// Рассеивающие факторы атомов.
//
// Коэффициенты Кромера–Манна f₀(s) = c + Σ aᵢ·exp(−bᵢ·s²) из International
// Tables Vol. C, табл. 6.1.1.4 (тот же набор, что использует cctbx).
// Таблица перенесена в ядро C++ скриптом tools/gen_core_tables.py, чтобы
// расчёты ядра и эталонного Python-конвейера совпадали.
// ---------------------------------------------------------------------------

#include <string>

namespace xrd {

/// Коэффициенты рассеяния одного элемента.
struct ElementScattering {
    std::string symbol;
    int z = 0;               ///< атомный номер
    double mass = 0.0;       ///< атомная масса, г/моль
    double a[4] = {0, 0, 0, 0};
    double c = 0.0;
    double b[4] = {0, 0, 0, 0};
};

/// Ищет элемент в таблице; nullptr, если элемента нет.
const ElementScattering* findElement(const std::string& symbol);

/// Недисперсионная часть атомного рассеивающего фактора f₀(s).
/// @param symbol         символ элемента
/// @param s_over_lambda  sinθ/λ, 1/Å
/// Для неизвестного элемента возвращается приближение f₀ ≈ Z·exp(−8s²).
double scatteringFactor(const std::string& symbol, double s_over_lambda);

/// Атомный номер (0, если элемент неизвестен).
int atomicNumber(const std::string& symbol);

/// Атомная масса, г/моль (0, если элемент неизвестен).
double atomicMass(const std::string& symbol);

}  // namespace xrd
