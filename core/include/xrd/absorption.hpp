#pragma once

// ---------------------------------------------------------------------------
// Массовые коэффициенты поглощения рентгеновского излучения.
//
// Данные — NIST «X-Ray Mass Attenuation Coefficients» (Hubbell & Seltzer),
// таблица 3 (элементарные среды). Таблица перенесена в ядро C++ скриптом
// tools/gen_core_tables.py из xrdtoolkit/data/attenuation.json — так ядро и
// эталонный Python-конвейер считают одно и то же.
//
// Между узлами таблицы интерполяция логарифмическая (log μ/ρ по log E) —
// так же, как в самом XCOM. На абсорбционных краях (две строки с одной
// энергией) берётся значение «за краем».
// ---------------------------------------------------------------------------

#include <string>

namespace xrd {

/// Постоянная Планка в кэВ·Å: E[кэВ] = 12.3984 / λ[Å].
constexpr double kPlanckKeVAngstrom = 12.398419843320026;

/// Энергия фотона в кэВ по длине волны в Å.
/// @param wavelength_A  длина волны, Å
/// @return энергия, кэВ
double energyFromWavelength(double wavelength_A);

/// Массовый коэффициент поглощения элемента, см²/г.
/// @param symbol      химический символ
/// @param energy_keV  энергия фотона, кэВ
/// @return μ/ρ, см²/г; 0, если элемента нет в таблице
double muOverRho(const std::string& symbol, double energy_keV);

/// Массовый коэффициент поглощения элемента по длине волны, см²/г.
double muOverRhoFromWavelength(const std::string& symbol, double wavelength_A);

/// Массовый коэффициент поглощения вещества, см²/г.
///
/// Коэффициенты элементов усредняются по массовым долям:
/// μ/ρ = Σ wᵢ·(μ/ρ)ᵢ.
/// @param formula      химическая формула
/// @param wavelength_A длина волны, Å
/// @return μ/ρ, см²/г; 0, если формулу разобрать не удалось
double phaseMuOverRho(const std::string& formula, double wavelength_A);

/// Поправочный множитель поглощения 1 / (1 + μ/ρ).
///
/// Именно этим множителем отличается интенсивность фазы в матрице от
/// интенсивности «чистой» фазы; он входит в определение коэффициента
/// рассеяния (I/Ic).
double absorptionCorrection(double mu_over_rho);

/// Есть ли элемент в таблице поглощения.
bool hasAttenuationData(const std::string& symbol);

}  // namespace xrd
