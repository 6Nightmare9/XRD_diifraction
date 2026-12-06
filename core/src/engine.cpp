#include "xrd/engine.hpp"

#include "xrd/crystal.hpp"
#include "xrd/ranking.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace xrd {
namespace {

// --- численные константы (как в эталоне xrdtoolkit/crystal.py) -------------

constexpr double kPi = 3.14159265358979323846;
constexpr double kDeg2Rad = kPi / 180.0;
constexpr double kFwhmToSigma = 1.0 / (2.0 * std::sqrt(2.0 * std::log(2.0)));
constexpr double kTchMixFactor = 1.36603;
constexpr double kTchMixOffset = 0.36603;
/// во сколько FWHM считать «окном» отражения (PROFILE_WINDOW_FWHM эталона)
constexpr double kProfileWindowFwhm = 12.0;
/// шаг конечных разностей: как у scipy (rel_step = sqrt(eps))
constexpr double kJacRelStep = 1.4901161193847656e-08;  // sqrt(DBL_EPSILON)

/// Параметры, значимые для кристаллической системы (CRYSTAL_CELL_PARAMS).
const std::vector<std::string>& cellParamNames(CrystalSystem system) {
    static const std::vector<std::string> triclinic = {"a", "b", "c", "alpha", "beta", "gamma"};
    static const std::vector<std::string> monoclinic = {"a", "b", "c", "beta"};
    static const std::vector<std::string> orthorhombic = {"a", "b", "c"};
    static const std::vector<std::string> tetragonal = {"a", "c"};
    static const std::vector<std::string> hexagonal = {"a", "c"};
    static const std::vector<std::string> rhombohedral = {"a", "alpha"};
    static const std::vector<std::string> cubic = {"a"};
    switch (system) {
        case CrystalSystem::Triclinic: return triclinic;
        case CrystalSystem::Monoclinic: return monoclinic;
        case CrystalSystem::Orthorhombic: return orthorhombic;
        case CrystalSystem::Tetragonal: return tetragonal;
        case CrystalSystem::Hexagonal: return hexagonal;
        case CrystalSystem::Rhombohedral: return rhombohedral;
        case CrystalSystem::Cubic: return cubic;
    }
    return cubic;
}

// ---------------------------------------------------------------------------
// Метрический тензор и d(hkl)
// ---------------------------------------------------------------------------

/// Метрический тензор и обращение матрицы — общие с расчётами по структуре:
/// xrd/crystal.hpp (crystal.cpp). Здесь используются без изменений.

// ---------------------------------------------------------------------------
// Профильные функции
// ---------------------------------------------------------------------------

/// Псевдо-Войг (порт pseudo_voigt эталона).
double pseudoVoigtValue(double x, double center, double fwhm, double mixing) {
    const double width = std::max(fwhm, 1e-9);
    const double eta = std::min(std::max(mixing, 0.0), 1.0);
    const double sigma = width * kFwhmToSigma;
    const double dx = x - center;
    const double gauss = std::exp(-0.5 * (dx / sigma) * (dx / sigma)) / (sigma * std::sqrt(2.0 * kPi));
    const double half = 0.5 * width;
    const double lorentz = half / (kPi * (dx * dx + half * half));
    return (1.0 - eta) * gauss + eta * lorentz;
}

/// Псевдо-Войг с преобразованной нормировкой ТЧ (TCH-1).
double tchPseudoVoigtValue(double x, double center, double fwhm, double mixing) {
    const double width = std::max(fwhm, 1e-9);
    double eta = std::min(std::max(mixing, 0.0), 1.0);
    eta = std::min(std::max(kTchMixFactor * (eta - kTchMixOffset), 0.0), 1.0);
    return pseudoVoigtValue(x, center, width, eta);
}

/// Пересечение уровня half по линейной интерполяции.
double interpCross(double x0, double y0, double x1, double y1, double level) {
    if (y1 == y0) return x0;
    return x0 + (level - y0) * (x1 - x0) / (y1 - y0);
}

/// Численная ширина на половине высоты пика (линейная интерполяция).
double measureFwhm(const std::vector<double>& x, const std::vector<double>& y, double center) {
    if (x.empty()) return std::numeric_limits<double>::quiet_NaN();
    double peak = y[0];
    for (double v : y) peak = std::max(peak, v);
    const double half = 0.5 * peak;
    std::size_t idx = 0;
    double best = std::abs(x[0] - center);
    for (std::size_t i = 1; i < x.size(); ++i) {
        if (std::abs(x[i] - center) < best) { best = std::abs(x[i] - center); idx = i; }
    }
    bool have_left = false, have_right = false;
    double left = 0.0, right = 0.0;
    for (std::size_t i = idx; i > 0; --i) {
        if (y[i] <= half && half <= y[i + 1]) {
            left = interpCross(x[i], y[i], x[i + 1], y[i + 1], half);
            have_left = true;
            break;
        }
    }
    for (std::size_t i = idx; i + 1 < y.size(); ++i) {
        if (y[i] >= half && half >= y[i + 1]) {
            right = interpCross(x[i], y[i], x[i + 1], y[i + 1], half);
            have_right = true;
            break;
        }
    }
    if (!have_left || !have_right) return std::numeric_limits<double>::quiet_NaN();
    return right - left;
}

/// Интеграл трапециями (аналог np.trapezoid).
double trapezoidArea(const std::vector<double>& x, const std::vector<double>& y) {
    if (x.size() < 2) return 0.0;
    double area = 0.0;
    for (std::size_t i = 0; i + 1 < x.size(); ++i) {
        area += 0.5 * (y[i] + y[i + 1]) * (x[i + 1] - x[i]);
    }
    return area;
}

// ---------------------------------------------------------------------------
// Внутренние структуры
// ---------------------------------------------------------------------------

/// Описание одного параметра уточнения (порт ParamSpec эталона).
struct ParamSpec {
    std::string name;
    std::string kind;   ///< zero_shift | cell | mixing | fwhm | size | strain | background
    double value = 0.0;
    double lower = 0.0;
    double upper = 0.0;
    bool refine = false;
    int phase_index = -1;
    std::string key;    ///< имя параметра ячейки: a | b | c | alpha | beta | gamma
};

/// Значение параметра ячейки по имени.
double cellValue(const Cell& cell, const std::string& name) {
    if (name == "a") return cell.a;
    if (name == "b") return cell.b;
    if (name == "c") return cell.c;
    if (name == "alpha") return cell.alpha;
    if (name == "beta") return cell.beta;
    if (name == "gamma") return cell.gamma;
    return 0.0;
}

/// Запись значения параметра ячейки по имени.
void setCellValue(Cell* cell, const std::string& name, double value) {
    if (name == "a") cell->a = value;
    else if (name == "b") cell->b = value;
    else if (name == "c") cell->c = value;
    else if (name == "alpha") cell->alpha = value;
    else if (name == "beta") cell->beta = value;
    else if (name == "gamma") cell->gamma = value;
}

/// Причина, по которой параметр решётки не уточняется: ограничение
/// симметрии кристаллической системы.
///
/// Формулировки совпадают с cellSymmetryConstraints() — это один и тот же
/// список ограничений, только по параметрам.
std::string symmetryReason(CrystalSystem system, const std::string& name) {
    switch (system) {
        case CrystalSystem::Cubic:
            if (name == "b" || name == "c") return "ограничение симметрии: a = b = c";
            return "ограничение симметрии: α = β = γ = 90°";
        case CrystalSystem::Tetragonal:
            if (name == "b") return "ограничение симметрии: a = b";
            return "ограничение симметрии: α = β = γ = 90°";
        case CrystalSystem::Orthorhombic:
            return "ограничение симметрии: α = β = γ = 90°";
        case CrystalSystem::Hexagonal:
            if (name == "b") return "ограничение симметрии: b = a";
            if (name == "gamma") return "ограничение симметрии: γ = 120°";
            return "ограничение симметрии: α = β = 90°";
        case CrystalSystem::Rhombohedral:
            if (name == "b" || name == "c") return "ограничение симметрии: b = c = a";
            return "ограничение симметрии: α = β = γ";
        case CrystalSystem::Monoclinic:
            return "ограничение симметрии: α = γ = 90°";
        case CrystalSystem::Triclinic:
            break;
    }
    return "параметр не независим в установке системы";
}

/// Компонент спектра излучения одного отражения (одна линия в профиле).
struct CompLine {
    int comp_index = 0;
    double two_theta = 0.0;            ///< 2θ с учётом нулевого сдвига
    double two_theta_no_shift = 0.0;   ///< 2θ без нулевого сдвига
    double fwhm = 0.0;                 ///< ширина при угле этой компоненты
    int lo = 0, hi = 0;                ///< окно в сетке 2θ
    std::vector<double> profile;       ///< нормированный профиль на [lo, hi)
    int overlap_group = 0;             ///< номер группы перекрытия
    int overlap_size = 1;              ///< число членов группы перекрытия
    std::string group_id;              ///< "g1", "g2", …
    double weight = 1.0;               ///< нормированный вес компоненты в спектре
};

/// Одно отражение hkl: общий d_hkl, одна суммарная площадь, несколько
/// компонентов спектра (дублет Kα1/Kα2).
struct ReflUnit {
    int phase_index = -1;
    int hkl_index = -1;
    Hkl hkl;
    std::string phase_id;
    double d = 0.0;
    int multiplicity = 1;
    std::vector<CompLine> comps;
    int lo = 0, hi = 0;                 ///< объединённое окно компонентов
    std::vector<double> combined;       ///< взвешенная сумма профилей компонентов
    double area = 0.0;                  ///< суммарная интегральная интенсивность
    std::string reflection_id;          ///< общий идентификатор отражения hkl
};

/// Нормированные веса компонентов спектра (пропорциональны intensity_ratio).
std::vector<double> spectrumWeights(const std::vector<SpectrumComponent>& spectrum) {
    std::vector<double> weights(spectrum.size(), 0.0);
    double sum = 0.0;
    for (const SpectrumComponent& comp : spectrum) sum += std::max(comp.intensity_ratio, 0.0);
    if (spectrum.empty()) return weights;
    if (sum <= 0.0) {
        for (double& w : weights) w = 1.0 / static_cast<double>(spectrum.size());
        return weights;
    }
    for (std::size_t i = 0; i < spectrum.size(); ++i) {
        weights[i] = std::max(spectrum[i].intensity_ratio, 0.0) / sum;
    }
    return weights;
}

/// Аналог np.searchsorted(side="left").
std::size_t lowerBound(const std::vector<double>& v, double value) {
    return static_cast<std::size_t>(std::lower_bound(v.begin(), v.end(), value) - v.begin());
}

/// Аналог np.searchsorted(side="right").
std::size_t upperBound(const std::vector<double>& v, double value) {
    return static_cast<std::size_t>(std::upper_bound(v.begin(), v.end(), value) - v.begin());
}

/// Матрица полиномов Лежандра на [-1, 1] (порт _legendre_design).
std::vector<std::vector<double>> legendreDesign(const std::vector<double>& x, int degree) {
    const std::size_t n = x.size();
    const int cols = degree + 1;
    std::vector<std::vector<double>> design(n, std::vector<double>(static_cast<std::size_t>(cols), 0.0));
    if (n == 0) return design;
    const double span = x.back() - x.front();
    for (std::size_t i = 0; i < n; ++i) {
        const double u = (span > 0.0) ? (2.0 * (x[i] - x.front()) / span - 1.0) : 0.0;
        design[i][0] = 1.0;
        if (degree >= 1) design[i][1] = u;
        for (int k = 2; k <= degree; ++k) {
            design[i][static_cast<std::size_t>(k)] =
                ((2 * k - 1) * u * design[i][static_cast<std::size_t>(k - 1)] -
                 (k - 1) * design[i][static_cast<std::size_t>(k - 2)]) / static_cast<double>(k);
        }
    }
    return design;
}

// ---------------------------------------------------------------------------
// Общий путь разрешения весов
// ---------------------------------------------------------------------------

}  // namespace

namespace {

/// Пригоден ли набор весов: длина совпадает с числом точек, все значения
/// конечны и строго положительны.
bool weightsUsable(const std::vector<double>& weights, std::size_t n) {
    if (n == 0 || weights.size() != n) return false;
    for (double w : weights) {
        if (!std::isfinite(w) || w <= 0.0) return false;
    }
    return true;
}

/// Совпадают ли два набора весов (с допуском по относительной величине).
bool weightsEqual(const std::vector<double>& a, const std::vector<double>& b) {
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const double scale = std::max(std::fabs(a[i]), std::fabs(b[i]));
        if (scale <= 0.0) continue;
        if (std::fabs(a[i] - b[i]) > 1e-12 * scale) return false;
    }
    return true;
}

/// Дисперсия пуассоновской модели счётчиков по точкам.
///
/// Сигнал для статистики счёта — weights_source (по умолчанию сам сигнал),
/// к нему добавляется вычтенный на предобработке фон: в шкале R-факторов
/// наблюдаемая интенсивность равна Iсигнал + Δфона.
std::vector<double> countsVariance(const std::vector<double>& y,
                                    const std::vector<double>* weights_source,
                                    const std::vector<double>* background_offset,
                                    double noise_gain) {
    const std::size_t n = y.size();
    std::vector<double> variance(n, 1.0);
    const double gain2 = noise_gain * noise_gain;
    for (std::size_t i = 0; i < n; ++i) {
        double counts = y[i];
        if (weights_source != nullptr && weights_source->size() == n) counts = (*weights_source)[i];
        if (background_offset != nullptr && i < background_offset->size()) {
            counts += (*background_offset)[i];
        }
        variance[i] = std::max(counts, 1.0) * gain2;
    }
    return variance;
}

}  // namespace

ResolvedWeights resolveWeights(const std::vector<double>& y,
                                const std::vector<double>* explicit_weights,
                                const std::vector<double>* sigma,
                                const std::vector<double>* weights_source,
                                const std::vector<double>* background_offset,
                                const RefineConfig& cfg,
                                double noise_gain) {
    const std::size_t n = y.size();
    ResolvedWeights out;
    if (n == 0) {
        out.values.clear();
        out.scheme = kWeightsUnit;
        out.source = "unit";
        return out;
    }
    const bool counts_branch = cfg.counts || cfg.weights_scheme == kWeightsFromCounts;

    // --- 1) явные веса: высший приоритет -------------------------------
    //
    // Если состояние измерения задаёт веса явно, это решение пользователя:
    // молча подменять его моделью неопределённостей нельзя. Схема при этом
    // определяется по совпадению с модельными весами, чтобы статистические
    // величины (χ², GOF, Rexp) остались доступны там, где модель
    // неопределённостей действительно подтверждена.
    if (explicit_weights != nullptr && weightsUsable(*explicit_weights, n)) {
        out.values = *explicit_weights;
        out.source = "weights";
        if (sigma != nullptr && sigma->size() == n) {
            std::vector<double> from_sigma(n, 0.0);
            bool sigma_ok = true;
            for (std::size_t i = 0; i < n; ++i) {
                const double s = (*sigma)[i];
                if (!std::isfinite(s) || s <= 0.0) { sigma_ok = false; break; }
                from_sigma[i] = 1.0 / (s * s);
            }
            if (sigma_ok && weightsEqual(out.values, from_sigma)) {
                out.scheme = kWeightsFromSigma;
                out.note =
                    "явные веса совпадают с 1/σᵢ² — применена схема «poisson_from_sigma»";
                return out;
            }
        }
        if (counts_branch) {
            const std::vector<double> variance =
                countsVariance(y, weights_source, background_offset, noise_gain);
            std::vector<double> from_counts(n, 0.0);
            for (std::size_t i = 0; i < n; ++i) from_counts[i] = 1.0 / variance[i];
            if (weightsEqual(out.values, from_counts)) {
                out.scheme = kWeightsFromCounts;
                out.counts_variance = variance;
                out.note =
                    "явные веса совпадают с 1/Var(Iᵢ) — применена схема «poisson_from_counts»";
                return out;
            }
        }
        out.scheme = kWeightsExplicit;
        out.note =
            "применены явно заданные веса (input.weights); они имеют приоритет над σ";
        return out;
    }

    // --- 2) σ → 1/σᵢ² ---------------------------------------------------
    if (sigma != nullptr && sigma->size() == n) {
        bool sigma_ok = true;
        for (double s : *sigma) {
            if (!std::isfinite(s) || s <= 0.0) { sigma_ok = false; break; }
        }
        if (sigma_ok) {
            out.values.assign(n, 0.0);
            for (std::size_t i = 0; i < n; ++i) out.values[i] = 1.0 / ((*sigma)[i] * (*sigma)[i]);
            out.scheme = kWeightsFromSigma;
            out.source = "sigma";
            out.note = "веса 1/σᵢ² (столбец неопределённостей интенсивности)";
            return out;
        }
    }

    // --- 3) пуассоновская модель счётчиков → 1/Var(Iᵢ) ------------------
    if (counts_branch) {
        out.counts_variance = countsVariance(y, weights_source, background_offset, noise_gain);
        out.values.assign(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) out.values[i] = 1.0 / out.counts_variance[i];
        out.scheme = kWeightsFromCounts;
        out.source = "counts";
        out.note = "веса 1/Var(Iᵢ) (пуассоновская модель счётчиков)";
        return out;
    }

    // --- 4) равные веса --------------------------------------------------
    out.values.assign(n, 1.0);
    out.scheme = kWeightsUnit;
    out.source = "unit";
    out.note = "равные веса (wᵢ = 1)";
    return out;
}

// ---------------------------------------------------------------------------
// Движок уточнения
// ---------------------------------------------------------------------------

namespace {

class Engine {
public:
    Engine(std::vector<double> x,
           std::vector<double> y,
           std::vector<ReferencePhase> phases,
           std::vector<SpectrumComponent> spectrum,
           RefineConfig cfg,
           const std::vector<double>* sigma,
           const std::vector<double>* background,
           const std::vector<double>* background_offset,
           const std::vector<double>* weights_source,
           double noise_gain,
           const ResolvedWeights* weights);

    RefineResult run();

    const std::vector<double>& weights() const { return weights_; }
    const std::string& weightsScheme() const { return weights_scheme_; }
    const std::vector<double>& x() const { return x_; }
    const std::vector<double>& y() const { return y_; }

private:
    void buildParams();
    void buildWeights();
    /// Примечание к схеме весов для отчёта: фактическая схема, название и
    /// значение целевой функции, оговорки о применимости пуассоновской
    /// модели счётчиков.
    std::string weightsNoteForReport() const;
    std::vector<ReflUnit> computeReflections(const std::vector<double>& full) const;
    std::vector<double> backgroundModel(const std::vector<double>& full) const;
    std::vector<double> modelFromIntensities(const std::vector<ReflUnit>& refs,
                                             const std::vector<double>& areas,
                                             const std::vector<double>& background) const;
    void leBailUpdate(const std::vector<ReflUnit>& refs,
                       std::vector<double>& areas,
                       std::vector<double>& model,
                       const std::vector<double>& background) const;
    std::vector<double> initialIntensities(const std::vector<ReflUnit>& refs) const;
    void assignOverlapGroups(std::vector<ReflUnit>& refs) const;
    double widthFor(int phase_index, double two_theta, double wavelength,
                    const std::vector<double>& full) const;
    Cell phaseCell(int phase_index, const std::vector<double>& full) const;
    double phaseMixing(int phase_index, const std::vector<double>& full) const;
    double zeroShift(const std::vector<double>& full) const;
    std::vector<double> unpack(const std::vector<double>& x_free) const;

    std::vector<double> x_, y_;
    std::vector<ReferencePhase> phases_;
    std::vector<SpectrumComponent> spectrum_;
    RefineConfig cfg_;
    std::vector<double> sigma_;
    std::vector<double> fixed_background_;
    std::vector<double> background_offset_;
    std::vector<double> weights_source_;
    std::vector<double> weights_;
    /// Явно разрешённые веса (если заданы вызывающим кодом).
    ResolvedWeights explicit_weights_;
    std::vector<double> counts_variance_;
    std::string weights_scheme_ = kWeightsUnit;
    std::string weights_requested_;  ///< схема весов, запрошенная конфигурацией
    std::string weights_note_;       ///< расхождение с фактической схемой (если есть)
    std::vector<ParamSpec> params_;
    std::vector<int> free_idx_;
    std::vector<std::vector<double>> bg_design_;
    bool residual_background_ = false;
    std::vector<double> spectrum_weights_;
    int n_background_params_ = 0;
    double noise_gain_ = 1.0;
    std::vector<double> phase_rir_;
    bool tch_profile_ = false;   ///< профиль Томпсона–Кокса–Хастингса
};

Engine::Engine(std::vector<double> x,
               std::vector<double> y,
               std::vector<ReferencePhase> phases,
               std::vector<SpectrumComponent> spectrum,
               RefineConfig cfg,
               const std::vector<double>* sigma,
               const std::vector<double>* background,
               const std::vector<double>* background_offset,
               const std::vector<double>* weights_source,
               double noise_gain,
               const ResolvedWeights* weights)
    : x_(std::move(x)), y_(std::move(y)), phases_(std::move(phases)),
      spectrum_(std::move(spectrum)), cfg_(std::move(cfg)) {
    if (x_.size() != y_.size()) {
        throw std::invalid_argument("размеры массивов углов и интенсивностей не совпадают");
    }
    if (x_.size() < 2) {
        throw std::invalid_argument("для уточнения нужно не менее двух точек профиля");
    }
    if (phases_.empty()) {
        throw std::invalid_argument("модель не содержит ни одной фазы");
    }
    if (spectrum_.empty()) {
        spectrum_.push_back(SpectrumComponent());
    }
    if (sigma != nullptr) sigma_ = *sigma;
    // Фон и вычтенный фон приводятся к длине сигнала: их размер может
    // отличаться (фон по полиному покрывает не все точки), а дальше по ним
    // идут индексы по сигналу — без приведения был выход за границы.
    fixed_background_.assign(x_.size(), 0.0);
    if (background != nullptr) {
        for (std::size_t i = 0; i < x_.size() && i < background->size(); ++i) {
            fixed_background_[i] = (*background)[i];
        }
    }
    background_offset_.assign(x_.size(), 0.0);
    if (background_offset != nullptr) {
        for (std::size_t i = 0; i < x_.size() && i < background_offset->size(); ++i) {
            background_offset_[i] = (*background_offset)[i];
        }
    }
    weights_source_ = y_;
    if (weights_source != nullptr) weights_source_ = *weights_source;
    if (noise_gain <= 0.0) noise_gain = 1.0;
    noise_gain_ = noise_gain;
    // Явно разрешённые веса (общий путь разрешения — resolveWeights):
    // они приходят уже разобранными, вместе со схемой и пояснением.
    if (weights != nullptr) explicit_weights_ = *weights;

    // Режим "auto" (как в эталоне): остаточный фон, если фон не задан заранее.
    if (cfg_.background_mode == "auto") {
        residual_background_ = (background == nullptr);
    } else {
        residual_background_ = (cfg_.background_mode == "residual");
    }
    tch_profile_ = (cfg_.profile_model == "thompson_cox_hastings" || cfg_.profile_model == "tch");
    buildParams();
    buildWeights();
    spectrum_weights_ = spectrumWeights(spectrum_);
    phase_rir_.assign(phases_.size(), 0.0);
    for (std::size_t i = 0; i < phases_.size(); ++i) {
        phase_rir_[i] = phases_[i].has_rir ? phases_[i].rir : 0.0;
    }
}

void Engine::buildParams() {
    params_.clear();
    free_idx_.clear();

    ParamSpec zero;
    zero.name = "zero_shift_deg";
    zero.kind = "zero_shift";
    zero.value = cfg_.zero_shift;
    zero.lower = cfg_.zero_min;
    zero.upper = cfg_.zero_max;
    zero.refine = cfg_.refine_zero_shift;
    params_.push_back(zero);

    const bool williamson = (cfg_.width_model == "williamson_hall");
    for (std::size_t p = 0; p < phases_.size(); ++p) {
        const ReferencePhase& phase = phases_[p];
        const int phase_index = static_cast<int>(p);
        // Параметры ячейки, значимые для кристаллической системы.
        for (const std::string& name : cellParamNames(phase.system)) {
            const double base = cellValue(phase.cell, name);
            ParamSpec spec;
            spec.name = phase.phase_id + ".cell." + name;
            spec.kind = "cell";
            spec.value = base;
            spec.phase_index = phase_index;
            spec.key = name;
            // Спецификация фазы из модели («cell_refine») — источник указаний
            // по конкретному параметру: уточнять ли его и в каких границах.
            // Спецификации нет — решение принимает общий переключатель
            // уточнения ячейки (--refine-cell в CLI, переключатель в окне).
            const CellRefineSpec* phase_spec = nullptr;
            for (const CellRefineSpec& item : phase.cell_refine) {
                if (item.name == name) {
                    phase_spec = &item;
                    break;
                }
            }
            // Общий переключатель уточнения ячейки (--refine-cell в CLI,
            // переключатель в окне) — главный: без него ячейка не уточняется
            // ни для одной фазы. Спецификация фазы уточняет решение: какие
            // параметры уточняются и в каких границах.
            const bool want_refine =
                cfg_.refine_cell && (phase_spec == nullptr || phase_spec->refine);
            // Абсолютные границы приоритетнее относительных границ общей
            // конфигурации: сначала границы из спецификации фазы, затем
            // абсолютные границы фазы (cell_min/cell_max), затем ±cell_rel_bounds.
            const bool spec_bounds = (phase_spec != nullptr && phase_spec->has_bounds);
            const bool phase_bounds =
                (name == "a" && phase.cell_min > 0.0 && phase.cell_max > phase.cell_min);
            spec.refine = want_refine;
            if (want_refine) {
                if (spec_bounds) {
                    spec.lower = phase_spec->lower;
                    spec.upper = phase_spec->upper;
                } else if (phase_bounds) {
                    spec.lower = phase.cell_min;
                    spec.upper = phase.cell_max;
                } else {
                    spec.lower = base * (1.0 - cfg_.cell_rel_bounds);
                    spec.upper = base * (1.0 + cfg_.cell_rel_bounds);
                }
            } else {
                spec.lower = base;
                spec.upper = base;
            }
            params_.push_back(spec);
        }
        ParamSpec mixing;
        mixing.name = phase.phase_id + ".mixing";
        mixing.kind = "mixing";
        mixing.value = cfg_.mixing;
        mixing.lower = 0.0;
        mixing.upper = 1.0;
        mixing.refine = cfg_.refine_mixing;
        mixing.phase_index = phase_index;
        params_.push_back(mixing);

        // Индивидуальные значения ширины фазы (если заданы) заменяют общие.
        const double phase_size = phase.has_individual_width ? phase.size_nm : cfg_.size_nm;
        const double phase_strain = phase.has_individual_width ? phase.strain : cfg_.strain;
        if (!williamson) {
            ParamSpec fwhm;
            fwhm.name = phase.phase_id + ".fwhm_deg";
            fwhm.kind = "fwhm";
            fwhm.value = cfg_.fwhm_deg;
            fwhm.lower = cfg_.fwhm_min;
            fwhm.upper = cfg_.fwhm_max;
            fwhm.refine = cfg_.refine_fwhm;
            fwhm.phase_index = phase_index;
            params_.push_back(fwhm);
        } else {
            ParamSpec size;
            size.name = phase.phase_id + ".size_nm";
            size.kind = "size";
            size.value = phase_size;
            size.lower = cfg_.size_min;
            size.upper = cfg_.size_max;
            size.refine = cfg_.refine_size;
            size.phase_index = phase_index;
            params_.push_back(size);

            ParamSpec strain;
            strain.name = phase.phase_id + ".strain";
            strain.kind = "strain";
            strain.value = phase_strain;
            strain.lower = cfg_.strain_min;
            strain.upper = cfg_.strain_max;
            strain.refine = cfg_.refine_strain;
            strain.phase_index = phase_index;
            params_.push_back(strain);
        }
    }

    if (residual_background_) {
        double bound = 1.0;
        for (double v : y_) bound = std::max(bound, std::abs(v));
        bg_design_ = legendreDesign(x_, cfg_.residual_degree);
        n_background_params_ = cfg_.residual_degree + 1;
        for (int i = 0; i < n_background_params_; ++i) {
            ParamSpec spec;
            spec.name = "background.c" + std::to_string(i);
            spec.kind = "background";
            // Начальные коэффициенты можно задать извне — это нужно для
            // сверки «модель при фиксированных параметрах» с эталоном.
            spec.value = (static_cast<std::size_t>(i) < cfg_.background_coefficients.size())
                             ? cfg_.background_coefficients[static_cast<std::size_t>(i)]
                             : 0.0;
            spec.lower = -bound;
            spec.upper = bound;
            spec.refine = cfg_.refine_background;
            params_.push_back(spec);
        }
    }

    for (std::size_t i = 0; i < params_.size(); ++i) {
        if (params_[i].refine && params_[i].upper > params_[i].lower) {
            free_idx_.push_back(static_cast<int>(i));
        }
    }
}

void Engine::buildWeights() {
    // Схему весов определяет общий путь разрешения (xrd::resolveWeights):
    // явные веса → σ → счётчики → равные. Тот же путь использует ранжирование,
    // поэтому Rwp фоновой, активной и совместной моделей считаются в одной
    // шкале.
    weights_requested_ = cfg_.weights_scheme.empty() ? std::string(kWeightsUnit)
                                                   : cfg_.weights_scheme;
    const std::vector<double>* sigma_ptr = sigma_.empty() ? nullptr : &sigma_;
    const std::vector<double>* explicit_ptr =
        explicit_weights_.values.empty() ? nullptr : &explicit_weights_.values;
    const ResolvedWeights resolved = resolveWeights(
        y_, explicit_ptr, sigma_ptr, &weights_source_, &background_offset_, cfg_, noise_gain_);
    weights_ = resolved.values;
    weights_scheme_ = resolved.scheme;
    counts_variance_ = resolved.counts_variance;
    if (weights_.size() != y_.size()) weights_.assign(y_.size(), 1.0);
    // Расхождение с запрошенной схемой фиксируется явно: веса уточнения
    // определяются моделью неопределённостей, а не только пожеланием.
    if (weights_requested_ != weights_scheme_) {
        weights_note_ = "запрошенная схема весов «" + weights_requested_ +
                        "» не применена: применена схема «" + weights_scheme_ + "»";
        if (weights_scheme_ == kWeightsFromSigma) {
            weights_note_ = "запрошенная схема весов «" + weights_requested_ +
                            "» не применена: в данных есть столбец σ, поэтому "
                            "применена схема «poisson_from_sigma» (веса 1/σᵢ²)";
        } else if (weights_scheme_ == kWeightsFromCounts) {
            weights_note_ = "запрошенная схема весов «" + weights_requested_ +
                            "» не применена: столбца σ в данных нет, применена "
                            "схема «poisson_from_counts» (веса 1/Var(Iᵢ))";
        } else if (weights_scheme_ == kWeightsExplicit) {
            weights_note_ = "запрошенная схема весов «" + weights_requested_ +
                            "» не применена: применены явно заданные веса "
                            "(input.weights) — они имеют приоритет над σ";
        } else {
            weights_note_ = "запрошенная схема весов «" + weights_requested_ +
                            "» не применена: в данных нет столбца σ и данные не "
                            "помечены как счётчики, применены равные веса (wᵢ = 1)";
        }
    }
    // Обоснование фактической схемы весов: пуассоновская модель счётчиков
    // применима только к исходным целым счётам и только по явному выбору
    // пользователя; сглаживание, нормировка и вычитание оценённого фона её
    // разрушают, поэтому это оговаривается в отчёте.
    if (weights_scheme_ == kWeightsFromCounts) {
        std::size_t fractional = 0;
        for (std::size_t i = 0; i < weights_source_.size(); ++i) {
            const double value = weights_source_[i] + background_offset_[i];
            if (!std::isfinite(value)) continue;
            if (std::fabs(value - std::floor(value + 0.5)) > 1e-6) ++fractional;
        }
        std::string basis =
            "пуассоновская модель счётчиков (веса 1/Var(Iᵢ)) применена по "
            "явному выбору пользователя";
        if (fractional == 0) {
            basis += ": исходные интенсивности — целые счёты";
        } else {
            basis += ": исходные интенсивности не выглядят целыми счётами (" +
                     std::to_string(fractional) +
                     " значений с дробной частью) — пуассоновская статистика к "
                     "ним неприменима";
        }
        weights_note_ += (weights_note_.empty() ? "" : "; ") + basis;
    }
}

std::string Engine::weightsNoteForReport() const {
    std::string note = weights_note_;
    const std::string objective =
        (weights_scheme_ == kWeightsUnit)
            ? "равные веса (wᵢ = 1): оптимизатор минимизирует ΣΔIᵢ² (значение "
              "целевой функции = weighted_SSE = SSE); пуассоновская модель "
              "счётчиков не применяется"
            : "веса модели неопределённостей: оптимизатор минимизирует "
              "Σwᵢ·ΔIᵢ² (значение целевой функции = weighted_SSE)";
    if (!note.empty()) note += "; ";
    note += objective;
    return note;
}

std::vector<double> Engine::unpack(const std::vector<double>& x_free) const {
    std::vector<double> full(params_.size(), 0.0);
    for (std::size_t i = 0; i < params_.size(); ++i) full[i] = params_[i].value;
    for (std::size_t i = 0; i < free_idx_.size() && i < x_free.size(); ++i) {
        full[static_cast<std::size_t>(free_idx_[i])] = x_free[i];
    }
    return full;
}

double Engine::zeroShift(const std::vector<double>& full) const {
    for (std::size_t i = 0; i < params_.size(); ++i) {
        if (params_[i].kind == "zero_shift") return full[i];
    }
    return 0.0;
}

Cell Engine::phaseCell(int phase_index, const std::vector<double>& full) const {
    const ReferencePhase& phase = phases_[static_cast<std::size_t>(phase_index)];
    Cell cell = phase.cell;
    for (std::size_t i = 0; i < params_.size(); ++i) {
        if (params_[i].kind != "cell" || params_[i].phase_index != phase_index) continue;
        setCellValue(&cell, params_[i].key, full[i]);
    }
    // Ячейка приводится к виду, который требует система: b = a для
    // тетрагональной и гексагональной, a = b = c и углы 90° для кубической,
    // γ = 120° для гексагональной. Метрический тензор эти компоненты и так
    // не использует, поэтому приведение не меняет межплоскостные расстояния,
    // но показанная в отчёте ячейка становится согласованной с системой
    // (раньше для кубической фазы показывались уточнённое a и прежние b, c).
    return cellWithSymmetry(phase.system, cell);
}

double Engine::phaseMixing(int phase_index, const std::vector<double>& full) const {
    for (std::size_t i = 0; i < params_.size(); ++i) {
        if (params_[i].kind == "mixing" && params_[i].phase_index == phase_index) return full[i];
    }
    return cfg_.mixing;
}

/// Ширина отражения: FWHM (2θ,°) для указанного угла и длины волны.
/// Используются текущие значения параметров (полный вектор), а не начальные:
/// иначе уточняемые размер и деформация не влияли бы на модель.
double Engine::widthFor(int phase_index, double two_theta, double wavelength,
                         const std::vector<double>& full) const {
    if (cfg_.width_model != "williamson_hall") {
        for (std::size_t i = 0; i < params_.size(); ++i) {
            if (params_[i].kind == "fwhm" && params_[i].phase_index == phase_index) return full[i];
        }
        return cfg_.fwhm_deg;
    }
    double size = cfg_.size_nm;
    double strain = cfg_.strain;
    for (std::size_t i = 0; i < params_.size(); ++i) {
        if (params_[i].phase_index != phase_index) continue;
        if (params_[i].kind == "size") size = full[i];
        if (params_[i].kind == "strain") strain = full[i];
    }
    return williamsonHallFwhm(two_theta, size, strain, wavelength, cfg_.wh_K,
                              cfg_.instrument_fwhm_deg, cfg_.instrument_model);
}

// ---------------------------------------------------------------------------
// Решение линейных систем
// ---------------------------------------------------------------------------

/// Решение A x = b методом LDLᵀ (A симметрична). Возвращает false, если
/// разложение невозможно (нужен резервный решатель).
bool solveLdlT(const std::vector<std::vector<double>>& a, const std::vector<double>& b,
               std::vector<double>& x) {
    const std::size_t n = a.size();
    std::vector<std::vector<double>> l(n, std::vector<double>(n, 0.0));
    std::vector<double> d(n, 0.0);
    for (std::size_t j = 0; j < n; ++j) {
        double s = a[j][j];
        for (std::size_t k = 0; k < j; ++k) s -= l[j][k] * l[j][k] * d[k];
        if (!(std::abs(s) > 1e-300)) return false;
        d[j] = s;
        for (std::size_t i = j + 1; i < n; ++i) {
            double t = a[i][j];
            for (std::size_t k = 0; k < j; ++k) t -= l[i][k] * l[j][k] * d[k];
            l[i][j] = t / d[j];
        }
    }
    std::vector<double> y(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        double t = b[i];
        for (std::size_t k = 0; k < i; ++k) t -= l[i][k] * y[k];
        y[i] = t;
    }
    for (std::size_t i = 0; i < n; ++i) y[i] /= d[i];
    x.assign(n, 0.0);
    for (std::size_t ii = n; ii-- > 0;) {
        double t = y[ii];
        for (std::size_t k = ii + 1; k < n; ++k) t -= l[k][ii] * x[k];
        x[ii] = t;
    }
    return true;
}

/// Резервный решатель: метод Гаусса с частичным выбором ведущего элемента.
bool solveGaussPivot(const std::vector<std::vector<double>>& a, const std::vector<double>& b,
                     std::vector<double>& x) {
    const std::size_t n = a.size();
    std::vector<std::vector<double>> m = a;
    std::vector<double> rhs = b;
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t pivot = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            if (std::abs(m[i][k]) > std::abs(m[pivot][k])) pivot = i;
        }
        if (std::abs(m[pivot][k]) < 1e-300) return false;
        if (pivot != k) {
            std::swap(m[pivot], m[k]);
            std::swap(rhs[pivot], rhs[k]);
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            const double factor = m[i][k] / m[k][k];
            if (factor == 0.0) continue;
            for (std::size_t j = k; j < n; ++j) m[i][j] -= factor * m[k][j];
            rhs[i] -= factor * rhs[k];
        }
    }
    x.assign(n, 0.0);
    for (std::size_t ii = n; ii-- > 0;) {
        double t = rhs[ii];
        for (std::size_t j = ii + 1; j < n; ++j) t -= m[ii][j] * x[j];
        x[ii] = t / m[ii][ii];
    }
    return true;
}

/// Решатель линейных систем: сначала LDLᵀ, при неудаче — Гаусс с выбором
/// ведущего элемента.
bool solveLinearSystem(const std::vector<std::vector<double>>& a, const std::vector<double>& b,
                       std::vector<double>& x) {
    // Основной решатель — метод Гаусса с частичным выбором ведущего элемента:
    // он устойчив к плохой обусловленности матрицы нормальных уравнений
    // (она бывает плохо обусловленной, когда параметры ширины линий близки
    // по влиянию на модель). LDLᵀ используется как резервный вариант.
    if (solveGaussPivot(a, b, x)) return true;
    return solveLdlT(a, b, x);
}

// ---------------------------------------------------------------------------
// Оптимизатор: Левенберг–Марквард с ограничениями
// ---------------------------------------------------------------------------

struct LmOptions {
    int max_iterations = 200;
    double xtol = 1e-8, ftol = 1e-8, gtol = 1e-8;
    bool enforce_bounds = true;
};

struct LmOutcome {
    std::vector<double> x;
    int n_iterations = 0;
    int n_function_evals = 0;
    std::string stop_reason = "max_iter";
    std::string message;
    std::vector<double> objective_history;  ///< целевая функция по принятым итерациям
    // --- фактическое условие остановки ---
    std::string stop_criterion;  ///< что измерялось и с каким порогом
    double stop_value = 0.0;      ///< измеренная величина условия
    double stop_threshold = 0.0;  ///< порог, с которым она сравнивалась
};

/// Число в виде строки (шесть значащих цифр) — для сообщений оптимизатора.
std::string formatValue(double value) {
    char buffer[64];
    std::snprintf(buffer, sizeof(buffer), "%.6g", value);
    return std::string(buffer);
}

/// Локализованная подпись условия остановки оптимизатора.
std::string stopReasonLabel(const std::string& stop_reason) {
    if (stop_reason == "xtol") return "сходимость по изменению параметров (xtol)";
    if (stop_reason == "ftol") return "сходимость по изменению целевой функции (ftol)";
    if (stop_reason == "gtol") return "сходимость по градиенту целевой функции (gtol)";
    if (stop_reason == "max_iter") return "достигнуто предельное число итераций (max_iter)";
    if (stop_reason == "no_improvement") {
        return "шаг не улучшает целевую функцию (no_improvement)";
    }
    return "условие остановки «" + stop_reason + "»";
}

/// Проверяет, что подпись условия остановки подтверждается исходным
/// сообщением движка: для xtol, ftol и gtol в сообщении должен присутствовать
/// тот же машинный токен, иначе показываются оба и фиксируется расхождение.
bool stopReasonMatchesMessage(const std::string& stop_reason, const std::string& message) {
    if (message.empty()) return false;
    if (stop_reason == "xtol" || stop_reason == "ftol" || stop_reason == "gtol") {
        return message.find(stop_reason) != std::string::npos;
    }
    if (stop_reason == "max_iter") {
        return message.find("max_iter") != std::string::npos ||
               message.find("итерац") != std::string::npos;
    }
    if (stop_reason == "no_improvement") {
        return message.find("no_improvement") != std::string::npos ||
               message.find("демпфирование") != std::string::npos;
    }
    return true;
}


/// Метод Левенберга–Маркварда с ограничениями (bounds), масштабированием
/// Маркварта и поиском по длине шага. Якобиан — конечные разности
/// (шаг sqrt(eps)·max(|x|, 1), как у scipy).
///
/// Нормальные уравнения решаются как (JᵀJ + λ·diag(JᵀJ))·δ = −Jᵀr: при
/// отклонении шага демпфирование усиливается, при успехе ослабляется.
/// Длина шага подбирается поиском (1, 1/2, 1/4, …) — это делает оптимизатор
/// устойчивым к нелинейности модели (итерация Le Bail делает зависимость
/// невязок от параметров существенно нелинейной, и шаг Гаусса–Ньютона в
/// такой модели часто недопустимо велик).
LmOutcome solveLm(const std::vector<double>& x0,
                   const std::vector<double>& lower,
                   const std::vector<double>& upper,
                   const LmOptions& opt,
                   const std::function<void(const std::vector<double>&, std::vector<double>&)>& residual,
                   const std::function<void(double)>& on_step) {
    LmOutcome out;
    out.x = x0;
    const std::size_t n = x0.size();
    if (n == 0) {
        out.stop_reason = "max_iter";
        out.message = "свободные параметры не уточнялись";
        out.stop_criterion = "свободные параметры не уточнялись (n = 0)";
        return out;
    }
    std::vector<double> r, r_new;
    residual(out.x, r);
    out.n_function_evals = 1;
    double f = 0.0;
    for (double v : r) f += 0.5 * v * v;

    std::vector<std::vector<double>> jac(r.size(), std::vector<double>(n, 0.0));
    std::vector<double> grad(n, 0.0);
    std::vector<std::vector<double>> hess(n, std::vector<double>(n, 0.0));
    std::vector<double> delta(n, 0.0);
    double lambda = 1e-3;
    static const double kAlpha[] = {1.0, 0.5, 0.25, 0.125, 0.0625};

    for (int iter = 0; iter < opt.max_iterations; ++iter) {
        // --- якобиан конечными разностями ---
        // Шаг возмущения — как в scipy: h = sqrt(eps)·max(|x|, 1) в сторону
        // увеличения параметра; если возмущённая точка вышла за границу, она
        // прижимается к границе (как в эталоне). Если прижать некуда (параметр
        // уже на верхней границе), столбец якобиана обнуляется.
        for (std::size_t j = 0; j < n; ++j) {
            const double h = kJacRelStep * std::max(std::abs(out.x[j]), 1.0);
            std::vector<double> xp = out.x;
            xp[j] += h;
            if (opt.enforce_bounds) {
                if (xp[j] > upper[j]) xp[j] = upper[j];
                if (xp[j] < lower[j]) xp[j] = lower[j];
            }
            const double step = xp[j] - out.x[j];
            if (step == 0.0) {
                for (std::size_t i = 0; i < r.size(); ++i) jac[i][j] = 0.0;
                continue;
            }
            std::vector<double> rp;
            residual(xp, rp);
            out.n_function_evals++;
            for (std::size_t i = 0; i < r.size(); ++i) {
                jac[i][j] = (rp[i] - r[i]) / step;
            }
        }
        // --- градиент и гессиан нормальных уравнений ---
        for (std::size_t j = 0; j < n; ++j) {
            double g = 0.0;
            for (std::size_t i = 0; i < r.size(); ++i) g += jac[i][j] * r[i];
            grad[j] = g;
        }
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t k = j; k < n; ++k) {
                double s = 0.0;
                for (std::size_t i = 0; i < r.size(); ++i) s += jac[i][j] * jac[i][k];
                hess[j][k] = s;
                hess[k][j] = s;
            }
        }
        // --- проверка сходимости по градиенту (проецированному на границы) ---
        double gmax = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            double gj = grad[j];
            if (opt.enforce_bounds) {
                if (out.x[j] <= lower[j] + 1e-12 && gj > 0.0) gj = 0.0;
                if (out.x[j] >= upper[j] - 1e-12 && gj < 0.0) gj = 0.0;
            }
            gmax = std::max(gmax, std::abs(gj));
        }
        if (gmax < opt.gtol) {
            out.stop_reason = "gtol";
            out.message = "выполнено условие сходимости по градиенту (gtol)";
            out.stop_value = gmax;
            out.stop_threshold = opt.gtol;
            out.stop_criterion = "‖∇F‖∞ = " + formatValue(gmax) +
                                " < gtol = " + formatValue(opt.gtol);
            break;
        }
        // --- шаг: масштабирование Маркварта ---
        std::vector<std::vector<double>> a = hess;
        for (std::size_t j = 0; j < n; ++j) {
            a[j][j] += lambda * ((hess[j][j] > 0.0) ? hess[j][j] : 1.0);
        }
        std::vector<double> rhs(n, 0.0);
        for (std::size_t j = 0; j < n; ++j) rhs[j] = -grad[j];
        if (!solveLinearSystem(a, rhs, delta)) {
            lambda *= 10.0;
            if (lambda > 1e14) {
                out.stop_reason = "no_improvement";
                out.message = "шаг не улучшает целевую функцию (демпфирование исчерпано)";
                out.stop_value = lambda;
                out.stop_threshold = 1e14;
                out.stop_criterion = "λ = " + formatValue(lambda) +
                                    " > 1e+14 (демпфирование исчерпано)";
                break;
            }
            continue;
        }
        // --- поиск по длине шага ---
        bool accepted = false;
        for (double alpha : kAlpha) {
            std::vector<double> x_new(n, 0.0);
            for (std::size_t j = 0; j < n; ++j) {
                x_new[j] = out.x[j] + alpha * delta[j];
                if (opt.enforce_bounds) {
                    x_new[j] = std::min(std::max(x_new[j], lower[j]), upper[j]);
                }
            }
            double dx_norm = 0.0, x_norm = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                dx_norm += (x_new[j] - out.x[j]) * (x_new[j] - out.x[j]);
                x_norm += out.x[j] * out.x[j];
            }
            dx_norm = std::sqrt(dx_norm);
            x_norm = std::sqrt(x_norm);
            if (dx_norm < opt.xtol * (opt.xtol + x_norm)) {
                out.stop_reason = "xtol";
                out.message = "выполнено условие сходимости по изменению параметров (xtol)";
                out.stop_value = dx_norm;
                out.stop_threshold = opt.xtol * (opt.xtol + x_norm);
                out.stop_criterion = "‖Δx‖ = " + formatValue(dx_norm) +
                                    " < xtol·(xtol + ‖x‖) = " +
                                    formatValue(out.stop_threshold);
                accepted = true;
                break;
            }
            residual(x_new, r_new);
            out.n_function_evals++;
            double f_new = 0.0;
            for (double v : r_new) f_new += 0.5 * v * v;
            if (f_new < f) {
                const double actual = f - f_new;
                out.x = x_new;
                r = r_new;
                f = f_new;
                accepted = true;
                out.n_iterations++;
                out.objective_history.push_back(2.0 * f);
                if (on_step) on_step(2.0 * f);
                lambda = std::max(lambda / 10.0, 1e-12);
                if (actual < opt.ftol * f) {
                    out.stop_reason = "ftol";
                    out.message =
                        "выполнено условие сходимости по изменению целевой функции (ftol)";
                    out.stop_value = actual;
                    out.stop_threshold = opt.ftol * f;
                    out.stop_criterion = "|ΔF| = " + formatValue(actual) +
                                        " < ftol·F = " + formatValue(out.stop_threshold);
                }
                break;
            }
        }
        if (out.stop_reason == "xtol" || out.stop_reason == "ftol") break;
        if (!accepted) {
            // Ни одна длина шага не улучшила целевую функцию: усиливаем
            // демпфирование (шаг станет короче).
            lambda *= 10.0;
            if (lambda > 1e14) {
                out.stop_reason = "no_improvement";
                out.message = "шаг не улучшает целевую функцию (демпфирование исчерпано)";
                out.stop_value = lambda;
                out.stop_threshold = 1e14;
                out.stop_criterion = "λ = " + formatValue(lambda) +
                                    " > 1e+14 (демпфирование исчерпано)";
                break;
            }
        }
    }
    if (out.stop_reason == "max_iter" && out.message.empty()) {
        out.message = "достигнуто предельное число итераций (max_iterations)";
        out.stop_value = static_cast<double>(out.n_iterations);
        out.stop_threshold = static_cast<double>(opt.max_iterations);
        out.stop_criterion = "число итераций " + std::to_string(out.n_iterations) +
                             " достигло предельного " + std::to_string(opt.max_iterations);
    }
    return out;
}

// ---------------------------------------------------------------------------
// Продолжение Engine: расчёт профиля, невязки, метрики
// ---------------------------------------------------------------------------

std::vector<ReflUnit> Engine::computeReflections(const std::vector<double>& full) const {
    const double zs = zeroShift(full);
    std::vector<ReflUnit> refs;
    for (std::size_t p = 0; p < phases_.size(); ++p) {
        const ReferencePhase& phase = phases_[p];
        const int phase_index = static_cast<int>(p);
        const Cell cell = phaseCell(phase_index, full);
        const double mixing = phaseMixing(phase_index, full);
        for (std::size_t hi = 0; hi < phase.hkl.size(); ++hi) {
            const Hkl hkl = phase.hkl[hi];
            const double d = dSpacing(phase.system, cell, hkl);
            ReflUnit unit;
            unit.phase_index = phase_index;
            unit.hkl_index = static_cast<int>(hi);
            unit.hkl = hkl;
            unit.phase_id = phase.phase_id;
            unit.d = d;
            unit.multiplicity = multiplicity(hkl, phase.system);
            unit.reflection_id = phase.phase_id + "#" + std::to_string(hkl.h) + "," +
                                 std::to_string(hkl.k) + "," + std::to_string(hkl.l);
            for (std::size_t ci = 0; ci < spectrum_.size(); ++ci) {
                double tt = 0.0;
                if (!twoThetaBragg(d, spectrum_[ci].wavelength_A, tt)) continue;
                const double fwhm =
                    widthFor(phase_index, tt + zs, spectrum_[ci].wavelength_A, full);
                if (!std::isfinite(fwhm) || fwhm <= 0.0) continue;
                const double center = tt + zs;
                const double half = kProfileWindowFwhm * fwhm;
                const int lo = static_cast<int>(lowerBound(x_, center - half));
                const int hi = static_cast<int>(upperBound(x_, center + half));
                if (lo >= hi) continue;
                CompLine line;
                line.comp_index = static_cast<int>(ci);
                line.two_theta = center;
                line.two_theta_no_shift = tt;
                line.fwhm = fwhm;
                line.lo = lo;
                line.hi = hi;
                line.weight = spectrum_weights_[ci];
                line.profile.assign(static_cast<std::size_t>(hi - lo), 0.0);
                if (tch_profile_) {
                    const std::vector<double> grid(x_.begin() + lo, x_.begin() + hi);
                    line.profile = thompsonCoxHastingsProfile(grid, center, fwhm, mixing);
                } else {
                    for (int i = lo; i < hi; ++i) {
                        line.profile[static_cast<std::size_t>(i - lo)] =
                            pseudoVoigtValue(x_[static_cast<std::size_t>(i)], center, fwhm, mixing);
                    }
                }
                unit.comps.push_back(std::move(line));
            }
            if (unit.comps.empty()) continue;
            std::stable_sort(unit.comps.begin(), unit.comps.end(),
                             [](const CompLine& a, const CompLine& b) {
                                 return a.two_theta < b.two_theta;
                             });
            unit.lo = unit.comps.front().lo;
            unit.hi = unit.comps.front().hi;
            for (const CompLine& line : unit.comps) {
                unit.lo = std::min(unit.lo, line.lo);
                unit.hi = std::max(unit.hi, line.hi);
            }
            unit.combined.assign(static_cast<std::size_t>(unit.hi - unit.lo), 0.0);
            for (const CompLine& line : unit.comps) {
                for (int i = line.lo; i < line.hi; ++i) {
                    unit.combined[static_cast<std::size_t>(i - unit.lo)] +=
                        line.weight * line.profile[static_cast<std::size_t>(i - line.lo)];
                }
            }
            refs.push_back(std::move(unit));
        }
    }
    std::stable_sort(refs.begin(), refs.end(), [](const ReflUnit& a, const ReflUnit& b) {
        return a.comps.front().two_theta < b.comps.front().two_theta;
    });
    assignOverlapGroups(refs);
    return refs;
}

/// Группировка перекрывающихся линий (порт _assign_overlap_groups): линия
/// попадает в первую группу, расстояние до первого члена которой не превышает
/// tolerance.
void Engine::assignOverlapGroups(std::vector<ReflUnit>& refs) const {
    struct LineRef { std::size_t unit; std::size_t comp; double two_theta; };
    std::vector<LineRef> lines;
    for (std::size_t u = 0; u < refs.size(); ++u) {
        for (std::size_t c = 0; c < refs[u].comps.size(); ++c) {
            lines.push_back(LineRef{u, c, refs[u].comps[c].two_theta});
        }
    }
    std::stable_sort(lines.begin(), lines.end(),
                     [](const LineRef& a, const LineRef& b) { return a.two_theta < b.two_theta; });
    struct Group { double first; std::vector<std::size_t> members; };
    std::vector<Group> groups;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        bool placed = false;
        for (Group& group : groups) {
            if (std::abs(lines[i].two_theta - group.first) <= cfg_.overlap_tolerance_deg) {
                group.members.push_back(i);
                placed = true;
                break;
            }
        }
        if (!placed) {
            Group group;
            group.first = lines[i].two_theta;
            group.members.push_back(i);
            groups.push_back(group);
        }
    }
    for (std::size_t gi = 0; gi < groups.size(); ++gi) {
        const int group_number = static_cast<int>(gi) + 1;
        const std::string group_id = "g" + std::to_string(group_number);
        const int group_size = static_cast<int>(groups[gi].members.size());
        for (std::size_t idx : groups[gi].members) {
            CompLine& line = refs[lines[idx].unit].comps[lines[idx].comp];
            line.overlap_group = group_number;
            line.overlap_size = group_size;
            line.group_id = group_id;
        }
    }
}

std::vector<double> Engine::backgroundModel(const std::vector<double>& full) const {
    if (!residual_background_ || bg_design_.empty()) return fixed_background_;
    const std::size_t n_cols = static_cast<std::size_t>(n_background_params_);
    std::vector<double> coeffs(n_cols, 0.0);
    const std::size_t offset = params_.size() - n_cols;
    for (std::size_t i = 0; i < params_.size(); ++i) {
        if (params_[i].kind == "background") coeffs[i - offset] = full[i];
    }
    std::vector<double> out(x_.size(), 0.0);
    for (std::size_t i = 0; i < x_.size(); ++i) {
        double s = 0.0;
        for (std::size_t k = 0; k < n_cols; ++k) s += bg_design_[i][k] * coeffs[k];
        out[i] = s;
    }
    return out;
}

std::vector<double> Engine::modelFromIntensities(const std::vector<ReflUnit>& refs,
                                                 const std::vector<double>& areas,
                                                 const std::vector<double>& background) const {
    std::vector<double> model = background;
    for (std::size_t k = 0; k < refs.size() && k < areas.size(); ++k) {
        if (areas[k] == 0.0) continue;
        for (int i = refs[k].lo; i < refs[k].hi; ++i) {
            model[static_cast<std::size_t>(i)] +=
                areas[k] * refs[k].combined[static_cast<std::size_t>(i - refs[k].lo)];
        }
    }
    return model;
}

/// Итеративное перераспределение наблюдаемой интенсивности (алгоритм Le Bail).
/// В числителе — наблюдаемое за вычетом фона; в знаменателе — только расчётный
/// вклад отражений (фон в модель входит один раз).
void Engine::leBailUpdate(const std::vector<ReflUnit>& refs,
                          std::vector<double>& areas,
                          std::vector<double>& model,
                          const std::vector<double>& background) const {
    std::vector<double> y_obs(y_.size(), 0.0);
    for (std::size_t i = 0; i < y_.size(); ++i) {
        y_obs[i] = std::max(y_[i] - background[i], 0.0);
    }
    const int iterations = std::max(1, cfg_.inner_iterations);
    std::vector<double> calc_crystal(y_.size(), 0.0);
    for (int it = 0; it < iterations; ++it) {
        for (std::size_t i = 0; i < y_.size(); ++i) calc_crystal[i] = model[i] - background[i];
        std::vector<double> updated = areas;
        for (std::size_t k = 0; k < refs.size() && k < areas.size(); ++k) {
            if (areas[k] <= 0.0) continue;
            double num = 0.0, den = 0.0;
            for (int i = refs[k].lo; i < refs[k].hi; ++i) {
                const std::size_t idx = static_cast<std::size_t>(i);
                const double p = refs[k].combined[static_cast<std::size_t>(i - refs[k].lo)];
                num += weights_[idx] * y_obs[idx] * p;
                den += weights_[idx] * calc_crystal[idx] * p;
            }
            if (den > 0.0 && num > 0.0) updated[k] = areas[k] * num / den;
        }
        areas = updated;
        model = modelFromIntensities(refs, areas, background);
    }
}

std::vector<double> Engine::initialIntensities(const std::vector<ReflUnit>& refs) const {
    std::vector<double> values(refs.size(), 1.0);
    for (std::size_t k = 0; k < refs.size(); ++k) {
        const ReferencePhase& phase = phases_[static_cast<std::size_t>(refs[k].phase_index)];
        if (phase.reference_intensities.empty()) continue;
        const std::size_t pos = static_cast<std::size_t>(refs[k].hkl_index);
        if (pos >= phase.reference_intensities.size()) continue;
        values[k] = std::max(phase.reference_intensities[pos], 1e-3);
    }
    return values;
}

// ---------------------------------------------------------------------------
// Метрики и итог уточнения
// ---------------------------------------------------------------------------

/// Список параметров, стоящих на границах (порт _at_bounds).
std::vector<std::string> parametersAtBounds(const std::vector<ParamSpec>& params,
                                            const std::vector<int>& free_idx,
                                            const std::vector<double>& full) {
    std::vector<std::string> out;
    for (int idx : free_idx) {
        const std::size_t i = static_cast<std::size_t>(idx);
        const double value = full[i];
        const double span = params[i].upper - params[i].lower;
        if (span <= 0.0) continue;
        if ((value - params[i].lower) / span < 0.01 || (params[i].upper - value) / span < 0.01) {
            const bool at_min = value < params[i].lower + 0.01 * span;
            out.push_back(params[i].name + (at_min ? " (min)" : " (max)"));
        }
    }
    return out;
}

RefineResult Engine::run() {
    RefineResult result;
    const std::size_t n = x_.size();
    std::vector<double> full0(params_.size(), 0.0);
    for (std::size_t i = 0; i < params_.size(); ++i) full0[i] = params_[i].value;

    std::vector<ReflUnit> refs0 = computeReflections(full0);
    if (refs0.empty()) {
        throw std::runtime_error(
            "ни одно отражение не попадает в измеряемый диапазон 2θ — "
            "проверьте длину волны и параметры ячейки");
    }

    // Знаменатель Rwp в шкале исходного сигнала (возвращённый фон).
    double denom_wp = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double yo = y_[i] + background_offset_[i];
        denom_wp += weights_[i] * yo * yo;
    }

    std::vector<double> full = full0;
    std::vector<double> model;
    std::vector<double> areas;
    std::vector<ReflUnit> refs = refs0;
    int intensity_parameters = 0;
    LmOutcome outcome;
    std::vector<std::pair<double, double>> history;

    const bool pawley = (cfg_.method == "pawley");
    // Структура групп перекрытия фиксируется по начальным параметрам:
    // состав отражений не меняется, меняются только положения и профили.
    std::vector<std::vector<std::pair<int, int>>> group_units;  // (phase_index, hkl_index)
    if (pawley) {
        int max_group = 0;
        for (const ReflUnit& unit : refs0) {
            for (const CompLine& line : unit.comps) max_group = std::max(max_group, line.overlap_group);
        }
        group_units.assign(static_cast<std::size_t>(max_group), {});
        for (const ReflUnit& unit : refs0) {
            for (const CompLine& line : unit.comps) {
                auto& list = group_units[static_cast<std::size_t>(line.overlap_group - 1)];
                const std::pair<int, int> key(unit.phase_index, unit.hkl_index);
                if (std::find(list.begin(), list.end(), key) == list.end()) list.push_back(key);
            }
        }
    }

    // Профиль группы перекрытия (сумма профилей членов, делённая на число
    // членов: параметр группы — суммарная интегральная интенсивность).
    auto groupProfile = [&](const std::vector<ReflUnit>& current,
                            const std::vector<std::pair<int, int>>& members,
                            std::vector<double>& profile, int& lo, int& hi) {
        profile.clear();
        lo = 0;
        hi = 0;
        std::vector<const ReflUnit*> found;
        for (const std::pair<int, int>& key : members) {
            for (const ReflUnit& unit : current) {
                if (unit.phase_index == key.first && unit.hkl_index == key.second) {
                    found.push_back(&unit);
                    break;
                }
            }
        }
        if (found.empty()) return;
        lo = found.front()->lo;
        hi = found.front()->hi;
        for (const ReflUnit* unit : found) {
            lo = std::min(lo, unit->lo);
            hi = std::max(hi, unit->hi);
        }
        profile.assign(static_cast<std::size_t>(hi - lo), 0.0);
        for (const ReflUnit* unit : found) {
            for (int i = unit->lo; i < unit->hi; ++i) {
                profile[static_cast<std::size_t>(i - lo)] +=
                    unit->combined[static_cast<std::size_t>(i - unit->lo)];
            }
        }
        const double count = static_cast<double>(found.size());
        for (double& value : profile) value /= count;
    };

    LmOptions opt;
    opt.max_iterations = cfg_.max_iterations;
    opt.xtol = cfg_.xtol;
    opt.ftol = cfg_.ftol;
    opt.gtol = cfg_.gtol;
    opt.enforce_bounds = cfg_.enforce_bounds;

    std::vector<double> lower(free_idx_.size(), 0.0);
    std::vector<double> upper(free_idx_.size(), 0.0);
    for (std::size_t i = 0; i < free_idx_.size(); ++i) {
        const ParamSpec& spec = params_[static_cast<std::size_t>(free_idx_[i])];
        lower[i] = spec.lower;
        upper[i] = spec.upper;
    }

    if (!pawley) {
        // --- Le Bail -------------------------------------------------------
        std::vector<double> areas_state = initialIntensities(refs0);
        std::vector<double> x0;
        for (int idx : free_idx_) x0.push_back(full0[static_cast<std::size_t>(idx)]);

        auto residual = [&](const std::vector<double>& x_free, std::vector<double>& r) {
            const std::vector<double> fl = unpack(x_free);
            const std::vector<ReflUnit> rf = computeReflections(fl);
            // Площади отражений не зависят от истории вычислений: на каждой
            // оценке невязок они пересчитываются с исходных значений
            // (эталонных интенсивностей). Это делает целевую функцию
            // гладкой функцией параметров — иначе якобиан конечными
            // разностями оказывается непригодным из-за накопления
            // внутренних итераций Le Bail (см. отчёт о сверке).
            std::vector<double> areas = initialIntensities(rf);
            const std::vector<double> bg = backgroundModel(fl);
            std::vector<double> mdl = modelFromIntensities(rf, areas, bg);
            leBailUpdate(rf, areas, mdl, bg);
            r.assign(n, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                r[i] = std::sqrt(weights_[i]) * (y_[i] - mdl[i]);
            }
        };
        auto on_step = [&](double objective) {
            const double rwp = (denom_wp > 0.0) ? std::sqrt(objective / denom_wp)
                                                 : std::numeric_limits<double>::quiet_NaN();
            history.push_back(std::make_pair(objective, rwp));
        };
        if (!free_idx_.empty()) {
            outcome = solveLm(x0, lower, upper, opt, residual, on_step);
            full = unpack(outcome.x);
        } else {
            outcome.stop_reason = "max_iter";
            outcome.message = "свободные параметры не уточнялись";
        }
        refs = computeReflections(full);
        if (refs.size() != areas_state.size()) areas_state = initialIntensities(refs);
        const std::vector<double> bg = backgroundModel(full);
        model = modelFromIntensities(refs, areas_state, bg);
        // финальная сходимость разбиения
        leBailUpdate(refs, areas_state, model, bg);
        areas = areas_state;
    } else {
        // --- Pawley ---------------------------------------------------------
        // начальные площади групп: нормировка по максимуму расчётного профиля
        std::vector<double> unit_model(n, 0.0);
        for (const std::vector<std::pair<int, int>>& members : group_units) {
            std::vector<double> profile;
            int lo = 0, hi = 0;
            groupProfile(refs0, members, profile, lo, hi);
            for (int i = lo; i < hi; ++i) {
                unit_model[static_cast<std::size_t>(i)] += profile[static_cast<std::size_t>(i - lo)];
            }
        }
        double observed_peak = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            observed_peak = std::max(observed_peak, y_[i] - fixed_background_[i]);
        }
        double unit_peak = 0.0;
        for (double v : unit_model) unit_peak = std::max(unit_peak, v);
        const double scale0 = (unit_peak > 0.0) ? (observed_peak / unit_peak) : 1.0;
        const std::size_t n_groups = group_units.size();
        std::vector<double> x0;
        for (int idx : free_idx_) x0.push_back(full0[static_cast<std::size_t>(idx)]);
        for (std::size_t g = 0; g < n_groups; ++g) x0.push_back(std::max(scale0, 1e-6));

        std::vector<double> lower_all(lower);
        std::vector<double> upper_all(upper);
        for (std::size_t g = 0; g < n_groups; ++g) {
            lower_all.push_back(0.0);
            upper_all.push_back(std::numeric_limits<double>::infinity());
        }

        auto residual = [&](const std::vector<double>& x_free, std::vector<double>& r) {
            const std::vector<double> fl = unpack(x_free);
            const std::vector<ReflUnit> rf = computeReflections(fl);
            std::vector<double> mdl = backgroundModel(fl);
            for (std::size_t g = 0; g < n_groups; ++g) {
                const double area = x_free[free_idx_.size() + g];
                std::vector<double> profile;
                int lo = 0, hi = 0;
                groupProfile(rf, group_units[g], profile, lo, hi);
                if (profile.empty()) continue;
                for (int i = lo; i < hi; ++i) {
                    mdl[static_cast<std::size_t>(i)] += area * profile[static_cast<std::size_t>(i - lo)];
                }
            }
            r.assign(n, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                r[i] = std::sqrt(weights_[i]) * (y_[i] - mdl[i]);
            }
        };
        auto on_step = [&](double objective) {
            const double rwp = (denom_wp > 0.0) ? std::sqrt(objective / denom_wp)
                                                 : std::numeric_limits<double>::quiet_NaN();
            history.push_back(std::make_pair(objective, rwp));
        };
        outcome = solveLm(x0, lower_all, upper_all, opt, residual, on_step);
        full = unpack(std::vector<double>(outcome.x.begin(),
                                           outcome.x.begin() +
                                               static_cast<std::ptrdiff_t>(free_idx_.size())));
        refs = computeReflections(full);
        assignOverlapGroups(refs);
        model = backgroundModel(full);
        areas.assign(n_groups, 0.0);
        for (std::size_t g = 0; g < n_groups; ++g) {
            areas[g] = outcome.x[free_idx_.size() + g];
            std::vector<double> profile;
            int lo = 0, hi = 0;
            groupProfile(refs, group_units[g], profile, lo, hi);
            if (profile.empty()) continue;
            for (int i = lo; i < hi; ++i) {
                model[static_cast<std::size_t>(i)] +=
                    areas[g] * profile[static_cast<std::size_t>(i - lo)];
            }
        }
        intensity_parameters = static_cast<int>(n_groups);
    }

    // --- последняя запись истории приводится к итоговому профилю ----------
    double objective_final = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double d = y_[i] - model[i];
        objective_final += weights_[i] * d * d;
    }
    if (!history.empty()) {
        history.back().first = objective_final;
        history.back().second = (denom_wp > 0.0)
                                    ? std::sqrt(objective_final / denom_wp)
                                    : std::numeric_limits<double>::quiet_NaN();
    } else {
        history.push_back(std::make_pair(
            objective_final,
            (denom_wp > 0.0) ? std::sqrt(objective_final / denom_wp)
                              : std::numeric_limits<double>::quiet_NaN()));
    }

    // --- метрики -----------------------------------------------------------
    // Определения метрик — в xrd/metrics.hpp; здесь вызывается та же функция,
    // что и в команде metrics, поэтому определения в отчётах не разойдутся.
    const int n_obs = static_cast<int>(n);
    const int n_params = static_cast<int>(free_idx_.size()) + intensity_parameters;
    std::vector<double> y_obs(n, 0.0), y_calc(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        y_obs[i] = y_[i] + background_offset_[i];
        y_calc[i] = model[i] + background_offset_[i];
    }
    // Модель неопределённостей для статистических метрик: столбец σ либо
    // пуассоновская модель счётчиков. Без неё χ², χ²red, Rexp и GOF
    // недоступны — с конкретной причиной.
    std::vector<double> sigma_model;
    if (weights_scheme_ == kWeightsFromSigma) {
        sigma_model = sigma_;
    } else if (weights_scheme_ == kWeightsFromCounts && !counts_variance_.empty()) {
        sigma_model.assign(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            sigma_model[i] = std::sqrt(counts_variance_[i]);
        }
    }
    // Фон в модели: остаточный полином (уточняемый фон) или заданный
    // вычитаемый фон. В обоих случаях фон входит в Iрасч аддитивно.
    bool background_in_model = residual_background_;
    for (const double value : fixed_background_) {
        if (value != 0.0) { background_in_model = true; break; }
    }
    // Фоновый сдвиг (фон, вычтенный на этапе предобработки) возвращает и
    // наблюдаемый профиль, и модель к исходной шкале измерения: остаток при
    // этом не меняется, а Rp и Rwp не зависят от режима «вычесть фон».
    bool has_background_offset = false;
    for (const double value : background_offset_) {
        if (value != 0.0) { has_background_offset = true; break; }
    }
    std::string r_factor_scale;
    if (has_background_offset) {
        r_factor_scale = "исходная шкала измерения: фон, вычтенный на "
                         "предобработке, возвращён в масштаб R-факторов";
    } else if (background_in_model) {
        r_factor_scale = "шкала измеренного профиля (фон включён в модель, "
                         "то есть входит в Iрасч)";
    } else {
        r_factor_scale = "шкала сигнала без фона";
    }
    const std::string point_set_note =
        "точки профиля, переданные в уточнение: N = " + std::to_string(n) +
        " (маска и окно 2θ применяются вызывающим кодом до уточнения; "
        "остаток и все метрики считаются по этому же набору точек)";
    MetricsInput metrics_input;
    metrics_input.observed = &y_obs;
    metrics_input.calculated = &y_calc;
    metrics_input.weights = &weights_;
    metrics_input.sigma = sigma_model.empty() ? nullptr : &sigma_model;
    metrics_input.n_independent_parameters = n_params;
    metrics_input.weights_scheme = weights_scheme_;
    metrics_input.r_factor_scale = r_factor_scale;
    metrics_input.point_set_note = point_set_note;
    metrics_input.weights_note = weightsNoteForReport();
    if (sigma_model.empty()) {
        metrics_input.sigma_reason = "файл не содержит σ";
    }
    Metrics metrics;
    static_cast<QualityMetrics&>(metrics) = computeMetricsCore(metrics_input);

    // Причины недоступности статистических величин (χ², χ²red, Rexp, GOF)
    // и признаки вырожденных знаменателей считаются в общей реализации
    // метрик (xrd/metrics.hpp): одинаково для команды metrics и для уточнения.

    // --- отражения ---------------------------------------------------------
    int max_group = 0;
    for (const ReflUnit& unit : refs) {
        for (const CompLine& line : unit.comps) max_group = std::max(max_group, line.overlap_group);
    }
    std::vector<double> group_total(static_cast<std::size_t>(max_group) + 1, 0.0);
    if (pawley) {
        for (std::size_t g = 0; g < group_units.size() && g < areas.size(); ++g) {
            group_total[g + 1] = areas[g];
        }
    } else {
        for (std::size_t k = 0; k < refs.size() && k < areas.size(); ++k) {
            for (const CompLine& line : refs[k].comps) {
                group_total[static_cast<std::size_t>(line.overlap_group)] +=
                    areas[k] * line.weight;
            }
        }
    }
    double max_int = 1e-12;
    for (std::size_t g = 1; g < group_total.size(); ++g) {
        max_int = std::max(max_int, std::abs(group_total[g]));
    }
    for (std::size_t k = 0; k < refs.size(); ++k) {
        const ReflUnit& unit = refs[k];
        const double area_unit = (k < areas.size()) ? areas[k] : 0.0;
        for (const CompLine& line : unit.comps) {
            Reflection refl;
            refl.phase_id = unit.phase_id;
            refl.hkl = unit.hkl;
            refl.d_A = unit.d;
            refl.two_theta_deg = line.two_theta;
            refl.two_theta_no_shift_deg = line.two_theta_no_shift;
            refl.fwhm_deg = line.fwhm;
            const double group_value = group_total[static_cast<std::size_t>(line.overlap_group)];
            refl.relative_intensity = group_value / max_int;
            if (pawley) {
                const std::size_t g = static_cast<std::size_t>(line.overlap_group) - 1;
                const std::size_t n_units = (g < group_units.size()) ? group_units[g].size() : 1;
                const double share = (n_units > 0)
                                         ? group_value / static_cast<double>(n_units)
                                         : 0.0;
                refl.intensity = share * line.weight;
            } else {
                refl.intensity = area_unit * line.weight;
            }
            refl.multiplicity = unit.multiplicity;
            refl.overlap_group = line.overlap_group;
            refl.overlap_size = line.overlap_size;
            refl.lo = line.lo;
            refl.hi = line.hi;
            refl.below_output_threshold = (refl.relative_intensity < cfg_.output_threshold);
            refl.group_id = line.group_id;
            refl.reflection_id = unit.reflection_id;
            result.reflections.push_back(refl);
        }
    }

    // --- сводка по фазам ----------------------------------------------------
    for (std::size_t p = 0; p < phases_.size(); ++p) {
        const int phase_index = static_cast<int>(p);
        PhaseFit fit;
        fit.phase_id = phases_[p].phase_id;
        fit.cell = phaseCell(phase_index, full);
        bool cell_refined = false;
        double mixing = cfg_.mixing;
        double fwhm = cfg_.fwhm_deg;
        double size = cfg_.size_nm;
        double strain = cfg_.strain;
        for (std::size_t i = 0; i < params_.size(); ++i) {
            if (params_[i].phase_index != phase_index) continue;
            if (params_[i].kind == "cell" && params_[i].refine) cell_refined = true;
            if (params_[i].kind == "mixing") mixing = full[i];
            if (params_[i].kind == "fwhm") fwhm = full[i];
            if (params_[i].kind == "size") size = full[i];
            if (params_[i].kind == "strain") strain = full[i];
        }
        fit.cell_status = cell_refined ? "refined" : "fixed";
        // Подробности по параметрам решётки: для каждого из шести параметров
        // — начальное значение, конечное значение и фактический статус.
        // Независимые параметры системы уточняются (или фиксируются), а
        // зависимые запрещены симметрией — с указанием причины.
        {
            const ReferencePhase& phase = phases_[p];
            const Cell effective = cellWithSymmetry(phase.system, phase.cell);
            const std::vector<std::string> independent = cellParamNames(phase.system);
            const std::vector<std::string> all_names = {"a", "b", "c", "alpha",
                                                         "beta", "gamma"};
            const std::vector<std::string> at_bounds = parametersAtBounds(params_, free_idx_, full);
            for (const std::string& name : all_names) {
                CellParameterResult item;
                item.name = name;
                const bool is_independent =
                    std::find(independent.begin(), independent.end(), name) != independent.end();
                item.independent = is_independent;
                item.unit = cellParameterUnit(name);
                item.linked_to = cellSymmetryLink(phase.system, name);
                if (!is_independent) {
                    // Параметр запрещён симметрией: значение задано системой.
                    // Начальное значение — приведённое к виду системы, конечное —
                    // то же из уточнённой ячейки (например, b = a после
                    // уточнения «a»).
                    item.initial = cellValue(effective, name);
                    item.final_value = cellValue(fit.cell, name);
                    item.status = "fixed";
                    item.reason = symmetryReason(phase.system, name);
                    item.initial_source = "symmetry";
                    item.fix_cause = "symmetry";
                    item.refined = false;
                    fit.symmetry_fixed_parameters.push_back(name);
                    fit.cell_parameters.push_back(item);
                    continue;
                }
                double initial = cellValue(effective, name);
                double final_value = initial;
                double lower = 0.0;
                double upper = 0.0;
                bool refine = false;
                bool has_spec = false;
                bool spec_refine = false;
                for (const CellRefineSpec& spec : phase.cell_refine) {
                    if (spec.name == name) {
                        has_spec = true;
                        spec_refine = spec.refine;
                        break;
                    }
                }
                for (std::size_t i = 0; i < params_.size(); ++i) {
                    if (params_[i].kind != "cell" || params_[i].phase_index != phase_index) continue;
                    if (params_[i].key != name) continue;
                    initial = params_[i].value;
                    final_value = full[i];
                    lower = params_[i].lower;
                    upper = params_[i].upper;
                    refine = params_[i].refine;
                }
                item.initial = initial;
                item.final_value = final_value;
                item.lower = lower;
                item.upper = upper;
                // Источник начального значения: файл CIF или модель фазы.
                // Значение параметра берётся из ячейки фазы, а не из отчёта
                // об уточнении, поэтому источник один на все параметры фазы.
                item.initial_source =
                    (phase.source.rfind("cif:", 0) == 0) ? "cif" : "model";
                if (!refine) {
                    item.status = "fixed";
                    item.reason = (has_spec && !spec_refine)
                                      ? "по спецификации фазы параметр не уточняется"
                                      : "уточнение ячейки выключено для этой фазы";
                    item.fix_cause = (has_spec && !spec_refine) ? "phase_spec" : "user";
                    item.refined = false;
                    if (item.fix_cause == "phase_spec") {
                        fit.phase_spec_fixed_parameters.push_back(name);
                    } else {
                        fit.user_fixed_parameters.push_back(name);
                    }
                } else {
                    item.status = "refined";
                    item.refined = true;
                    fit.refined_parameters.push_back(name);
                    ++fit.n_refined_parameters;
                    // Параметр, упёршийся в границу оптимизатора, нельзя
                    // считать определённым устойчиво: он держится границей,
                    // а не данными.
                    const std::string suffix = "." + name;
                    for (const std::string& bound : at_bounds) {
                        const std::string prefix = phase.phase_id + ".cell";
                        if (bound.compare(0, prefix.size(), prefix) != 0) continue;
                        if (bound.compare(bound.size() - suffix.size(), suffix.size(), suffix) != 0) {
                            continue;
                        }
                        item.status = "unstable";
                        item.reason = "параметр упёрся в границу оптимизатора (" +
                                      std::to_string(lower) + " … " + std::to_string(upper) + ")";
                        break;
                    }
                }
                fit.cell_parameters.push_back(item);
            }
        }
        fit.mixing = mixing;
        fit.size_nm = size;
        fit.strain = strain;
        int n_lines = 0;
        double strongest_area = -1.0;
        double strongest_two_theta = 0.0;
        for (std::size_t k = 0; k < refs.size(); ++k) {
            if (refs[k].phase_index != phase_index) continue;
            ++n_lines;
            const double area = (k < areas.size()) ? areas[k] : 0.0;
            if (area > strongest_area) {
                strongest_area = area;
                strongest_two_theta = refs[k].comps.front().two_theta;
            }
        }
        fit.n_refined_lines = n_lines;
        // Число отражений фазы и число уточнённых параметров решётки — разные
        // величины: отражения не уточняются, уточняются параметры ячейки.
        fit.n_reflections = n_lines;
        // Масштабный коэффициент фазы (Хилл–Хоуард): S = Σ(площадь·эталон)/Σ(эталон²).
        // Суммирование идёт по отражениям (компоненты дублета уже сложены в
        // refl.intensity), эталонная интенсивность — из списка фазы.
        {
            const ReferencePhase& phase = phases_[p];
            std::map<std::string, double> area_by_reflection;
            for (const Reflection& refl : result.reflections) {
                if (refl.phase_id != phase.phase_id) continue;
                area_by_reflection[refl.reflection_id] += refl.intensity;
            }
            double numerator = 0.0;
            double denominator = 0.0;
            for (const auto& item : area_by_reflection) {
                const Reflection* found = nullptr;
                for (const Reflection& refl : result.reflections) {
                    if (refl.phase_id == phase.phase_id && refl.reflection_id == item.first) {
                        found = &refl;
                        break;
                    }
                }
                if (found == nullptr) continue;
                double reference = 0.0;
                for (std::size_t idx = 0; idx < phase.hkl.size(); ++idx) {
                    if (phase.hkl[idx].h != found->hkl.h) continue;
                    if (phase.hkl[idx].k != found->hkl.k) continue;
                    if (phase.hkl[idx].l != found->hkl.l) continue;
                    if (idx < phase.reference_intensities.size()) {
                        reference = phase.reference_intensities[idx];
                    }
                    break;
                }
                if (!(reference > 0.0)) continue;
                numerator += item.second * reference;
                denominator += reference * reference;
            }
            fit.has_scale_factor = (denominator > 0.0);
            fit.scale_factor = fit.has_scale_factor ? numerator / denominator : 0.0;
        }
        if (cfg_.width_model == "williamson_hall") {
            // Для Уильямсона–Холла ширина зависит от угла: приводится FWHM при
            // угле самой сильной линии фазы.
            fit.fwhm_deg = williamsonHallFwhm(strongest_two_theta, size, strain,
                                              spectrum_.front().wavelength_A, cfg_.wh_K,
                                              cfg_.instrument_fwhm_deg, cfg_.instrument_model);
        } else {
            fit.fwhm_deg = fwhm;
        }
        result.phases.push_back(fit);
    }

    // --- оптимизатор --------------------------------------------------------
    result.optimizer.stop_reason = outcome.stop_reason;
    result.optimizer.message = outcome.message.empty() ? "оптимизация не выполнялась" : outcome.message;
    result.optimizer.status =
        (outcome.stop_reason == "xtol" || outcome.stop_reason == "ftol" ||
         outcome.stop_reason == "gtol" || free_idx_.empty())
            ? "converged"
            : "max_iterations";
    result.optimizer.n_iterations = outcome.n_iterations;
    result.optimizer.n_function_evals = outcome.n_function_evals;
    result.optimizer.parameters_at_bounds = parametersAtBounds(params_, free_idx_, full);
    // Фактическое условие остановки: что измерялось и с каким порогом.
    result.optimizer.stop_criterion = outcome.stop_criterion;
    result.optimizer.stop_value = outcome.stop_value;
    result.optimizer.stop_threshold = outcome.stop_threshold;
    result.optimizer.xtol = cfg_.xtol;
    result.optimizer.ftol = cfg_.ftol;
    result.optimizer.gtol = cfg_.gtol;
    // Локализованная подпись условия остановки не заменяет исходное сообщение
    // движка: если подпись и сообщение расходятся, показываются оба.
    result.optimizer.stop_reason_label = stopReasonLabel(outcome.stop_reason);
    result.optimizer.label_matches_message =
        stopReasonMatchesMessage(outcome.stop_reason, result.optimizer.message);
    if (!result.optimizer.label_matches_message) {
        result.optimizer.label_discrepancy =
            "подпись условия остановки «" + result.optimizer.stop_reason_label +
            "» (машинное имя " + outcome.stop_reason +
            ") не подтверждается исходным сообщением движка: «" +
            result.optimizer.message + "»";
    }

    // --- фактическая схема весов уточнения ---------------------------------
    result.weights_scheme = weights_scheme_;
    result.weights_scheme_label = weightsSchemeLabel(weights_scheme_);
    if (weights_scheme_ == kWeightsExplicit) {
        // Схема «явные веса» — не пустая строка: подпись должна называть
        // источник весов, иначе в отчёте она не читается.
        result.weights_scheme_label =
            "явные веса (input.weights) — приоритет над столбцом σ";
        metrics.weights_scheme_label = result.weights_scheme_label;
    }
    result.weights_scheme_note = weightsNoteForReport();
    // --- согласованность остатка и метрик (этап 4) --------------------------
    result.r_factor_scale = r_factor_scale;
    result.point_set_note = point_set_note;
    result.background_in_calculated = background_in_model;
    if (has_background_offset) {
        result.background_note =
            "фон вычтен на этапе предобработки: в Iрасч он не входит, а "
            "возвращается в масштаб R-факторов (Iнабл и Iрасч приводятся к "
            "исходной шкале измерения)";
    } else if (background_in_model) {
        result.background_note =
            "фон входит в модель: Iрасч = фон + сумма отражений, фон из Iрасч "
            "не вычитается";
    } else {
        result.background_note =
            "фон в модель не входит и из сигнала не вычитался";
    }

    result.x = x_;
    result.observed = y_;
    result.calculated = model;
    result.background = backgroundModel(full);
    result.background_offset = background_offset_;
    result.residual.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) result.residual[i] = y_[i] - model[i];
    result.metrics = metrics;
    result.n_observations = n_obs;
    result.n_independent_parameters = n_params;
    // Полный список параметров с найденными значениями.
    for (std::size_t i = 0; i < params_.size(); ++i) {
        result.parameters.emplace_back(params_[i].name, full[i]);
    }
    // N, P и число степеней свободы уже выставлены общей реализацией
    // метрик (xrd/metrics.hpp) — здесь дублировать их не нужно.
    result.history = history;
    return result;
}

}  // namespace

// ---------------------------------------------------------------------------
// Публичный интерфейс
// ---------------------------------------------------------------------------

double dSpacing(CrystalSystem system, const Cell& cell, const Hkl& hkl) {
    double g[3][3];
    double inv[3][3];
    metricTensor(system, cell, g);
    if (!invertMetric(g, inv)) return std::numeric_limits<double>::infinity();
    const double h = static_cast<double>(hkl.h);
    const double k = static_cast<double>(hkl.k);
    const double l = static_cast<double>(hkl.l);
    const double inv_d2 = h * (inv[0][0] * h + inv[0][1] * k + inv[0][2] * l) +
                          k * (inv[1][0] * h + inv[1][1] * k + inv[1][2] * l) +
                          l * (inv[2][0] * h + inv[2][1] * k + inv[2][2] * l);
    if (inv_d2 <= 0.0) return std::numeric_limits<double>::infinity();
    return 1.0 / std::sqrt(inv_d2);
}

bool twoThetaBragg(double d, double lambda, double& two_theta_deg) {
    if (!(d > 0.0)) return false;
    const double sin_theta = lambda / (2.0 * d);
    if (sin_theta >= 1.0) return false;
    two_theta_deg = 2.0 * std::asin(sin_theta) * 180.0 / kPi;
    return true;
}

double pseudoVoigt(double x, double center, double fwhm, double mixing) {
    return pseudoVoigtValue(x, center, fwhm, mixing);
}

std::vector<double> thompsonCoxHastingsProfile(const std::vector<double>& grid,
                                                double center, double fwhm, double mixing) {
    const double width = std::max(fwhm, 1e-9);
    double scale = 1.0;
    std::vector<double> profile(grid.size(), 0.0);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        profile[i] = tchPseudoVoigtValue(grid[i], center, width * scale, mixing);
    }
    for (int iter = 0; iter < 3; ++iter) {
        const double measured = measureFwhm(grid, profile, center);
        if (!std::isfinite(measured) || measured <= 0.0) break;
        const double factor = width / measured;
        if (std::abs(factor - 1.0) < 1e-6) break;
        scale *= factor;
        for (std::size_t i = 0; i < grid.size(); ++i) {
            profile[i] = tchPseudoVoigtValue(grid[i], center, width * scale, mixing);
        }
    }
    const double area = trapezoidArea(grid, profile);
    if (area > 0.0) {
        for (double& value : profile) value /= area;
    }
    return profile;
}

double williamsonHallFwhm(double two_theta_deg, double size_nm, double strain,
                          double wavelength_A, double K, double instrument_fwhm_deg,
                          const std::string& instrument_model) {
    const double theta = 0.5 * two_theta_deg * kDeg2Rad;
    const double size_A = size_nm * 10.0;
    const double size_term = K * wavelength_A / (size_A * std::cos(theta));   // рад
    const double strain_term = 4.0 * strain * std::tan(theta);               // рад
    const double beta = std::sqrt(size_term * size_term + strain_term * strain_term);
    const std::string model = instrument_model.empty() ? "none" : instrument_model;
    double inst = 0.0;
    if (model == "constant") {
        inst = instrument_fwhm_deg * kDeg2Rad;
    } else if (model == "caglioti") {
        inst = 0.0;
    } else if (model != "none") {
        throw std::invalid_argument("неизвестная модель инструментального уширения '" + model + "'");
    }
    return std::sqrt(beta * beta + inst * inst) / kDeg2Rad;
}

int multiplicity(const Hkl& hkl, CrystalSystem system) {
    if (system != CrystalSystem::Cubic) return 1;
    const int h = std::abs(hkl.h);
    const int k = std::abs(hkl.k);
    const int l = std::abs(hkl.l);
    int vals[3] = {h, k, l};
    std::sort(vals, vals + 3);
    const int v0 = vals[2], v1 = vals[1], v2 = vals[0];
    const int zeros = (v0 == 0 ? 1 : 0) + (v1 == 0 ? 1 : 0) + (v2 == 0 ? 1 : 0);
    if (zeros == 2) return v0 ? 6 : 1;                 // (h00)
    if (zeros == 1) return (v0 == v1) ? 12 : 24;       // (hk0) или (hh0)
    if (v0 == v1 && v1 == v2) return 8;                // (hhh)
    if (v0 == v1 || v1 == v2) return 24;               // (hhl) или (hkk)
    return 48;                                         // (hkl) общего положения
}

std::string crystalSystemName(CrystalSystem system) {
    switch (system) {
        case CrystalSystem::Triclinic: return "triclinic";
        case CrystalSystem::Monoclinic: return "monoclinic";
        case CrystalSystem::Orthorhombic: return "orthorhombic";
        case CrystalSystem::Tetragonal: return "tetragonal";
        case CrystalSystem::Hexagonal: return "hexagonal";
        case CrystalSystem::Rhombohedral: return "rhombohedral";
        case CrystalSystem::Cubic: return "cubic";
    }
    return "cubic";
}

// Объём ячейки считается в crystal.cpp — там же живёт метрический тензор;
// функция объявлена в xrd/engine.hpp рядом с остальными геометрическими.

RefineResult refinePattern(const std::vector<double>& x,
                            const std::vector<double>& y,
                            const std::vector<ReferencePhase>& phases,
                            const std::vector<SpectrumComponent>& spectrum,
                            const RefineConfig& cfg,
                            const std::vector<double>* sigma,
                            const std::vector<double>* background,
                            const std::vector<double>* background_offset,
                            const std::vector<double>* weights_source,
                            double noise_gain,
                            const ResolvedWeights* weights) {
    Engine engine(x, y, phases, spectrum, cfg, sigma, background, background_offset,
                  weights_source, noise_gain, weights);
    return engine.run();
}

namespace {

/// Rwp готовой модели (в шкале исходного сигнала).
double rwpOfModel(const std::vector<double>& y,
                  const std::vector<double>& weights,
                  const std::vector<double>& background_offset,
                  const std::vector<double>& model) {
    double num = 0.0, den = 0.0;
    for (std::size_t i = 0; i < y.size(); ++i) {
        const double yo = y[i] + background_offset[i];
        const double yc = model[i] + background_offset[i];
        const double d = yo - yc;
        num += weights[i] * d * d;
        den += weights[i] * yo * yo;
    }
    if (den <= 0.0) return std::numeric_limits<double>::quiet_NaN();
    return std::sqrt(num / den);
}

}  // namespace

namespace ranking {

/// Rwp базовой модели «только фон»: при остаточном режиме — наилучший
/// линейный фон (взвешенный МНК по полиномам Лежандра), иначе — нулевой фон.
///
/// Функция осталась рядом с базисом Лежандра и решателем линейных систем
/// движка; роль ранжирования (пробные подгонки, решения и их причины) живёт
/// в core/src/ranking.cpp.
double backgroundOnlyRwp(const std::vector<double>& x,
                         const std::vector<double>& y,
                         const std::vector<double>& weights,
                         const std::vector<double>& background_offset,
                         const RefineConfig& cfg) {
    std::vector<double> model(y.size(), 0.0);
    if (cfg.background_mode == "residual" && !x.empty()) {
        const std::vector<std::vector<double>> design = legendreDesign(x, cfg.residual_degree);
        const std::size_t cols = static_cast<std::size_t>(cfg.residual_degree + 1);
        std::vector<std::vector<double>> ata(cols, std::vector<double>(cols, 0.0));
        std::vector<double> atb(cols, 0.0);
        for (std::size_t i = 0; i < y.size(); ++i) {
            for (std::size_t j = 0; j < cols; ++j) {
                atb[j] += weights[i] * design[i][j] * y[i];
                for (std::size_t k = j; k < cols; ++k) {
                    ata[j][k] += weights[i] * design[i][j] * design[i][k];
                }
            }
        }
        for (std::size_t j = 0; j < cols; ++j) {
            for (std::size_t k = 0; k < j; ++k) ata[j][k] = ata[k][j];
        }
        std::vector<double> coeffs;
        if (solveLinearSystem(ata, atb, coeffs)) {
            for (std::size_t i = 0; i < y.size(); ++i) {
                double s = 0.0;
                for (std::size_t k = 0; k < cols; ++k) s += design[i][k] * coeffs[k];
                model[i] = s;
            }
        }
    }
    return rwpOfModel(y, weights, background_offset, model);
}

}  // namespace ranking

/// Единица измерения параметра ячейки.
std::string cellParameterUnit(const std::string& name) {
    if (name == "alpha" || name == "beta" || name == "gamma") return "°";
    return "Å";
}

/// С каким параметром данный параметр связан симметрией.
///
/// Пустая строка — связи нет: значение задано самим определением системы
/// (например, γ = 120° у гексагональной или α = β = γ = 90° у ортромбической).
std::string cellSymmetryLink(CrystalSystem system, const std::string& name) {
    switch (system) {
        case CrystalSystem::Cubic:
            if (name == "b" || name == "c") return "a";
            return "";
        case CrystalSystem::Tetragonal:
            if (name == "b") return "a";
            return "";
        case CrystalSystem::Hexagonal:
            if (name == "b") return "a";
            return "";
        case CrystalSystem::Rhombohedral:
            if (name == "b" || name == "c") return "a";
            if (name == "beta" || name == "gamma") return "alpha";
            return "";
        case CrystalSystem::Orthorhombic:
        case CrystalSystem::Monoclinic:
        case CrystalSystem::Triclinic:
            break;
    }
    return "";
}

/// Подпись причины фиксации параметра (человекочитаемая).
std::string cellFixCauseLabel(const std::string& cause) {
    if (cause == "symmetry") return "задан симметрией";
    if (cause == "user") return "зафиксирован пользователем (уточнение ячейки выключено)";
    if (cause == "phase_spec") return "зафиксирован спецификацией фазы";
    return "";
}

/// Подпись источника начального значения параметра (человекочитаемая).
std::string cellSourceLabel(const std::string& source) {
    if (source == "cif") return "файл CIF";
    if (source == "model") return "модель фазы";
    if (source == "symmetry") return "соотношение симметрии";
    return "не указан";
}

std::vector<std::string> cellParameterNames(CrystalSystem system) {
    return cellParamNames(system);
}

std::vector<std::string> cellSymmetryConstraints(CrystalSystem system) {
    switch (system) {
        case CrystalSystem::Triclinic:
            return {"нет: a, b, c, α, β, γ независимы"};
        case CrystalSystem::Monoclinic:
            return {"α = γ = 90°"};
        case CrystalSystem::Orthorhombic:
            return {"α = β = γ = 90°"};
        case CrystalSystem::Tetragonal:
            return {"a = b", "α = β = γ = 90°"};
        case CrystalSystem::Hexagonal:
            return {"b = a", "γ = 120°", "α = β = 90°"};
        case CrystalSystem::Rhombohedral:
            return {"α = β = γ"};
        case CrystalSystem::Cubic:
            return {"a = b = c", "α = β = γ = 90°"};
    }
    return {};
}

Cell cellWithSymmetry(CrystalSystem system, const Cell& cell) {
    Cell out = cell;
    switch (system) {
        case CrystalSystem::Cubic:
            out.b = out.a;
            out.c = out.a;
            out.alpha = out.beta = out.gamma = 90.0;
            break;
        case CrystalSystem::Tetragonal:
            out.b = out.a;
            out.alpha = out.beta = out.gamma = 90.0;
            break;
        case CrystalSystem::Orthorhombic:
            out.alpha = out.beta = out.gamma = 90.0;
            break;
        case CrystalSystem::Hexagonal:
            out.b = out.a;
            out.alpha = out.beta = 90.0;
            out.gamma = 120.0;
            break;
        case CrystalSystem::Rhombohedral:
            out.b = out.a;
            out.c = out.a;
            out.beta = out.alpha;
            out.gamma = out.alpha;
            break;
        case CrystalSystem::Monoclinic:
            out.alpha = 90.0;
            out.gamma = 90.0;
            break;
        case CrystalSystem::Triclinic:
            break;
    }
    return out;
}

std::vector<CandidateEvaluation> rankCandidates(const std::vector<double>& x,
                                                 const std::vector<double>& y,
                                                 const std::vector<ReferencePhase>& active,
                                                 const std::vector<ReferencePhase>& candidates,
                                                 const std::vector<SpectrumComponent>& spectrum,
                                                 const RefineConfig& cfg,
                                                 const std::vector<double>* sigma,
                                                 double min_delta_rwp_percent_points,
                                                 int min_exclusive_matches,
                                                 std::vector<std::vector<UnmatchedRef>>* unmatched_ref,
                                                 std::vector<std::vector<UnmatchedObs>>* unmatched_obs,
                                                 const TrialOptions& options,
                                                 double ambiguity_delta_rwp_percent_points) {
    // Ранжирование перенесено в core/src/ranking.cpp: правило решения и его
    // формулировки существуют в единственном экземпляре. Здесь — только
    // переадресация, чтобы прежний публичный вызов xrd::rankCandidates
    // продолжал работать.
    //
    // Модель фона передаётся дальше: без неё команда rank считала Rwp в
    // другой шкале, чем окно, и решения о расхождении не совпадали.
    return ranking::rankCandidates(x, y, active, candidates, spectrum, cfg, sigma,
                                   min_delta_rwp_percent_points, min_exclusive_matches,
                                   unmatched_ref, unmatched_obs, options,
                                   ambiguity_delta_rwp_percent_points);
}

}  // namespace xrd
