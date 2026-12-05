/**
 * @file test_radiation_doublet.cpp
 * @brief Проверки модели излучения: режимы источника, расщепление дублета
 *        по углу и восстановление заданного отношения площадей компонент.
 *
 * Проверяются:
 *   * режимы RadiationSpec (из заголовка, одночастотный, Cu Kα1, дублет,
 *     пользовательские параметры) и состав спектра в каждом режиме;
 *   * предупреждение о том, что эффективная λ в заголовке .mdi сама по себе
 *     не подтверждает выделение Kα1;
 *   * одно физическое отражение даёт ДВА положения по закону Брэгга, и
 *     разность положений совпадает с расчётом по длинам волн;
 *   * отношение интегральных площадей компонент дублета восстанавливается
 *     из непрерывного профиля (окна выбираются так, чтобы в них не попадали
 *     другие линии фазы).
 */

#include "test_main.hpp"

#include "xrd/engine.hpp"
#include "xrd/radiation.hpp"
#include "xrd/theory.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace {

/// Градусы в радианы.
constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;

/// Длина волны Cu Kα1, Å.
constexpr double kKa1 = 1.5406;
/// Длина волны Cu Kα2, Å.
constexpr double kKa2 = 1.54439;

/// 2θ по закону Брэгга для заданных d и λ, °.
double braggTwoTheta(double d, double wavelength) {
    const double sin_theta = wavelength / (2.0 * d);
    return 2.0 * std::asin(sin_theta) / kDeg2Rad;
}

/// Интеграл профиля по отрезку [from, to] (сумма трапеций).
double profileIntegral(const xrd::TheoryResult& result, double from, double to) {
    double area = 0.0;
    for (std::size_t i = 1; i < result.profile.size(); ++i) {
        const double x0 = result.two_theta_deg[i - 1];
        const double x1 = result.two_theta_deg[i];
        if (x1 < from || x0 > to) continue;
        const double left = std::max(x0, from);
        const double right = std::min(x1, to);
        if (right <= left) continue;
        const double y0 = result.profile[i - 1];
        const double y1 = result.profile[i];
        const double t0 = (x0 > left) ? 0.0 : (left - x0) / (x1 - x0);
        const double t1 = (x1 < right) ? 1.0 : (right - x0) / (x1 - x0);
        const double v0 = y0 + (y1 - y0) * t0;
        const double v1 = y0 + (y1 - y0) * t1;
        area += 0.5 * (v0 + v1) * (right - left);
    }
    return area;
}

/// Запрос теории для кубической фазы с заданной ячейкой.
xrd::TheoryRequest cubicRequest(double a) {
    xrd::TheoryRequest request;
    request.formula = "Si";
    request.space_group = "225";
    request.cell_a = a;
    request.wavelength_A = kKa1;
    request.two_theta_min_deg = 5.0;
    request.two_theta_max_deg = 95.0;
    request.step_deg = 0.01;
    request.fwhm_deg = 0.15;
    return request;
}

}  // namespace

// --- 1. Режимы источника излучения ------------------------------------------

TEST(radiation_modes_give_expected_components) {
    xrd::RadiationSpec spec;
    // Из заголовка: длина волны из файла, один спектральный компонент.
    spec.mode = xrd::RadiationMode::FromHeader;
    spec.has_header_lambda = true;
    spec.header_lambda_A = 1.54184;
    spec.header_source = "заголовок файла";
    std::vector<xrd::SpectrumComponent> components = spec.components();
    CHECK_EQ(components.size(), std::size_t(1));
    if (!components.empty()) {
        CHECK_NEAR(components[0].wavelength_A, 1.54184, 1e-12);
        CHECK_STR_EQ(components[0].source, "header");
    }
    CHECK_NEAR(spec.primaryWavelength(), 1.54184, 1e-12);
    CHECK(!spec.isDoublet());

    // Дублет Cu: две длины волн и отношение интенсивностей.
    //
    // Если известна эффективная λ заголовка, линии дублета ВЫВОДЯТСЯ из неё
    // так, чтобы взвешенное среднее линий совпало с измеренным.
    spec.mode = xrd::RadiationMode::CuDoublet;
    spec.ratio = 0.5;
    components = spec.components();
    CHECK_EQ(components.size(), std::size_t(2));
    if (components.size() == 2) {
        const double weighted_mean =
            (components[0].wavelength_A + spec.ratio * components[1].wavelength_A) /
            (1.0 + spec.ratio);
        CHECK_NEAR(weighted_mean, 1.54184, 1e-9);
        CHECK(components[1].wavelength_A > components[0].wavelength_A);
        CHECK_NEAR(components[1].intensity_ratio, 0.5, 1e-12);
        CHECK_STR_EQ(components[0].role, "primary");
        CHECK_STR_EQ(components[1].role, "secondary");
    }
    CHECK(spec.isDoublet());

    // Абсолютный пресет линий Cu.
    spec.doublet_absolute = true;
    components = spec.components();
    if (components.size() == 2) {
        CHECK_NEAR(components[0].wavelength_A, xrd::kCuKa1Wavelength, 1e-12);
        CHECK_NEAR(components[1].wavelength_A, xrd::kCuKa2Wavelength, 1e-12);
    }
    spec.doublet_absolute = false;

    // Пользовательские параметры: две заданные длины волн и отношение.
    spec.mode = xrd::RadiationMode::Custom;
    spec.lambda1_A = 1.70000;
    spec.lambda2_A = 1.90000;
    spec.ratio = 0.25;
    components = spec.components();
    CHECK_EQ(components.size(), std::size_t(2));
    if (components.size() == 2) {
        CHECK_NEAR(components[0].wavelength_A, 1.7, 1e-12);
        CHECK_NEAR(components[1].wavelength_A, 1.9, 1e-12);
        CHECK_NEAR(components[1].intensity_ratio, 0.25, 1e-12);
    }

    // Cu Kα1 (пресет): монохроматический режим.
    spec.mode = xrd::RadiationMode::CuKa1;
    components = spec.components();
    CHECK_EQ(components.size(), std::size_t(1));
    if (!components.empty()) {
        CHECK_NEAR(components[0].wavelength_A, xrd::kCuKa1Wavelength, 1e-12);
    }
}

TEST(radiation_from_header_warns_about_effective_wavelength) {
    xrd::RadiationSpec spec;
    spec.mode = xrd::RadiationMode::FromHeader;
    spec.has_header_lambda = true;
    spec.header_lambda_A = 1.54184;
    // Эффективная длина волны из заголовка не подтверждает выделение Kα1.
    const std::string caveat = spec.caveat();
    CHECK(!caveat.empty());
    CHECK(caveat.find("Kα1") != std::string::npos);
    // В других режимах предупреждения нет.
    spec.mode = xrd::RadiationMode::CuDoublet;
    CHECK(spec.caveat().empty());

    // Если длины волны в заголовке нет — причина названа явно.
    xrd::RadiationSpec unknown;
    unknown.mode = xrd::RadiationMode::FromHeader;
    unknown.has_header_lambda = false;
    unknown.header_reason = "в заголовке файла нет длины волны";
    CHECK(!unknown.unknownReason().empty());
    CHECK(unknown.caveat().empty());
    CHECK_EQ(unknown.components().size(), std::size_t(1));
}

// --- 2. Расщепление дублета по углу ------------------------------------------

TEST(theory_doublet_splits_one_reflection_into_two_positions) {
    xrd::TheoryRequest request = cubicRequest(3.0);
    request.doublet = true;
    request.doublet_ratio = 0.5;
    // Вторая длина волны задаётся явно: пользовательский дублет.
    request.wavelength2_A = kKa2;
    const xrd::TheoryResult result = xrd::calculateTheory(request);
    CHECK(result.ok);
    CHECK_EQ(result.spectrum.size(), std::size_t(2));

    // Каждое физическое отражение (hkl) встречается ровно дважды: это
    // компоненты одного отражения, а не два независимых отражения.
    std::vector<std::pair<long long, int>> keys;
    for (const xrd::TheoryReflection& line : result.reflections) {
        const long long key = (static_cast<long long>(line.h) * 1000000LL +
                                static_cast<long long>(line.k) * 1000LL +
                                static_cast<long long>(line.l));
        keys.emplace_back(key, line.component);
    }
    std::sort(keys.begin(), keys.end());
    std::size_t index = 0;
    while (index < keys.size()) {
        std::size_t next = index;
        while (next < keys.size() && keys[next].first == keys[index].first) ++next;
        CHECK_EQ(next - index, std::size_t(2));
        CHECK_EQ(keys[index].second, 0);
        CHECK_EQ(keys[index + 1].second, 1);
        index = next;
    }

    // Разность положений компонентов равна разности по закону Брэгга.
    bool checked = false;
    for (const xrd::TheoryReflection& line : result.reflections) {
        if (line.component != 0) continue;
        const xrd::TheoryReflection* second = nullptr;
        for (const xrd::TheoryReflection& other : result.reflections) {
            if (other.component != 1) continue;
            if (other.h == line.h && other.k == line.k && other.l == line.l) {
                second = &other;
                break;
            }
        }
        REQUIRE(second != nullptr);
        const double expected = braggTwoTheta(line.d_A, kKa2) -
                                braggTwoTheta(line.d_A, kKa1);
        CHECK_NEAR(second->two_theta_deg - line.two_theta_deg, expected, 1e-9);
        checked = true;
        break;
    }
    CHECK(checked);
}

// --- 3. Восстановление отношения площадей компонент -------------------------

TEST(theory_doublet_area_ratio_is_restored_from_profile) {
    const double ratio = 0.5;
    xrd::TheoryRequest request = cubicRequest(3.0);
    // Пользовательский дублет с большим расщеплением: компоненты линий не
    // перекрываются, и их площади можно измерить по профилю напрямую.
    request.spectrum.clear();
    xrd::SpectrumComponent primary;
    primary.wavelength_A = kKa1;
    primary.intensity_ratio = 1.0;
    primary.role = "primary";
    primary.source = "user";
    xrd::SpectrumComponent secondary = primary;
    secondary.wavelength_A = 1.9;
    secondary.intensity_ratio = ratio;
    secondary.role = "secondary";
    request.spectrum.push_back(primary);
    request.spectrum.push_back(secondary);

    const xrd::TheoryResult result = xrd::calculateTheory(request);
    CHECK(result.ok);
    CHECK_EQ(result.spectrum.size(), std::size_t(2));

    // Ищем отражение, у которого оба компонента изолированы: в окне ±1,5°
    // вокруг каждого из них нет других линий фазы.
    const double window = 1.5;
    bool measured = false;
    for (const xrd::TheoryReflection& line : result.reflections) {
        if (line.component != 0) continue;
        const xrd::TheoryReflection* second = nullptr;
        for (const xrd::TheoryReflection& other : result.reflections) {
            if (other.component != 1) continue;
            if (other.h == line.h && other.k == line.k && other.l == line.l) {
                second = &other;
                break;
            }
        }
        if (second == nullptr) continue;
        const double lo1 = line.two_theta_deg - window;
        const double hi1 = line.two_theta_deg + window;
        const double lo2 = second->two_theta_deg - window;
        const double hi2 = second->two_theta_deg + window;
        bool isolated = true;
        for (const xrd::TheoryReflection& other : result.reflections) {
            const double position = other.two_theta_deg;
            const bool in_first = position > lo1 && position < hi1;
            const bool in_second = position > lo2 && position < hi2;
            if (!in_first && !in_second) continue;
            // Совпадение с самим отражением допускается.
            if (other.h == line.h && other.k == line.k && other.l == line.l) continue;
            isolated = false;
            break;
        }
        if (!isolated) continue;
        const double area1 = profileIntegral(result, lo1, hi1);
        const double area2 = profileIntegral(result, lo2, hi2);
        CHECK(area1 > 0.0);
        CHECK(area2 > 0.0);
        if (area1 <= 0.0 || area2 <= 0.0) break;
        // Ожидаемое отношение площадей: I(λ1) : I(λ2) = 1 : ratio.
        const double expected = 1.0 / ratio;
        const double obtained = area1 / area2;
        CHECK_NEAR(obtained, expected, 0.03 * expected);
        measured = true;
        break;
    }
    CHECK(measured);
}

// --- 4. Один источник излучения для теории, поиска фаз и уточнения ----------

TEST(theory_spectrum_is_single_source_for_all_paths) {
    xrd::SpectrumComponent component;
    component.wavelength_A = 1.54184;
    component.intensity_ratio = 1.0;
    component.role = "primary";
    component.source = "header";

    xrd::TheoryRequest request = cubicRequest(3.0);
    request.spectrum.push_back(component);
    const xrd::TheoryResult result = xrd::calculateTheory(request);
    CHECK(result.ok);
    // Спектр запроса возвращается без изменений — ядро не подменяет λ.
    CHECK_EQ(result.spectrum.size(), std::size_t(1));
    if (!result.spectrum.empty()) {
        CHECK_NEAR(result.spectrum[0].wavelength_A, 1.54184, 1e-12);
    }
    CHECK_NEAR(result.wavelength_A, 1.54184, 1e-12);
    // Положение линии — по закону Брэгга с ЭТОЙ длиной волны.
    bool checked = false;
    for (const xrd::TheoryReflection& line : result.reflections) {
        CHECK_NEAR(line.two_theta_deg, braggTwoTheta(line.d_A, 1.54184), 1e-9);
        checked = true;
        break;
    }
    CHECK(checked);

    // theorySpectrum() возвращает тот же список, что задан в запросе.
    std::string note;
    const std::vector<xrd::SpectrumComponent> spectrum =
        xrd::theorySpectrum(request, note);
    CHECK_EQ(spectrum.size(), std::size_t(1));
    if (!spectrum.empty()) {
        CHECK_NEAR(spectrum[0].wavelength_A, 1.54184, 1e-12);
    }
    CHECK(!note.empty());
}
