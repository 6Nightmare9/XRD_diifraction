// ---------------------------------------------------------------------------
// Модель источника излучения: перевод спецификации в список компонент
// спектра ядра и текстовое описание.
//
// Здесь нет физики: компоненты SpectrumComponent собирает ядро уточнения
// (core/src/engine.cpp), а этот модуль только задаёт, КАКИЕ компоненты и с
// каким отношением интенсивностей работать. Поэтому окно и командная
// строка получают один и тот же спектр.
// ---------------------------------------------------------------------------

#include "xrd/radiation.hpp"

#include <algorithm>
#include <sstream>

namespace xrd {

namespace {

/// Компонента основной линии.
SpectrumComponent primaryComponent(double wavelength, const std::string& source) {
    SpectrumComponent component;
    component.wavelength_A = wavelength;
    component.intensity_ratio = 1.0;
    component.role = "primary";
    component.source = source;
    return component;
}

/// Компонента второй линии дублета.
SpectrumComponent secondaryComponent(double wavelength, double ratio,
                                     const std::string& source) {
    SpectrumComponent component;
    component.wavelength_A = wavelength;
    component.intensity_ratio = ratio;
    component.role = "secondary";
    component.source = source;
    return component;
}

/// Отношение длин волн линий Cu Kα2/Kα1.
constexpr double kCuLineRatio = kCuKa2Wavelength / kCuKa1Wavelength;

}  // namespace

std::string radiationModeLabel(RadiationMode mode) {
    switch (mode) {
        case RadiationMode::FromHeader:
            return "λ из измерения (заголовок)";
        case RadiationMode::Single:
            return "одночастотное (заданная λ)";
        case RadiationMode::CuKa1:
            return "Cu Kα1 (пресет)";
        case RadiationMode::CuDoublet:
            return "дублет Cu Kα1/Kα2 (пресет)";
        case RadiationMode::Custom:
            return "пользовательские параметры (λ₁, λ₂, Iα2/Iα1)";
    }
    return "неизвестный режим";
}

std::vector<SpectrumComponent> cuDoubletFromEffective(double effective_lambda,
                                                       double ratio) {
    std::vector<SpectrumComponent> out;
    const double r = std::max(0.0, ratio);
    double lambda1 = kCuKa1Wavelength;
    if (effective_lambda > 0.0) {
        // λ_eff = λ1·(1 + r·k)/(1 + r), k = λ2/λ1  →  λ1 = λ_eff(1 + r)/(1 + r·k)
        lambda1 = effective_lambda * (1.0 + r) / (1.0 + r * kCuLineRatio);
    }
    const double lambda2 = lambda1 * kCuLineRatio;
    out.push_back(primaryComponent(lambda1, effective_lambda > 0.0 ? "header" : "preset"));
    out.push_back(secondaryComponent(lambda2, r,
                                     effective_lambda > 0.0 ? "header" : "preset"));
    return out;
}

std::vector<SpectrumComponent> RadiationSpec::components() const {
    std::vector<SpectrumComponent> out;
    switch (mode) {
        case RadiationMode::FromHeader:
            // Длина волны из заголовка — одночастотный расчёт: она может быть
            // эффективной (средневзвешенной), и выделение Kα1 из неё не следует.
            if (has_header_lambda && header_lambda_A > 0.0) {
                out.push_back(primaryComponent(header_lambda_A, "header"));
            } else {
                // Длины волны в заголовке нет: работаем на заданной вручную
                // и сообщаем причину (unknownReason).
                out.push_back(primaryComponent(lambda1_A, "user"));
            }
            break;
        case RadiationMode::Single:
            out.push_back(primaryComponent(lambda1_A, "user"));
            break;
        case RadiationMode::CuKa1:
            out.push_back(primaryComponent(kCuKa1Wavelength, "preset"));
            break;
        case RadiationMode::CuDoublet: {
            const bool absolute = doublet_absolute || !has_header_lambda;
            if (absolute) {
                out.push_back(primaryComponent(kCuKa1Wavelength, "preset"));
                out.push_back(secondaryComponent(kCuKa2Wavelength, ratio, "preset"));
            } else {
                out = cuDoubletFromEffective(header_lambda_A, ratio);
            }
            break;
        }
        case RadiationMode::Custom:
            out.push_back(primaryComponent(lambda1_A, "user"));
            out.push_back(secondaryComponent(lambda2_A, ratio, "user"));
            break;
    }
    return out;
}

double RadiationSpec::primaryWavelength() const {
    const std::vector<SpectrumComponent> list = components();
    if (list.empty()) return 0.0;
    return list.front().wavelength_A;
}

bool RadiationSpec::isDoublet() const {
    return components().size() > 1;
}

std::string RadiationSpec::modeLabel() const {
    return radiationModeLabel(mode);
}

std::string RadiationSpec::describe() const {
    std::ostringstream out;
    out << modeLabel();
    const std::vector<SpectrumComponent> list = components();
    switch (mode) {
        case RadiationMode::FromHeader:
            if (has_header_lambda && header_lambda_A > 0.0) {
                out << ": λ = " << header_lambda_A << " Å";
                if (!header_source.empty()) out << " (" << header_source << ")";
            } else {
                out << ": λ в заголовке недоступна";
                if (!header_reason.empty()) out << " — " << header_reason;
                out << "; в расчёте используется заданная вручную λ = " << lambda1_A
                    << " Å";
            }
            break;
        case RadiationMode::Single:
            out << ": λ = " << lambda1_A << " Å";
            break;
        case RadiationMode::CuKa1:
            out << ": λ = " << kCuKa1Wavelength << " Å (Kα1)";
            break;
        case RadiationMode::CuDoublet:
            out << ": λ₁ = " << (list.size() > 1 ? list[0].wavelength_A : 0.0)
                << " Å, λ₂ = " << (list.size() > 1 ? list[1].wavelength_A : 0.0)
                << " Å, I(Kα2)/I(Kα1) = " << ratio
                << " (два положения одного отражения, общая площадь)";
            if (!doublet_absolute && has_header_lambda) {
                out << "; линии выведены из эффективной λ = " << header_lambda_A
                    << " Å заголовка";
            } else {
                out << "; абсолютные линии Cu";
            }
            break;
        case RadiationMode::Custom:
            out << ": λ₁ = " << lambda1_A << " Å, λ₂ = " << lambda2_A
                << " Å, I(λ₂)/I(λ₁) = " << ratio
                << " (два положения одного отражения, общая площадь)";
            break;
    }
    return out.str();
}

std::string RadiationSpec::caveat() const {
    if (mode != RadiationMode::FromHeader) return std::string();
    if (!has_header_lambda || header_lambda_A <= 0.0) return std::string();
    std::ostringstream out;
    out << "λ из заголовка файла — эффективная длина волны прибора. Она сама "
           "по себе не подтверждает, что выделялась линия Kα1: при "
           "монохроматизации Kα1/Kα2 сводятся к одной линии, а при "
           "«эффективной» записи в заголовок может попасть и средневзвешенное "
           "значение. Режим «из заголовка» — это одночастотный расчёт по "
           "указанному значению; для проверки раздвоения линий нужен режим "
           "дублета.";
    // Численная сверка: эффективная λ заголовка и взвешенное среднее линий Cu.
    const double effective_mean =
        (kCuKa1Wavelength + kCuKa2ToKa1Ratio * kCuKa2Wavelength) / (1.0 + kCuKa2ToKa1Ratio);
    const double difference = std::abs(header_lambda_A - effective_mean);
    if (difference < 0.001) {
        out << " Для справки: взвешенное среднее линий Cu Kα1/Kα2 при I(Kα2)/I(Kα1) = "
            << kCuKa2ToKa1Ratio << " равно " << effective_mean
            << " Å — это совпадает с значением заголовка (разница "
            << difference << " Å), то есть измерение, вероятно, сделано без "
               "разделения Kα1 и Kα2.";
    }
    return out.str();
}

std::string RadiationSpec::unknownReason() const {
    if (mode != RadiationMode::FromHeader) return std::string();
    if (has_header_lambda && header_lambda_A > 0.0) return std::string();
    if (!header_reason.empty()) return header_reason;
    return "в заголовке файла нет длины волны";
}

std::vector<SpectrumComponent> spectrumForWavelength(double effective_lambda,
                                                      const SpectrumOptions& options,
                                                      std::string& note) {
    std::vector<SpectrumComponent> out;
    const double r = std::max(0.0, options.ratio);
    switch (options.mode) {
        case RadiationMode::FromHeader:
            if (effective_lambda > 0.0) {
                out.push_back(primaryComponent(effective_lambda, "header"));
                note = "одночастотное излучение по длине волны из заголовка";
            } else {
                const double fallback = options.wavelength_A > 0.0
                                            ? options.wavelength_A
                                            : kCuKa1Wavelength;
                SpectrumComponent component = primaryComponent(fallback, "user");
                if (options.wavelength_A <= 0.0) {
                    // Значение по умолчанию подставляется ЯВНО и с причиной:
                    // молчаливая подстановка скрывала бы ошибку в данных.
                    component.source = "default";
                    note = "в заголовке файла нет длины волны — принято "
                           "значение по умолчанию 1.5406 Å (Cu Kα1); задайте "
                           "длину волны явно, если прибор другой";
                } else {
                    note = "в заголовке файла нет длины волны — используется "
                           "заданная вручную λ";
                }
                out.push_back(component);
            }
            break;
        case RadiationMode::Single:
            out.push_back(primaryComponent(options.wavelength_A > 0.0
                                               ? options.wavelength_A
                                               : kCuKa1Wavelength,
                                           "user"));
            note = "одночастотное излучение с заданной вручную λ";
            break;
        case RadiationMode::CuKa1:
            out.push_back(primaryComponent(kCuKa1Wavelength, "preset"));
            note = "пресет Cu Kα1";
            break;
        case RadiationMode::CuDoublet: {
            if (options.wavelength2_A > 0.0) {
                // Вторая линия задана явно: первая берётся из эффективной λ,
                // чтобы отношение сохранило смысл.
                const double lambda1 = (options.wavelength_A > 0.0)
                                           ? options.wavelength_A
                                           : (effective_lambda > 0.0 ? effective_lambda
                                                                   : kCuKa1Wavelength);
                out.push_back(primaryComponent(lambda1, "user"));
                out.push_back(secondaryComponent(options.wavelength2_A, r, "user"));
                note = "дублет с заданными вручную длинами волн";
                break;
            }
            if (options.doublet_absolute || effective_lambda <= 0.0) {
                out.push_back(primaryComponent(kCuKa1Wavelength, "preset"));
                out.push_back(secondaryComponent(kCuKa2Wavelength, r, "preset"));
                note = "дублет Cu Kα1/Kα2 (абсолютные линии)";
            } else {
                out = cuDoubletFromEffective(effective_lambda, r);
                std::ostringstream text;
                text << "дублет Cu Kα1/Kα2, линии выведены из эффективной λ = "
                     << effective_lambda << " Å заголовка: λ₁ = "
                     << out[0].wavelength_A << " Å, λ₂ = " << out[1].wavelength_A
                     << " Å, I(Kα2)/I(Kα1) = " << r;
                note = text.str();
            }
            break;
        }
        case RadiationMode::Custom: {
            const double lambda1 = (options.wavelength_A > 0.0)
                                       ? options.wavelength_A
                                       : (effective_lambda > 0.0 ? effective_lambda
                                                               : kCuKa1Wavelength);
            const double lambda2 = (options.wavelength2_A > 0.0)
                                       ? options.wavelength2_A
                                       : lambda1 * kCuLineRatio;
            out.push_back(primaryComponent(lambda1, "user"));
            out.push_back(secondaryComponent(lambda2, r, "user"));
            std::ostringstream text;
            text << "пользовательский набор: λ₁ = " << lambda1 << " Å, λ₂ = "
                 << lambda2 << " Å, I(λ₂)/I(λ₁) = " << r;
            note = text.str();
            break;
        }
    }
    return out;
}

}  // namespace xrd
