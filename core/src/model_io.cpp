/**
 * @file model_io.cpp
 * @brief Реализация единого чтения JSON-модели эталонных фаз.
 */

#include "xrd/model_io.hpp"

#include "xrd/crystal.hpp"

namespace xrd {

namespace {

/// Название типа значения JSON — для сообщения об ошибке формата.
const char* jsonTypeName(const Json& node) {
    switch (node.type()) {
    case Json::Type::Null:
        return "null";
    case Json::Type::Bool:
        return "логическое значение";
    case Json::Type::Number:
        return "число";
    case Json::Type::String:
        return "строка";
    case Json::Type::Array:
        return "массив";
    case Json::Type::Object:
        return "объект";
    }
    return "неизвестное значение";
}

}  // namespace

RirValue readRirValue(const Json& node) {
    RirValue result;
    if (node.isNull()) {
        // Поля нет (или оно null) — коэффициент рассеяния просто неизвестен.
        return result;
    }
    if (node.isNumber()) {
        // Простой формат: {"rir": 46.0}.
        const double number = node.asNumber(0.0);
        if (number > 0.0) {
            result.available = true;
            result.value = number;
        }
        return result;
    }
    if (!node.isObject()) {
        result.malformed = true;
        result.problem = std::string("поле rir записано как ") + jsonTypeName(node) +
                         " — ожидается число или объект {\"value\": …, \"source\": …}";
        return result;
    }
    const Json& value = node["value"];
    if (value.isNull()) {
        // Формат «значение недоступно»: конкретная причина берётся из модели.
        if (node["reason"].isString()) result.reason = node["reason"].asString();
        return result;
    }
    if (!value.isNumber()) {
        result.malformed = true;
        result.problem = std::string("поле rir.value записано как ") + jsonTypeName(value) +
                         " — ожидается число";
        return result;
    }
    const double number = value.asNumber(0.0);
    if (number <= 0.0) {
        // Неположительное значение равносильно отсутствию коэффициента.
        if (node["reason"].isString()) result.reason = node["reason"].asString();
        return result;
    }
    result.available = true;
    result.value = number;
    if (node["source"].isString()) result.source = node["source"].asString();
    if (node["reason"].isString()) result.reason = node["reason"].asString();
    return result;
}

bool applyRir(const Json& node, ReferencePhase& phase) {
    const RirValue parsed = readRirValue(node);
    if (parsed.malformed) {
        // Значение не принимается: коэффициент считается недоступным, а
        // причина сохраняется — она попадёт в отчёт о количественном анализе.
        phase.has_rir = false;
        phase.rir = 0.0;
        phase.rir_source.clear();
        phase.rir_reason = parsed.problem;
        return false;
    }
    phase.has_rir = parsed.available;
    phase.rir = parsed.available ? parsed.value : 0.0;
    phase.rir_source = parsed.source;
    phase.rir_reason = parsed.reason;
    return true;
}

std::vector<ReferencePhase> parseReferencePhases(
    const Json& root, std::vector<PhaseRirProblem>* problems) {
    std::vector<ReferencePhase> phases;
    const Json& array = root["phases"];
    if (!array.isArray()) {
        return phases;
    }
    for (std::size_t i = 0; i < array.size(); ++i) {
        const Json& item = array.at(i);
        ReferencePhase phase;
        phase.phase_id = item["phase_id"].asString();
        phase.name = item["name"].asString();
        phase.source = item["source"].asString();
        const Json& cell = item["cell"];
        phase.cell.a = cell["a"].asNumber(0.0);
        phase.cell.b = cell["b"].asNumber(phase.cell.a);
        phase.cell.c = cell["c"].asNumber(phase.cell.a);
        phase.cell.alpha = cell["alpha"].asNumber(90.0);
        phase.cell.beta = cell["beta"].asNumber(90.0);
        phase.cell.gamma = cell["gamma"].asNumber(90.0);
        // Система определяется по имени и геометрии ячейки: для тригональных
        // фаз установка осей (γ = 120° или α = β = γ) выбирается по ячейке.
        phase.system = crystalSystemFor(item["system"].asString("cubic"), phase.cell);
        const Json& hkl = item["hkl"];
        for (std::size_t k = 0; k < hkl.size(); ++k) {
            const Json& triple = hkl.at(k);
            Hkl h;
            h.h = static_cast<int>(triple.at(0).asInt(0));
            h.k = static_cast<int>(triple.at(1).asInt(0));
            h.l = static_cast<int>(triple.at(2).asInt(0));
            phase.hkl.push_back(h);
        }
        const Json& intensities = item["reference_intensities"];
        for (std::size_t k = 0; k < intensities.size(); ++k) {
            phase.reference_intensities.push_back(intensities.at(k).asNumber(0.0));
        }
        if (!applyRir(item["rir"], phase) && problems != nullptr) {
            problems->push_back({phase.phase_id, phase.rir_reason});
        }
        phases.push_back(phase);
    }
    return phases;
}

}  // namespace xrd
