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

/// Читает спецификацию уточнения параметров решётки фазы («cell_refine»).
///
/// Формат тот же, что в эталонном Python-конвейенте: список имён параметров
/// («["a", "c"]») или объект «имя параметра → true | {refine, min, max}».
/// Абсолютные границы из спецификации имеют приоритет над относительными
/// границами общей конфигурации уточнения.
std::vector<CellRefineSpec> parseCellRefine(const Json& node) {
    std::vector<CellRefineSpec> specs;
    if (node.isArray()) {
        for (const Json& item : node.items()) {
            if (!item.isString()) continue;
            CellRefineSpec spec;
            spec.name = item.asString();
            spec.refine = true;
            specs.push_back(spec);
        }
        return specs;
    }
    if (!node.isObject()) return specs;
    for (const std::string& key : node.keys()) {
        const Json& value = node[key];
        CellRefineSpec spec;
        spec.name = key;
        if (value.isBool()) {
            spec.refine = value.asBool();
        } else if (value.isObject()) {
            spec.refine = value["refine"].isBool() ? value["refine"].asBool(true) : true;
            const bool has_min = value["min"].isNumber();
            const bool has_max = value["max"].isNumber();
            if (has_min) spec.lower = value["min"].asNumber();
            if (has_max) spec.upper = value["max"].asNumber();
            spec.has_bounds = has_min && has_max && spec.upper > spec.lower;
        } else {
            continue;
        }
        specs.push_back(spec);
    }
    return specs;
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
        // Имя системы читается из полей «system» и «crystal_system» — обе
        // формы встречаются в моделях (вторая — в эталонных моделях Python).
        // Если имя не задано, система определяется по геометрии ячейки: иначе
        // гексагональная фаза была бы посчитана как кубическая, и уточнялся
        // бы только параметр «a» вместо «a» и «c».
        std::string system_name = item["system"].isString() ? item["system"].asString()
                                                             : item["crystal_system"].asString();
        if (system_name.empty()) {
            phase.system = crystalSystemFromCell(phase.cell);
        } else {
            phase.system = crystalSystemFor(system_name, phase.cell);
        }
        // Спецификация уточнения параметров решётки фазы («cell_refine»):
        // без неё решение об уточнении принимает общий переключатель.
        const Json& cell_refine = item["cell_refine"].isNull() ? item["refine_cell"]
                                                                : item["cell_refine"];
        phase.cell_refine = parseCellRefine(cell_refine);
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
