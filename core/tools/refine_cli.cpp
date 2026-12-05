// Инструмент командной строки для вычислительного ядра уточнения XRD.
//
// Запуск:  xrd_refine_cli <входной_файл> [выходной_файл]
//
// Формат входного файла (текстовый, секции в квадратных скобках):
//
//   [config]
//   method le_bail
//   width_model williamson_hall
//   ...
//
//   [data]
//   x 10.0 10.01 ...
//   y 334.0 314.0 ...
//   sigma 18.276 17.720 ...
//   background_offset 0.0 ...
//
//   [phase SYN-NACL]
//   system cubic
//   cell 5.640 5.640 5.640 90 90 90
//   hkl 1 1 1 100
//   hkl 2 0 0 55
//
//   [spectrum]
//   component 1.5406 1.0 primary
//
// Формат выходного файла — строки «ключ значение», затем секции с массивами.

#include "xrd/engine.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

using xrd::CandidateEvaluation;
using xrd::Cell;
using xrd::CrystalSystem;
using xrd::Hkl;
using xrd::RefineConfig;
using xrd::ReferencePhase;
using xrd::RefineResult;
using xrd::SpectrumComponent;
using xrd::UnmatchedObs;
using xrd::UnmatchedRef;

std::string trim(const std::string& text) {
    const std::size_t begin = text.find_first_not_of(" \t\r\n");
    if (begin == std::string::npos) return std::string();
    const std::size_t end = text.find_last_not_of(" \t\r\n");
    return text.substr(begin, end - begin + 1);
}

bool parseBool(const std::string& text, bool fallback) {
    std::string value = trim(text);
    std::transform(value.begin(), value.end(), value.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    if (value == "1" || value == "true" || value == "yes" || value == "on") return true;
    if (value == "0" || value == "false" || value == "no" || value == "off") return false;
    return fallback;
}

CrystalSystem parseSystem(const std::string& name) {
    const std::string value = trim(name);
    if (value == "triclinic") return CrystalSystem::Triclinic;
    if (value == "monoclinic") return CrystalSystem::Monoclinic;
    if (value == "orthorhombic") return CrystalSystem::Orthorhombic;
    if (value == "tetragonal") return CrystalSystem::Tetragonal;
    if (value == "hexagonal" || value == "trigonal") return CrystalSystem::Hexagonal;
    if (value == "rhombohedral") return CrystalSystem::Rhombohedral;
    if (value == "cubic") return CrystalSystem::Cubic;
    throw std::runtime_error("неизвестная кристаллическая система: '" + name + "'");
}

void applyConfig(const std::string& key, const std::string& value, RefineConfig& cfg) {
    if (key == "method") cfg.method = value;
    else if (key == "width_model") cfg.width_model = value;
    else if (key == "profile_model") cfg.profile_model = value;
    else if (key == "background_mode") cfg.background_mode = value;
    else if (key == "residual_degree") cfg.residual_degree = std::atoi(value.c_str());
    else if (key == "weights_scheme") cfg.weights_scheme = value;
    else if (key == "refine_zero_shift") cfg.refine_zero_shift = parseBool(value, cfg.refine_zero_shift);
    else if (key == "zero_shift") cfg.zero_shift = std::atof(value.c_str());
    else if (key == "zero_min") cfg.zero_min = std::atof(value.c_str());
    else if (key == "zero_max") cfg.zero_max = std::atof(value.c_str());
    else if (key == "refine_cell") cfg.refine_cell = parseBool(value, cfg.refine_cell);
    else if (key == "cell_rel_bounds") cfg.cell_rel_bounds = std::atof(value.c_str());
    else if (key == "refine_fwhm") cfg.refine_fwhm = parseBool(value, cfg.refine_fwhm);
    else if (key == "fwhm_deg") cfg.fwhm_deg = std::atof(value.c_str());
    else if (key == "fwhm_min") cfg.fwhm_min = std::atof(value.c_str());
    else if (key == "fwhm_max") cfg.fwhm_max = std::atof(value.c_str());
    else if (key == "mixing") cfg.mixing = std::atof(value.c_str());
    else if (key == "refine_mixing") cfg.refine_mixing = parseBool(value, cfg.refine_mixing);
    else if (key == "overlap_tolerance_deg") cfg.overlap_tolerance_deg = std::atof(value.c_str());
    else if (key == "inner_iterations") cfg.inner_iterations = std::atoi(value.c_str());
    else if (key == "max_iterations") cfg.max_iterations = std::atoi(value.c_str());
    else if (key == "xtol") cfg.xtol = std::atof(value.c_str());
    else if (key == "ftol") cfg.ftol = std::atof(value.c_str());
    else if (key == "gtol") cfg.gtol = std::atof(value.c_str());
    else if (key == "output_threshold") cfg.output_threshold = std::atof(value.c_str());
    else if (key == "enforce_bounds") cfg.enforce_bounds = parseBool(value, cfg.enforce_bounds);
    else if (key == "counts") cfg.counts = parseBool(value, cfg.counts);
    else if (key == "size_nm") cfg.size_nm = std::atof(value.c_str());
    else if (key == "strain") cfg.strain = std::atof(value.c_str());
    else if (key == "refine_size") cfg.refine_size = parseBool(value, cfg.refine_size);
    else if (key == "refine_strain") cfg.refine_strain = parseBool(value, cfg.refine_strain);
    else if (key == "size_min") cfg.size_min = std::atof(value.c_str());
    else if (key == "size_max") cfg.size_max = std::atof(value.c_str());
    else if (key == "strain_min") cfg.strain_min = std::atof(value.c_str());
    else if (key == "strain_max") cfg.strain_max = std::atof(value.c_str());
    else if (key == "wh_K") cfg.wh_K = std::atof(value.c_str());
    else if (key == "instrument_model") cfg.instrument_model = value;
    else if (key == "instrument_fwhm_deg") cfg.instrument_fwhm_deg = std::atof(value.c_str());
    else if (key == "refine_background") cfg.refine_background = parseBool(value, cfg.refine_background);
    else if (key == "noise_gain") { /* обрабатывается отдельно */ }
    else throw std::runtime_error("неизвестный ключ конфигурации: '" + key + "'");
}

struct Input {
    RefineConfig cfg;
    std::vector<double> x, y, sigma, background, background_offset, weights_source;
    std::vector<ReferencePhase> phases;
    std::vector<SpectrumComponent> spectrum;
    double noise_gain = 1.0;
    std::string mode = "refine";                 ///< refine | rank
    std::vector<std::string> rank_active;        ///< активные фазы (для режима rank)
    double rank_min_delta_rwp = 1.0;             ///< порог улучшения Rwp (п.п.)
    int rank_min_exclusive = 2;                  ///< порог числа уникальных совпадений
};

Input parseInput(const std::string& path) {
    std::ifstream stream(path);
    if (!stream) throw std::runtime_error("не удалось открыть входной файл: " + path);
    Input input;
    std::string line;
    std::string section;
    std::string current_phase;
    std::string array_key;
    bool has_sigma = false, has_background = false, has_offset = false, has_weights_source = false;
    std::map<std::string, std::vector<double>*> arrays;
    arrays["x"] = &input.x;
    arrays["y"] = &input.y;
    arrays["sigma"] = &input.sigma;
    arrays["background"] = &input.background;
    arrays["background_offset"] = &input.background_offset;
    arrays["weights_source"] = &input.weights_source;

    while (std::getline(stream, line)) {
        const std::string text = trim(line);
        if (text.empty() || text[0] == '#') continue;
        if (text[0] == '[') {
            const std::size_t close = text.find(']');
            if (close == std::string::npos) throw std::runtime_error("неверная секция: " + text);
            section = trim(text.substr(1, close - 1));
            array_key.clear();
            if (section.rfind("phase", 0) == 0) {
                current_phase = trim(section.substr(5));
                ReferencePhase phase;
                phase.phase_id = current_phase;
                input.phases.push_back(phase);
            }
            continue;
        }
        // Разбор строки на токены: значения могут идти по одному в строке.
        std::vector<std::string> tokens;
        {
            std::istringstream line_stream(text);
            std::string token;
            while (line_stream >> token) tokens.push_back(token);
        }
        if (tokens.empty()) continue;
        const std::string& key = tokens[0];
        if (section == "config") {
            std::string value;
            for (std::size_t i = 1; i < tokens.size(); ++i) {
                if (i > 1) value += " ";
                value += tokens[i];
            }
            if (key == "noise_gain") {
                input.noise_gain = std::atof(value.c_str());
            } else if (key == "mode") {
                input.mode = value;
                if (input.mode != "refine" && input.mode != "rank") {
                    throw std::runtime_error("неизвестный режим работы: '" + value + "'");
                }
            } else if (key == "rank_active") {
                std::string item;
                for (char ch : value) {
                    if (ch == ',' || ch == ' ' || ch == ';') {
                        if (!item.empty()) input.rank_active.push_back(item);
                        item.clear();
                    } else {
                        item.push_back(ch);
                    }
                }
                if (!item.empty()) input.rank_active.push_back(item);
            } else if (key == "rank_min_delta_rwp") {
                input.rank_min_delta_rwp = std::atof(value.c_str());
            } else if (key == "rank_min_exclusive") {
                input.rank_min_exclusive = std::atoi(value.c_str());
            } else if (key == "background_coefficients") {
                for (std::size_t i = 1; i < tokens.size(); ++i) {
                    input.cfg.background_coefficients.push_back(std::atof(tokens[i].c_str()));
                }
            } else {
                applyConfig(key, value, input.cfg);
            }
        } else if (section == "data") {
            if (arrays.count(key) != 0) {
                array_key = key;
                continue;
            }
            if (!array_key.empty()) {
                for (const std::string& token : tokens) {
                    arrays[array_key]->push_back(std::atof(token.c_str()));
                }
            }
        } else if (section.rfind("phase", 0) == 0) {
            ReferencePhase& phase = input.phases.back();
            if (key == "system") {
                phase.system = parseSystem(tokens.size() > 1 ? tokens[1] : std::string("cubic"));
            } else if (key == "cell") {
                double values[6] = {0, 0, 0, 90, 90, 90};
                for (std::size_t i = 0; i < 6 && i + 1 < tokens.size(); ++i) {
                    values[i] = std::atof(tokens[i + 1].c_str());
                }
                phase.cell.a = values[0];
                phase.cell.b = values[1];
                phase.cell.c = values[2];
                phase.cell.alpha = values[3];
                phase.cell.beta = values[4];
                phase.cell.gamma = values[5];
            } else if (key == "hkl") {
                Hkl hkl;
                hkl.h = (tokens.size() > 1) ? std::atoi(tokens[1].c_str()) : 0;
                hkl.k = (tokens.size() > 2) ? std::atoi(tokens[2].c_str()) : 0;
                hkl.l = (tokens.size() > 3) ? std::atoi(tokens[3].c_str()) : 0;
                const double ref = (tokens.size() > 4) ? std::atof(tokens[4].c_str()) : 1.0;
                phase.hkl.push_back(hkl);
                phase.reference_intensities.push_back(ref);
            } else if (key == "size") {
                phase.size_nm = (tokens.size() > 1) ? std::atof(tokens[1].c_str()) : 0.0;
                phase.has_individual_width = true;
            } else if (key == "strain") {
                phase.strain = (tokens.size() > 1) ? std::atof(tokens[1].c_str()) : 0.0;
                phase.has_individual_width = true;
            } else if (key == "cell_min") {
                phase.cell_min = (tokens.size() > 1) ? std::atof(tokens[1].c_str()) : 0.0;
            } else if (key == "cell_max") {
                phase.cell_max = (tokens.size() > 1) ? std::atof(tokens[1].c_str()) : 0.0;
            } else if (key == "rir") {
                phase.rir = (tokens.size() > 1) ? std::atof(tokens[1].c_str()) : 0.0;
                phase.has_rir = true;
            } else if (key == "name") {
                std::string value;
                for (std::size_t i = 1; i < tokens.size(); ++i) {
                    if (i > 1) value += " ";
                    value += tokens[i];
                }
                phase.name = value;
            } else if (key == "source") {
                std::string value;
                for (std::size_t i = 1; i < tokens.size(); ++i) {
                    if (i > 1) value += " ";
                    value += tokens[i];
                }
                phase.source = value;
            } else {
                throw std::runtime_error("неизвестный ключ фазы: '" + key + "'");
            }
        } else if (section == "spectrum") {
            if (key != "component") throw std::runtime_error("неизвестный ключ спектра: '" + key + "'");
            SpectrumComponent comp;
            if (tokens.size() > 1) comp.wavelength_A = std::atof(tokens[1].c_str());
            if (tokens.size() > 2) comp.intensity_ratio = std::atof(tokens[2].c_str());
            if (tokens.size() > 3) comp.role = tokens[3];
            input.spectrum.push_back(comp);
        } else {
            throw std::runtime_error("неизвестная секция: '" + section + "'");
        }
    }
    has_sigma = !input.sigma.empty();
    has_background = !input.background.empty();
    has_offset = !input.background_offset.empty();
    has_weights_source = !input.weights_source.empty();
    (void)has_sigma; (void)has_background; (void)has_offset; (void)has_weights_source;
    return input;
}

/// Вывод результатов ранжирования кандидатов.
void writeRanking(std::ostream& out,
                  const std::vector<CandidateEvaluation>& evaluations,
                  const std::vector<std::vector<UnmatchedRef>>& unmatched_ref,
                  const std::vector<std::vector<UnmatchedObs>>& unmatched_obs) {
    out << std::setprecision(17);
    for (const CandidateEvaluation& item : evaluations) {
        out << "candidate " << item.phase_id << " decision=" << item.decision
            << " status=" << item.status
            << " rwp_base=" << item.rwp_base
            << " rwp_before=" << item.rwp_before
            << " rwp_after=" << item.rwp_after
            << " delta_rwp=" << item.delta_rwp
            << " delta_rwp_percent_points=" << item.delta_rwp_percent_points
            << " n_newly_explained=" << item.n_newly_explained
            << " n_matched=" << item.n_matched
            << " n_exclusive=" << item.n_exclusive
            << " decision_reason=" << item.decision_reason
            << " exclusion_reason=" << item.exclusion_reason << "\n";
    }
    out << "[unmatched_ref]\n";
    for (std::size_t i = 0; i < evaluations.size() && i < unmatched_ref.size(); ++i) {
        for (const UnmatchedRef& line : unmatched_ref[i]) {
            out << evaluations[i].phase_id << " " << line.hkl.h << " " << line.hkl.k << " "
                << line.hkl.l << " " << line.two_theta_deg << " " << line.intensity << "\n";
        }
    }
    out << "[unmatched_obs]\n";
    for (std::size_t i = 0; i < evaluations.size() && i < unmatched_obs.size(); ++i) {
        for (const UnmatchedObs& peak : unmatched_obs[i]) {
            out << evaluations[i].phase_id << " " << peak.two_theta_deg << " " << peak.intensity
                << "\n";
        }
    }
}

void writeResult(std::ostream& out, const RefineResult& result) {
    // Полная точность double: значения нужны для покадровой сверки с эталоном.
    out << std::setprecision(17);
    out << "status " << result.optimizer.status << "\n";
    out << "stop_reason " << result.optimizer.stop_reason << "\n";
    out << "message " << result.optimizer.message << "\n";
    out << "n_iterations " << result.optimizer.n_iterations << "\n";
    out << "n_function_evals " << result.optimizer.n_function_evals << "\n";
    out << "n_observations " << result.n_observations << "\n";
    out << "n_independent_parameters " << result.n_independent_parameters << "\n";
    out << "Rwp " << result.metrics.Rwp << "\n";
    out << "Rp " << result.metrics.Rp << "\n";
    out << "SSE " << result.metrics.SSE << "\n";
    out << "RMSE " << result.metrics.RMSE << "\n";
    out << "has_Rexp " << (result.metrics.has_Rexp ? 1 : 0) << "\n";
    out << "Rexp " << result.metrics.Rexp << "\n";
    out << "has_GOF " << (result.metrics.has_GOF ? 1 : 0) << "\n";
    out << "GOF " << result.metrics.GOF << "\n";
    out << "has_chi2 " << (result.metrics.has_chi2 ? 1 : 0) << "\n";
    out << "chi2 " << result.metrics.chi2 << "\n";
    out << "chi2_red " << result.metrics.chi2_red << "\n";
    out << "Rexp_reason " << result.metrics.Rexp_reason << "\n";
    out << "chi2_reason " << result.metrics.chi2_reason << "\n";
    for (const std::string& name : result.optimizer.parameters_at_bounds) {
        out << "parameter_at_bound " << name << "\n";
    }
    for (const xrd::PhaseFit& fit : result.phases) {
        out << "phase " << fit.phase_id << " cell_status=" << fit.cell_status
            << " a=" << fit.cell.a << " b=" << fit.cell.b << " c=" << fit.cell.c
            << " alpha=" << fit.cell.alpha << " beta=" << fit.cell.beta
            << " gamma=" << fit.cell.gamma
            << " fwhm=" << fit.fwhm_deg << " mixing=" << fit.mixing
            << " size=" << fit.size_nm << " strain=" << fit.strain
            << " n_lines=" << fit.n_refined_lines << "\n";
    }
    out << "[parameters]\n";
    for (const std::pair<std::string, double>& item : result.parameters) {
        out << item.first << " " << item.second << "\n";
    }
    out << "[model]\n";
    for (double value : result.calculated) out << value << "\n";
    out << "[background]\n";
    for (double value : result.background) out << value << "\n";
    out << "[residual]\n";
    for (double value : result.residual) out << value << "\n";
    out << "[reflections]\n";
    for (const xrd::Reflection& refl : result.reflections) {
        out << refl.phase_id << " " << refl.hkl.h << " " << refl.hkl.k << " " << refl.hkl.l
            << " " << refl.two_theta_deg << " " << refl.two_theta_no_shift_deg << " "
            << refl.fwhm_deg << " " << refl.intensity << " " << refl.relative_intensity
            << " " << refl.multiplicity << " " << refl.overlap_group << " "
            << refl.overlap_size << " " << refl.lo << " " << refl.hi << " "
            << refl.group_id << " " << refl.reflection_id << "\n";
    }
    out << "[history]\n";
    for (const std::pair<double, double>& item : result.history) {
        out << item.first << " " << item.second << "\n";
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Использование: " << argv[0] << " <входной_файл> [выходной_файл]\n";
        return 2;
    }
    try {
        const Input input = parseInput(argv[1]);
        if (input.x.size() != input.y.size()) {
            throw std::runtime_error("размеры массивов углов и интенсивностей не совпадают");
        }
        if (input.mode == "rank") {
            // Активные фазы перечислены в конфигурации, остальные — кандидаты.
            std::vector<ReferencePhase> active;
            std::vector<ReferencePhase> candidates;
            for (const ReferencePhase& phase : input.phases) {
                bool is_active = false;
                for (const std::string& id : input.rank_active) {
                    if (id == phase.phase_id) is_active = true;
                }
                if (is_active) active.push_back(phase);
                else candidates.push_back(phase);
            }
            if (active.empty()) {
                throw std::runtime_error("не заданы активные фазы (rank_active)");
            }
            std::vector<std::vector<UnmatchedRef>> unmatched_ref;
            std::vector<std::vector<UnmatchedObs>> unmatched_obs;
            const std::vector<CandidateEvaluation> evaluations = xrd::rankCandidates(
                input.x, input.y, active, candidates, input.spectrum, input.cfg,
                input.sigma.empty() ? nullptr : &input.sigma,
                input.rank_min_delta_rwp, input.rank_min_exclusive,
                &unmatched_ref, &unmatched_obs);
            if (argc >= 3) {
                std::ofstream out(argv[2]);
                if (!out) {
                    throw std::runtime_error(std::string("не удалось создать выходной файл: ") + argv[2]);
                }
                writeRanking(out, evaluations, unmatched_ref, unmatched_obs);
            } else {
                writeRanking(std::cout, evaluations, unmatched_ref, unmatched_obs);
            }
            return 0;
        }
        // Схема весов выбирается как в эталоне: столбец σ даёт веса 1/σ²;
        // если явно запрошены единичные веса, столбец σ не передаётся.
        const bool unit_weights = (input.cfg.weights_scheme == "unit");
        const RefineResult result = xrd::refinePattern(
            input.x, input.y, input.phases, input.spectrum, input.cfg,
            (unit_weights || input.sigma.empty()) ? nullptr : &input.sigma,
            input.background.empty() ? nullptr : &input.background,
            input.background_offset.empty() ? nullptr : &input.background_offset,
            input.weights_source.empty() ? nullptr : &input.weights_source,
            input.noise_gain);
        if (argc >= 3) {
            std::ofstream out(argv[2]);
            if (!out) throw std::runtime_error(std::string("не удалось создать выходной файл: ") + argv[2]);
            writeResult(out, result);
        } else {
            writeResult(std::cout, result);
        }
    } catch (const std::exception& error) {
        std::cerr << "ошибка: " << error.what() << "\n";
        return 1;
    }
    return 0;
}
