/**
 * @file test_import_physical.cpp
 * @brief Импорт реального .mdi: физическая шкала, независимость от разбивки
 *        по строкам, путь с кириллицей и знаком «°», обрезка файла.
 *
 * Проверяется то, что важно исследователю:
 *   * реальное измерение SrW N5 читается целиком: 4501 точка, 5…95°, шаг 0,02°,
 *     длина волны 1,54184 Å из заголовка, без столбца σ;
 *   * число значений в строке не влияет на результат;
 *   * путь с кириллицей, пробелами и знаком «°» даёт тот же профиль;
 *   * обрезанный файл даёт понятную ошибку с ожидаемым и фактическим числом
 *     точек, а не молчаливую подгонку.
 *
 * Реальный файл берётся из комплектного каталога testdata — тест не зависит
 * от дерева исходников и работает из распакованной поставки.
 */

#include "test_main.hpp"
#include "test_paths.hpp"

#include "xrd/args.hpp"
#include "xrd/profile.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

/// Путь к реальному измерению в комплекте testdata.
std::filesystem::path realMeasurement() {
    return xrdtest::testDataFile("measurements/SrW_N5_real.mdi");
}

/// Пишет текст в файл (путь — UTF-8, на Windows он переводится в UTF-16).
bool writeText(const std::filesystem::path& path, const std::string& text) {
    std::ofstream stream(xrd::pathFromUtf8(path.u8string()),
                         std::ios::binary | std::ios::trunc);
    if (!stream) return false;
    stream << text;
    return stream.good();
}

/// Читает файл целиком.
bool readText(const std::filesystem::path& path, std::string& out) {
    std::ifstream stream(xrd::pathFromUtf8(path.u8string()), std::ios::binary);
    if (!stream) return false;
    std::ostringstream buffer;
    buffer << stream.rdbuf();
    out = buffer.str();
    return true;
}

/// Разбивает текст на строки (CRLF, LF и одиночный CR — один перевод строки).
std::vector<std::string> splitLines(const std::string& text) {
    std::vector<std::string> lines;
    std::string current;
    for (const char ch : text) {
        if (ch == '\n') {
            lines.push_back(current);
            current.clear();
        } else if (ch != '\r') {
            current.push_back(ch);
        }
    }
    lines.push_back(current);
    return lines;
}

/// Является ли строка полностью числовой.
bool onlyNumbers(const std::string& line, std::vector<std::string>& tokens) {
    tokens.clear();
    std::istringstream stream(line);
    std::string token;
    while (stream >> token) tokens.push_back(token);
    if (tokens.empty()) return false;
    for (const std::string& item : tokens) {
        try {
            std::size_t used = 0;
            const double value = std::stod(item, &used);
            if (used != item.size() || !std::isfinite(value)) return false;
        } catch (...) {
            return false;
        }
    }
    return true;
}

/// Разбирает .mdi на заголовок, значения данных и хвост.
struct MdiParts {
    std::string header;
    std::vector<std::string> values;  ///< текст значений без хвоста
    std::string tail;                 ///< маркер «-1 0 0»
};

bool splitMdi(const std::string& text, MdiParts& parts) {
    const std::vector<std::string> lines = splitLines(text);
    std::size_t index = 0;
    std::vector<std::string> tokens;
    for (; index < lines.size(); ++index) {
        if (onlyNumbers(lines[index], tokens)) break;
        parts.header += lines[index];
        parts.header += "\n";
    }
    if (index >= lines.size()) return false;
    std::vector<std::string> all;
    for (; index < lines.size(); ++index) {
        if (!onlyNumbers(lines[index], tokens)) continue;
        all.insert(all.end(), tokens.begin(), tokens.end());
    }
    if (all.size() < 3) return false;
    const std::size_t n = all.size();
    if (all[n - 3] == "-1." || all[n - 3] == "-1") {
        parts.tail = all[n - 3] + " " + all[n - 2] + " " + all[n - 1];
        all.resize(n - 3);
    }
    parts.values = all;
    return true;
}

/// Собирает .mdi из заголовка и значений, укладывая по per_line на строку.
std::string buildMdi(const MdiParts& parts, std::size_t per_line) {
    std::string text = parts.header;
    for (std::size_t i = 0; i < parts.values.size(); ++i) {
        if (per_line > 0 && i % per_line != 0) text += " ";
        text += parts.values[i];
        if (per_line > 0 && (i % per_line == per_line - 1 || i + 1 == parts.values.size())) {
            text += "\n";
        }
    }
    if (!parts.tail.empty()) text += parts.tail + "\n";
    return text;
}

}  // namespace

TEST(import_real_mdi_has_expected_physical_scale) {
    const std::filesystem::path path = realMeasurement();
    REQUIRE(!path.empty());
    const xrd::ProfileRead read = xrd::readProfileFile(path.u8string());
    REQUIRE(read.error.empty());
    const xrd::Profile& profile = read.profile;
    REQUIRE(profile.size() == 4501);
    REQUIRE(std::fabs(profile.two_theta_min() - 5.0) < 1e-6);
    REQUIRE(std::fabs(profile.two_theta_max() - 95.0) < 1e-6);
    REQUIRE(std::fabs(profile.step_mean() - 0.02) < 1e-9);
    // Длина волны — из заголовка файла.
    const std::optional<double> lambda = profile.wavelength_A();
    REQUIRE(lambda.has_value());
    REQUIRE(std::fabs(*lambda - 1.54184) < 1e-9);
    // Столбца σ в файле нет — это должно быть сказано прямо.
    REQUIRE(!profile.has_sigma);
    REQUIRE(!profile.sigma_reason.empty());
    // Хвост «-1 0 0» — не данные.
    REQUIRE(profile.has_tail);
    REQUIRE(profile.intensity.size() == 4501);
}

TEST(import_real_mdi_reads_from_path_with_cyrillic_spaces_and_degree) {
    const std::filesystem::path source = realMeasurement();
    REQUIRE(!source.empty());
    std::string text;
    REQUIRE(readText(source, text));

    // Путь строится из UTF-8: литерал с кириллицей в узкой строке на
    // Windows трактуется в ANSI-кодовой странице, и имя файла исказилось бы.
    const std::filesystem::path directory = xrd::pathFromUtf8(
        xrdtest::tempDirectory().u8string() + "/папка с пробелами °");
    std::error_code code;
    std::filesystem::create_directories(directory, code);
    const std::filesystem::path copy = xrd::pathFromUtf8(
        directory.u8string() + "/образец °C.mdi");
    REQUIRE(writeText(copy, text));

    const xrd::ProfileRead read = xrd::readProfileFile(copy.u8string());
    REQUIRE(read.error.empty());
    REQUIRE(read.profile.size() == 4501);
    // Имя файла сохраняется в отчёте как есть — путь не должен искажаться.
    REQUIRE(read.profile.source_path.find("образец") != std::string::npos);
}

TEST(import_mdi_does_not_depend_on_values_per_line) {
    const std::filesystem::path source = realMeasurement();
    REQUIRE(!source.empty());
    std::string text;
    REQUIRE(readText(source, text));
    MdiParts parts;
    REQUIRE(splitMdi(text, parts));
    REQUIRE(parts.values.size() == 4501);

    const std::filesystem::path directory = xrdtest::tempDirectory();
    for (const std::size_t per_line : {std::size_t(1), std::size_t(3), std::size_t(11),
                                       std::size_t(4501)}) {
        const std::filesystem::path path = directory /
            ("перекладка " + std::to_string(per_line) + ".mdi");
        REQUIRE(writeText(path, buildMdi(parts, per_line)));
        const xrd::ProfileRead read = xrd::readProfileFile(path.u8string());
        REQUIRE(read.error.empty());
        REQUIRE(read.profile.size() == 4501);
        REQUIRE(std::fabs(read.profile.two_theta_min() - 5.0) < 1e-6);
        REQUIRE(std::fabs(read.profile.two_theta_max() - 95.0) < 1e-6);
        for (std::size_t i = 0; i < 4501; ++i) {
            REQUIRE(std::fabs(read.profile.intensity[i] - parts.values.empty()
                                                  ? 0.0
                                                  : std::stod(parts.values[i])) < 1e-6);
        }
    }
}

TEST(import_synthetic_mdi_step_0_01_gives_exactly_9001_points) {
    const std::size_t n_points = 9001;
    const double start = 5.0;
    const double step = 0.01;
    std::ostringstream text;
    text << "File format: STOE .mdi\n"
         << "Two theta range: " << start << " "
         << start + step * static_cast<double>(n_points - 1) << " deg\n"
         << "Two theta step: " << step << " deg\n"
         << "Number of points: " << n_points << "\n"
         << "Anode: cu 1.54184\n";
    for (std::size_t i = 0; i < n_points; ++i) {
        text << (10.0 + static_cast<double>(i % 37)) << "\n";
    }
    text << "-1 0 0\n";

    const std::filesystem::path path = xrdtest::tempDirectory() / "сетка 0.01°.mdi";
    REQUIRE(writeText(path, text.str()));
    const xrd::ProfileRead read = xrd::readProfileFile(path.u8string());
    REQUIRE(read.error.empty());
    REQUIRE(read.profile.size() == 9001);
    REQUIRE(std::fabs(read.profile.two_theta_min() - 5.0) < 1e-9);
    REQUIRE(std::fabs(read.profile.two_theta_max() - 95.0) < 1e-9);
    REQUIRE(std::fabs(read.profile.step_mean() - 0.01) < 1e-9);
}

TEST(import_truncated_mdi_reports_expected_and_actual_points) {
    const std::filesystem::path source = realMeasurement();
    REQUIRE(!source.empty());
    std::string text;
    REQUIRE(readText(source, text));
    MdiParts parts;
    REQUIRE(splitMdi(text, parts));
    REQUIRE(parts.values.size() == 4501);

    // Обрезаем половину данных: ядро обязано сказать, чего не хватает.
    MdiParts cut;
    cut.header = parts.header;
    cut.values.assign(parts.values.begin(), parts.values.begin() + 2200);
    cut.tail = parts.tail;
    const std::filesystem::path path = xrdtest::tempDirectory() / "обрезанный.mdi";
    REQUIRE(writeText(path, buildMdi(cut, 8)));

    const xrd::ProfileRead read = xrd::readProfileFile(path.u8string());
    REQUIRE(!read.error.empty());
    REQUIRE(read.profile.size() == 0);
    // В сообщении — и ожидаемое, и фактическое число точек.
    REQUIRE(read.error.find("4501") != std::string::npos);
    REQUIRE(read.error.find("2200") != std::string::npos);
}
