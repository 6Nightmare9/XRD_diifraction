/**
 * @file csv.cpp
 * @brief Реализация чтения и записи CSV.
 */

#include "xrd/args.hpp"
#include "xrd/csv.hpp"

#include <filesystem>
#include <fstream>
#include <stdexcept>

namespace xrd {
namespace {

/// Проверяет, нужно ли заключать значение в кавычки при записи.
bool needsQuoting(const std::string& value) {
    if (value.empty()) {
        return false;
    }
    for (const char c : value) {
        if (c == ',' || c == '"' || c == '\n' || c == '\r') {
            return true;
        }
    }
    const char first = value.front();
    const char last = value.back();
    return first == ' ' || last == ' ';
}

/// Разбирает весь текст CSV в строки.
std::vector<std::vector<std::string>> parseAllRows(const std::string& text) {
    std::vector<std::vector<std::string>> rows;
    std::vector<std::string> row;
    std::string cell;
    bool inQuotes = false;
    bool rowStarted = false;

    std::size_t i = 0;
    const std::size_t n = text.size();
    while (i < n) {
        const char c = text[i];
        if (inQuotes) {
            if (c == '"') {
                if (i + 1 < n && text[i + 1] == '"') {
                    cell += '"';
                    i += 2;
                    continue;
                }
                inQuotes = false;
                ++i;
                continue;
            }
            cell += c;
            ++i;
            continue;
        }
        if (c == '"' && cell.empty()) {
            inQuotes = true;
            rowStarted = true;
            ++i;
            continue;
        }
        if (c == ',') {
            row.push_back(cell);
            cell.clear();
            rowStarted = true;
            ++i;
            continue;
        }
        if (c == '\r' || c == '\n') {
            if (c == '\r' && i + 1 < n && text[i + 1] == '\n') {
                ++i;
            }
            row.push_back(cell);
            cell.clear();
            rows.push_back(row);
            row.clear();
            rowStarted = false;
            ++i;
            continue;
        }
        cell += c;
        rowStarted = true;
        ++i;
    }
    if (rowStarted || !cell.empty() || !row.empty()) {
        row.push_back(cell);
        rows.push_back(row);
    }
    return rows;
}

}  // namespace

CsvWriter::CsvWriter(std::ostream& out) : m_out(out) {}

void CsvWriter::writeRow(const std::vector<std::string>& values) {
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i > 0) {
            m_out << ',';
        }
        const std::string& value = values[i];
        if (!needsQuoting(value)) {
            m_out << value;
            continue;
        }
        m_out << '"';
        for (const char c : value) {
            if (c == '"') {
                m_out << '"';
            }
            m_out << c;
        }
        m_out << '"';
    }
    m_out << '\n';
    m_out.flush();
}

std::vector<std::vector<std::string>> readCsvRows(const std::string& text) {
    const std::vector<std::vector<std::string>> all = parseAllRows(text);
    if (all.empty()) {
        return {};
    }
    return std::vector<std::vector<std::string>>(all.begin() + 1, all.end());
}

std::vector<std::string> readCsvHeader(const std::string& text) {
    const std::vector<std::vector<std::string>> all = parseAllRows(text);
    if (all.empty()) {
        return {};
    }
    return all.front();
}

void writeCsvFile(const std::string& path,
                  const std::vector<std::string>& header,
                  const std::vector<std::vector<std::string>>& rows) {
    std::ofstream file(xrd::pathFromUtf8(path), std::ios::binary | std::ios::trunc);
    if (!file) {
        throw std::runtime_error("Не удалось открыть файл для записи: " + path);
    }
    CsvWriter writer(file);
    if (!header.empty()) {
        writer.writeRow(header);
    }
    for (const std::vector<std::string>& row : rows) {
        writer.writeRow(row);
    }
    file.flush();
    if (!file) {
        throw std::runtime_error("Ошибка записи файла: " + path);
    }
}

}  // namespace xrd
