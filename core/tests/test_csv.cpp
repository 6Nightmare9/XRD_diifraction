/**
 * @file test_csv.cpp
 * @brief Тесты чтения и записи CSV.
 */

#include "test_main.hpp"
#include "test_paths.hpp"

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "xrd/args.hpp"
#include "xrd/csv.hpp"

using xrd::CsvWriter;
using xrd::readCsvHeader;
using xrd::readCsvRows;
using xrd::writeCsvFile;

namespace {

/// Путь временного файла внутри каталога прогона тестов.
///
/// Каталог берётся из std::filesystem::temp_directory_path() и создаётся
/// один раз на прогон (xrdtest::tempDirectory), поэтому тест не зависит ни
/// от переменной TMPDIR, ни от текущего рабочего каталога.
std::string tempPath(const std::string& name) {
    const std::filesystem::path directory = xrdtest::tempDirectory();
    return (directory / name).string();
}

/// Проверяет, что файл существует и открывается на чтение.
bool fileIsReadable(const std::string& path) {
    std::error_code code;
    // Путь в UTF-16: на Windows узкая строка трактуется как ANSI, и путь
    // с кириллицей или знаком «°» не нашёлся бы.
    const std::filesystem::path full = xrd::existingPath(path);
    if (!std::filesystem::is_regular_file(full, code)) {
        return false;
    }
    std::ifstream probe(full, std::ios::binary);
    return probe.good();
}

/// Читает файл целиком в строку.
std::string readFile(const std::string& path) {
    std::ifstream file(xrd::existingPath(path), std::ios::binary);
    std::stringstream buffer;
    buffer << file.rdbuf();
    return buffer.str();
}

}  // namespace

TEST(csv_writer_writes_rows_to_stream) {
    std::ostringstream out;
    CsvWriter writer(out);
    writer.writeRow({"a", "b"});
    writer.writeRow({"1", "2"});
    CHECK_EQ(out.str(), "a,b\n1,2\n");
}

TEST(csv_writer_quotes_special_values) {
    std::ostringstream out;
    CsvWriter writer(out);
    writer.writeRow({"a,b", "c\"d", "e\nf"});
    CHECK_EQ(out.str(), "\"a,b\",\"c\"\"d\",\"e\nf\"\n");
}

TEST(csv_roundtrip_through_file) {
    const std::string path = tempPath("xrdcore_csv_roundtrip.csv");
    // Каталог прогона и файл проверяются до чтения результата.
    REQUIRE(std::filesystem::is_directory(xrdtest::tempDirectory()));
    const std::vector<std::string> header = {"name", "value"};
    const std::vector<std::vector<std::string>> rows = {
        {"образец", "1"}, {"второй", "2"}};
    writeCsvFile(path, header, rows);

    REQUIRE(fileIsReadable(path));
    const std::string text = readFile(path);
    const std::vector<std::string> parsedHeader = readCsvHeader(text);
    CHECK_EQ(parsedHeader.size(), static_cast<std::size_t>(2));
    CHECK_EQ(parsedHeader[0], "name");
    CHECK_EQ(parsedHeader[1], "value");

    const std::vector<std::vector<std::string>> parsedRows = readCsvRows(text);
    CHECK_EQ(parsedRows.size(), static_cast<std::size_t>(2));
    CHECK_EQ(parsedRows[0][0], "образец");
    CHECK_EQ(parsedRows[0][1], "1");
    CHECK_EQ(parsedRows[1][1], "2");

    // Удаляется только файл этого теста; каталог прогона убирает раннер.
    std::remove(path.c_str());
}

TEST(csv_values_with_commas) {
    const std::string text = "a,b\n\"раз, два\",обычное\n";
    const std::vector<std::vector<std::string>> rows = readCsvRows(text);
    CHECK_EQ(rows.size(), static_cast<std::size_t>(1));
    CHECK_EQ(rows[0].size(), static_cast<std::size_t>(2));
    CHECK_EQ(rows[0][0], "раз, два");
    CHECK_EQ(rows[0][1], "обычное");
}

TEST(csv_values_with_quotes) {
    const std::string text = "a\n\"он сказал \"\"привет\"\"\"\n";
    const std::vector<std::vector<std::string>> rows = readCsvRows(text);
    CHECK_EQ(rows.size(), static_cast<std::size_t>(1));
    CHECK_EQ(rows[0][0], "он сказал \"привет\"");
}

TEST(csv_newline_inside_quotes) {
    const std::string text = "a,b\n\"строка\nвторая\",2\n";
    const std::vector<std::vector<std::string>> rows = readCsvRows(text);
    CHECK_EQ(rows.size(), static_cast<std::size_t>(1));
    CHECK_EQ(rows[0][0], "строка\nвторая");
    CHECK_EQ(rows[0][1], "2");
}

TEST(csv_empty_values) {
    const std::string text = "a,b,c\n1,,3\n";
    const std::vector<std::vector<std::string>> rows = readCsvRows(text);
    CHECK_EQ(rows.size(), static_cast<std::size_t>(1));
    CHECK_EQ(rows[0].size(), static_cast<std::size_t>(3));
    CHECK_EQ(rows[0][0], "1");
    CHECK_EQ(rows[0][1], "");
    CHECK_EQ(rows[0][2], "3");
}

TEST(csv_crlf_line_endings) {
    const std::string text = "a,b\r\n1,2\r\n3,4\r\n";
    const std::vector<std::string> header = readCsvHeader(text);
    CHECK_EQ(header.size(), static_cast<std::size_t>(2));
    CHECK_EQ(header[0], "a");
    CHECK_EQ(header[1], "b");

    const std::vector<std::vector<std::string>> rows = readCsvRows(text);
    CHECK_EQ(rows.size(), static_cast<std::size_t>(2));
    CHECK_EQ(rows[0][0], "1");
    CHECK_EQ(rows[0][1], "2");
    CHECK_EQ(rows[1][0], "3");
    CHECK_EQ(rows[1][1], "4");
}

TEST(csv_header_only_file_has_no_rows) {
    const std::string text = "a,b,c\n";
    CHECK_EQ(readCsvHeader(text).size(), static_cast<std::size_t>(3));
    CHECK_EQ(readCsvRows(text).size(), static_cast<std::size_t>(0));
}

TEST(csv_empty_text_has_no_header_and_no_rows) {
    CHECK_EQ(readCsvHeader("").size(), static_cast<std::size_t>(0));
    CHECK_EQ(readCsvRows("").size(), static_cast<std::size_t>(0));
}

TEST(csv_write_file_preserves_quoted_content) {
    const std::string path = tempPath("xrdcore_csv_quotes.csv");
    // Каталог прогона и файл проверяются до чтения результата.
    REQUIRE(std::filesystem::is_directory(xrdtest::tempDirectory()));
    writeCsvFile(path, {"a", "b"}, {{"x,y", "он сказал \"да\""}});

    REQUIRE(fileIsReadable(path));
    const std::string text = readFile(path);
    const std::vector<std::vector<std::string>> rows = readCsvRows(text);
    CHECK_EQ(rows.size(), static_cast<std::size_t>(1));
    CHECK_EQ(rows[0][0], "x,y");
    CHECK_EQ(rows[0][1], "он сказал \"да\"");

    // Удаляется только файл этого теста; каталог прогона убирает раннер.
    std::remove(path.c_str());
}

TEST(csv_write_file_without_header) {
    const std::string path = tempPath("xrdcore_csv_noheader.csv");
    // Каталог прогона и файл проверяются до чтения результата.
    REQUIRE(std::filesystem::is_directory(xrdtest::tempDirectory()));
    writeCsvFile(path, {}, {{"1", "2"}});

    REQUIRE(fileIsReadable(path));
    const std::string text = readFile(path);
    CHECK_EQ(readCsvHeader(text).size(), static_cast<std::size_t>(2));
    CHECK_EQ(readCsvRows(text).size(), static_cast<std::size_t>(0));

    // Удаляется только файл этого теста; каталог прогона убирает раннер.
    std::remove(path.c_str());
}

TEST(csv_write_file_reports_unavailable_path) {
    bool thrown = false;
    try {
        // Каталога нет внутри каталога прогона — путь недоступен на любой
        // платформе (абсолютный корень вроде /nonexistent на Windows не годится).
        const std::string path =
            (xrdtest::tempDirectory() / "нет-такого-каталога" / "out.csv").string();
        writeCsvFile(path, {"a"}, {{"1"}});
    } catch (const std::runtime_error&) {
        thrown = true;
    }
    CHECK(thrown);
}
