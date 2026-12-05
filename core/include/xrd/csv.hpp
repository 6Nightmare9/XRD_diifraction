/**
 * @file csv.hpp
 * @brief Чтение и запись CSV.
 *
 * Поддерживаются значения в кавычках, запятые и переводы строк внутри
 * кавычек, а также окончания строк CRLF. Реализация использует только
 * стандартную библиотеку C++17.
 */
#ifndef XRD_CSV_HPP
#define XRD_CSV_HPP

#include <ostream>
#include <string>
#include <vector>

namespace xrd {

/**
 * @brief Писатель CSV-строк в поток.
 *
 * Значение заключается в кавычки, если содержит запятую, кавычку,
 * перевод строки или обрамлено пробелами; внутренние кавычки удваиваются.
 */
class CsvWriter {
public:
    /// Создаёт писатель поверх указанного потока.
    explicit CsvWriter(std::ostream& out);

    /// Записывает одну строку значений и перевод строки.
    void writeRow(const std::vector<std::string>& values);

private:
    std::ostream& m_out;  ///< Целевой поток.
};

/**
 * @brief Читает строки данных без строки заголовка.
 *
 * Первая строка текста считается заголовком и в результат не попадает;
 * её читает readCsvHeader(). Если строк нет, возвращается пустой вектор.
 *
 * @param text исходный текст CSV.
 * @return список строк данных.
 */
std::vector<std::vector<std::string>> readCsvRows(const std::string& text);

/**
 * @brief Читает строку заголовка.
 *
 * @param text исходный текст CSV.
 * @return список названий столбцов; если текст пуст — пустой вектор.
 */
std::vector<std::string> readCsvHeader(const std::string& text);

/**
 * @brief Записывает CSV-файл с заголовком и строками данных.
 *
 * @param path путь файла.
 * @param header названия столбцов.
 * @param rows строки данных.
 * @throw std::runtime_error если файл не удалось открыть для записи.
 */
void writeCsvFile(const std::string& path,
                  const std::vector<std::string>& header,
                  const std::vector<std::vector<std::string>>& rows);

}  // namespace xrd

#endif  // XRD_CSV_HPP
