/**
 * @file cif.cpp
 * @brief Разбор CIF и сборка структуры кристалла.
 *
 * Парсер реализован по правилам CIF1/CIF2: одиночные теги, петли,
 * значения в кавычках (одинарных и двойных), многострочные значения
 * (; … ;) и комментарии с #. Числа с погрешностью в скобках
 * («4.7606(5)») читаются без суффикса — так же, как в эталонном
 * Python-конвейере.
 *
 * Если в файле нет операций симметрии, они берутся из таблицы
 * International Tables по номеру группы; в этом случае в список
 * предупреждений добавляется соответствующая запись.
 */

#include "xrd/args.hpp"
#include "xrd/cif.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>

#include "xrd/crystal.hpp"

namespace xrd {

namespace {

/// Убирает пробелы по краям.
std::string trim(const std::string& text) {
    std::size_t begin = 0;
    std::size_t end = text.size();
    while (begin < end && std::isspace(static_cast<unsigned char>(text[begin]))) ++begin;
    while (end > begin && std::isspace(static_cast<unsigned char>(text[end - 1]))) --end;
    return text.substr(begin, end - begin);
}

/// Приводит строку к нижнему регистру.
std::string lower(const std::string& text) {
    std::string out = text;
    for (char& ch : out) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    return out;
}

/// Начинается ли строка с префикса (без учёта регистра).
bool startsWithIgnoreCase(const std::string& text, const std::string& prefix) {
    if (text.size() < prefix.size()) return false;
    return lower(text.substr(0, prefix.size())) == lower(prefix);
}

/// Разбивает строку CIF на токены с учётом кавычек.
std::vector<std::string> tokenizeLine(const std::string& line) {
    std::vector<std::string> tokens;
    std::size_t index = 0;
    const std::size_t length = line.size();
    while (index < length) {
        const char ch = line[index];
        if (ch == ' ' || ch == '\t') {
            ++index;
            continue;
        }
        if (ch == '\'' || ch == '"') {
            const char quote = ch;
            ++index;
            const std::size_t start = index;
            while (index < length) {
                if (line[index] == quote &&
                    (index + 1 >= length || line[index + 1] != quote)) {
                    break;
                }
                ++index;
            }
            tokens.push_back(line.substr(start, index - start));
            if (index < length) ++index;
            continue;
        }
        const std::size_t start = index;
        while (index < length && line[index] != ' ' && line[index] != '\t') ++index;
        tokens.push_back(line.substr(start, index - start));
    }
    return tokens;
}

/// Первый токен строки (без кавычек).
std::string firstToken(const std::string& line) {
    const std::vector<std::string> tokens = tokenizeLine(line);
    return tokens.empty() ? std::string() : tokens.front();
}

/// Читает число из значения CIF.
/// Учитывает погрешность в скобках и «неопределённые» значения
/// (?, ., NA, N/A, NONE, NULL).
bool toDouble(const std::string& text, double& out) {
    std::string value = trim(text);
    if (value.size() >= 2) {
        const char first = value.front();
        const char last = value.back();
        if ((first == '\'' && last == '\'') || (first == '"' && last == '"')) {
            value = value.substr(1, value.size() - 2);
        }
    }
    if (value.empty()) return false;
    const std::string upper = lower(value);
    if (upper == "?" || upper == "." || upper == "na" || upper == "n/a" ||
        upper == "none" || upper == "null") {
        return false;
    }
    const std::size_t open = value.find('(');
    if (open != std::string::npos) {
        const std::size_t close = value.find(')', open);
        if (close != std::string::npos) value = value.substr(0, open);
    }
    try {
        std::size_t used = 0;
        const double parsed = std::stod(value, &used);
        if (used == 0) return false;
        out = parsed;
        return true;
    } catch (...) {
        return false;
    }
}

/// Разбирает одну часть операции симметрии («-x+1/2»).
void parseComponent(const std::string& part, int row, SymOp& op) {
    std::size_t index = 0;
    const std::size_t length = part.size();
    while (index < length) {
        if (part[index] == ' ' || part[index] == '\t') {
            ++index;
            continue;
        }
        // Знак относится к следующему слагаемому.
        double sign = 1.0;
        if (part[index] == '+' || part[index] == '-') {
            if (part[index] == '-') sign = -1.0;
            ++index;
            while (index < length && (part[index] == ' ' || part[index] == '\t')) ++index;
            if (index >= length) break;
        }
        const std::size_t digits_start = index;
        while (index < length && std::isdigit(static_cast<unsigned char>(part[index]))) ++index;
        const bool has_number = index > digits_start;
        double number = 0.0;
        if (has_number) number = std::stod(part.substr(digits_start, index - digits_start));
        // дробь вида 1/2 — перенос
        if (has_number && index < length && part[index] == '/') {
            ++index;
            const std::size_t denom_start = index;
            while (index < length && std::isdigit(static_cast<unsigned char>(part[index]))) ++index;
            if (index > denom_start) {
                const double denom = std::stod(part.substr(denom_start, index - denom_start));
                if (denom != 0.0) op.trans[row] += sign * number / denom;
            }
            continue;
        }
        // десятичная дробь — перенос
        if (has_number && index < length && part[index] == '.') {
            ++index;
            while (index < length && std::isdigit(static_cast<unsigned char>(part[index]))) ++index;
            try {
                op.trans[row] += sign * std::stod(part.substr(digits_start, index - digits_start));
            } catch (...) {
                // значение не разобрано — пропускается
            }
            continue;
        }
        // переменная (возможно, с числовым множителем: «2x»)
        if (index < length && (part[index] == 'x' || part[index] == 'y' || part[index] == 'z')) {
            op.rot[row * 3 + (part[index] - 'x')] += sign * (has_number ? number : 1.0);
            ++index;
            continue;
        }
        if (has_number) {
            op.trans[row] += sign * number;
            continue;
        }
        ++index;
    }
}

/// Разделяет текст на строки: CRLF, LF и одиночный CR — один перевод строки.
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

/// Задано ли в блоке значение «неизвестно» («?», «.», «NA», «N/A», «NONE»).
bool isUnknownValue(const std::string& text) {
    const std::string upper = lower(trim(text));
    if (upper.empty()) return true;
    return upper == "?" || upper == "." || upper == "na" || upper == "n/a" ||
           upper == "none" || upper == "null";
}

/// Отбрасывает указание выбора начала координат в фигурных скобках.
///
/// В файлах COD символ записан как «F d -3 m {origin @ centre (-3m)}»: часть
/// в скобках относится к выбору начала, а не к символу группы.
std::string cutOriginChoice(const std::string& symbol) {
    const std::size_t brace = symbol.find('{');
    if (brace == std::string::npos) return trim(symbol);
    return trim(symbol.substr(0, brace));
}

/// Название кристаллической системы по тегу «_symmetry_cell_setting».
///
/// Используется, когда номер пространственной группы определить не удалось:
/// в файле код часто явно указывает систему («cubic», «Hexagonal» …).
std::string cellSettingName(const std::string& text) {
    const std::string value = lower(trim(text));
    if (value == "cubic") return "cubic";
    if (value == "hexagonal") return "hexagonal";
    if (value == "trigonal") return "trigonal";
    if (value == "tetragonal") return "tetragonal";
    if (value == "orthorhombic") return "orthorhombic";
    if (value == "monoclinic") return "monoclinic";
    if (value == "triclinic") return "triclinic";
    return std::string();
}

/// Есть ли в блоке параметры ячейки (одиночные теги или петля по фазам).
bool hasCellParameters(const CifBlock& block) {
    static const char* const kCellTags[] = {"_cell_length_a", "_cell_length_b",
                                             "_cell_length_c"};
    for (const char* tag : kCellTags) {
        if (!block.get({tag}).empty()) return true;
    }
    for (const CifBlock::Loop& loop : block.loops) {
        for (const char* tag : kCellTags) {
            if (std::find(loop.tags.begin(), loop.tags.end(), tag) != loop.tags.end()) {
                return true;
            }
        }
    }
    return false;
}

/// Химический символ из метки атома («FeT» → «Fe», «Cu1» → «Cu»).
std::string elementFromLabel(const std::string& label) {
    std::size_t index = 0;
    const std::string trimmed = trim(label);
    if (trimmed.empty()) return trimmed;
    if (std::isupper(static_cast<unsigned char>(trimmed[0]))) {
        index = 1;
        if (index < trimmed.size() && std::islower(static_cast<unsigned char>(trimmed[index]))) ++index;
        return trimmed.substr(0, index);
    }
    return trimmed;
}

}  // namespace

// --- блок данных ------------------------------------------------------------

bool CifBlock::has(const std::string& tag) const {
    for (const auto& item : items) {
        if (item.first == tag) return true;
    }
    return false;
}

std::string CifBlock::get(const std::vector<std::string>& names, std::string* found) const {
    for (const std::string& name : names) {
        for (const auto& item : items) {
            if (item.first == name) {
                if (found != nullptr) *found = name;
                return item.second;
            }
        }
    }
    return std::string();
}

const CifBlock::Loop* CifBlock::loopWith(const std::vector<std::string>& names) const {
    for (const Loop& loop : loops) {
        for (const std::string& name : names) {
            if (std::find(loop.tags.begin(), loop.tags.end(), name) != loop.tags.end()) {
                return &loop;
            }
        }
    }
    return nullptr;
}

std::string CifBlock::getOrLoop(const std::vector<std::string>& names,
                                   std::string* found) const {
    // Сначала одиночный тег: он приоритетнее петли.
    std::string name;
    const std::string value = get(names, &name);
    if (!value.empty()) {
        if (found != nullptr) *found = name;
        return value;
    }
    // Затем петля: первый столбец с подходящим тегом, первая строка (первая
    // фаза). Формат FullProf: параметры ячейки по фазам в одной петле.
    for (const std::string& candidate : names) {
        for (const Loop& loop : loops) {
            const auto it = std::find(loop.tags.begin(), loop.tags.end(), candidate);
            if (it == loop.tags.end()) continue;
            const std::size_t index = static_cast<std::size_t>(it - loop.tags.begin());
            if (loop.rows.empty()) continue;
            const std::vector<std::string>& row = loop.rows.front();
            if (index >= row.size()) continue;
            const std::string text = trim(row[index]);
            if (text.empty()) continue;
            if (found != nullptr) *found = candidate;
            return text;
        }
    }
    return std::string();
}

std::vector<std::string> CifBlock::column(const std::vector<std::string>& names) const {
    for (const Loop& loop : loops) {
        for (const std::string& name : names) {
            const auto it = std::find(loop.tags.begin(), loop.tags.end(), name);
            if (it == loop.tags.end()) continue;
            const std::size_t index = static_cast<std::size_t>(it - loop.tags.begin());
            std::vector<std::string> values;
            for (const auto& row : loop.rows) {
                values.push_back(index < row.size() ? row[index] : std::string());
            }
            return values;
        }
    }
    return std::vector<std::string>();
}

// --- разбор -----------------------------------------------------------------

std::vector<CifBlock> parseCifBlocks(const std::string& text) {
    const std::vector<std::string> lines = splitLines(text);
    std::vector<CifBlock> blocks;
    std::size_t index = 0;
    while (index < lines.size()) {
        CifBlock block;
        bool content = false;   // в блоке есть теги или петли
        while (index < lines.size()) {
            const std::string raw = trim(lines[index]);
            ++index;
            if (raw.empty() || raw[0] == '#') continue;
            if (startsWithIgnoreCase(raw, "data_")) {
                // Новый блок данных: текущий закончен. Строка читается ещё
                // раз — она начнёт следующий блок.
                if (content) {
                    --index;
                    break;
                }
                block.name = trim(raw.substr(5));
                continue;
            }
            content = true;
            if (lower(raw) == "loop_") {
                std::vector<std::string> tags;
                while (index < lines.size()) {
                    const std::string candidate = trim(lines[index]);
                    if (!candidate.empty() && candidate[0] == '_') {
                        tags.push_back(firstToken(candidate));
                        ++index;
                    } else {
                        break;
                    }
                }
                CifBlock::Loop loop;
                loop.tags = tags;
                std::vector<std::string> current;
                while (index < lines.size()) {
                    const std::string stripped = trim(lines[index]);
                    ++index;
                    if (stripped.empty()) continue;
                    if (stripped[0] == '#') continue;
                    if (stripped[0] == '_' || lower(stripped) == "loop_" ||
                        startsWithIgnoreCase(stripped, "data_")) {
                        --index;
                        break;
                    }
                    if (stripped[0] == ';') {
                        // многострочное значение — пропускаем до закрывающей «;»
                        while (index < lines.size()) {
                            const std::string text_line = lines[index];
                            ++index;
                            if (trim(text_line) == ";") break;
                        }
                        continue;
                    }
                    const std::vector<std::string> tokens = tokenizeLine(stripped);
                    for (const std::string& token : tokens) current.push_back(token);
                    if (!tags.empty() && current.size() >= tags.size()) {
                        loop.rows.push_back(current);
                        current.clear();
                    }
                }
                if (!current.empty() && !tags.empty()) loop.rows.push_back(current);
                if (!tags.empty()) block.loops.push_back(loop);
                continue;
            }
            if (raw[0] != '_') continue;
            const std::vector<std::string> tokens = tokenizeLine(raw);
            if (tokens.empty()) continue;
            std::string tag = tokens.front();
            std::string value;
            for (std::size_t i = 1; i < tokens.size(); ++i) {
                if (!value.empty()) value += " ";
                value += tokens[i];
            }
            if (value.empty() && index < lines.size()) {
                const std::string next = trim(lines[index]);
                if (!next.empty() && next[0] != '_' && lower(next) != "loop_" &&
                    !startsWithIgnoreCase(next, "data_")) {
                    ++index;
                    if (next[0] == ';') {
                        std::string text_block;
                        while (index < lines.size()) {
                            const std::string text_line = lines[index];
                            ++index;
                            if (trim(text_line) == ";") break;
                            text_block += text_line;
                            text_block += "\n";
                        }
                        value = trim(text_block);
                    } else {
                        value = next;
                        if (value.size() >= 2) {
                            const char first = value.front();
                            const char last = value.back();
                            if ((first == '\'' && last == '\'') ||
                                (first == '"' && last == '"')) {
                                value = value.substr(1, value.size() - 2);
                            }
                        }
                    }
                }
            }
            bool replaced = false;
            for (auto& item : block.items) {
                if (item.first == tag) {
                    item.second = value;
                    replaced = true;
                    break;
                }
            }
            if (!replaced) block.items.emplace_back(tag, value);
        }
        if (content || !block.name.empty()) blocks.push_back(block);
    }
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        blocks[i].phase_index = i;
        blocks[i].phase_count = blocks.size();
    }
    return blocks;
}

CifBlock parseCif(const std::string& text) {
    const std::vector<CifBlock> blocks = parseCifBlocks(text);
    if (blocks.empty()) return CifBlock();
    // Первая фаза: блок с параметрами ячейки. В файлах FullProf их несколько
    // (основная фаза и добавки), и структура нужна от первой.
    for (const CifBlock& block : blocks) {
        if (hasCellParameters(block)) return block;
    }
    return blocks.front();
}

bool readCif(const std::string& path, CifBlock& block, std::string& error) {
    std::ifstream stream{xrd::existingPath(path)};
    if (!stream) {
        error = "не удалось открыть файл: " + path;
        return false;
    }
    std::ostringstream buffer;
    buffer << stream.rdbuf();
    block = parseCif(buffer.str());
    if (block.items.empty() && block.loops.empty()) {
        error = "в файле не найдено ни одного тега CIF: " + path;
        return false;
    }
    return true;
}

// --- операции симметрии -----------------------------------------------------

bool parseSymOp(const std::string& text, SymOp& op) {
    std::string cleaned = text;
    cleaned.erase(std::remove(cleaned.begin(), cleaned.end(), '\''), cleaned.end());
    cleaned.erase(std::remove(cleaned.begin(), cleaned.end(), '"'), cleaned.end());
    std::vector<std::string> parts;
    std::string current;
    for (const char ch : cleaned) {
        if (ch == ',') {
            parts.push_back(current);
            current.clear();
        } else {
            current.push_back(ch);
        }
    }
    parts.push_back(current);
    if (parts.size() != 3) return false;
    op = SymOp();
    // матрица поворота заполняется с нуля (единичная — только тождественная операция)
    for (int i = 0; i < 9; ++i) op.rot[i] = 0;
    for (int row = 0; row < 3; ++row) parseComponent(parts[static_cast<std::size_t>(row)], row, op);
    return true;
}

// --- структура ---------------------------------------------------------------

CifStructure structureFromCif(const CifBlock& block, const std::string& source) {
    CifStructure structure;
    structure.source = source;
    // Значения берутся из одиночного тега, а если его нет — из первой
    // строки петли (формат FullProf: параметры по фазам в loop_).
    structure.name = block.getOrLoop({"_chemical_name_mineral", "_chemical_name_systematic",
                                       "_chemical_name_common"});
    if (isUnknownValue(structure.name)) structure.name.clear();
    if (structure.name.empty()) structure.name = block.name;
    structure.formula = block.getOrLoop({"_chemical_formula_sum",
                                          "_chemical_formula_structural",
                                          "_chemical_formula_moiety"});
    if (isUnknownValue(structure.formula)) structure.formula.clear();
    structure.space_group_symbol = block.getOrLoop({"_symmetry_space_group_name_H-M",
                                                      "_space_group_name_H-M_alt",
                                                      "_symmetry_space_group_name_Hall",
                                                      "_space_group_name_Hall"});
    if (isUnknownValue(structure.space_group_symbol)) structure.space_group_symbol.clear();
    // Указание выбора начала координат («{origin @ centre (-3m)}») — не часть
    // символа группы.
    structure.space_group_symbol = cutOriginChoice(structure.space_group_symbol);

    double number = 0.0;
    if (toDouble(block.getOrLoop({"_symmetry_Int_Tables_number", "_space_group_IT_number"}),
                 number) && number > 0.0) {
        structure.space_group_number = static_cast<int>(number);
        structure.has_space_group_number = true;
    }
    if (!structure.has_space_group_number) {
        // В некоторых файлах номер группы записан прямо в поле символа
        // (например, «63» для Cmcm — ромбическая установка W-гексаферрита).
        double numeric = 0.0;
        if (toDouble(structure.space_group_symbol, numeric) && numeric >= 1.0 &&
            numeric <= 230.0 && std::fabs(numeric - std::floor(numeric + 0.5)) < 1e-9) {
            structure.space_group_number = static_cast<int>(std::floor(numeric + 0.5));
            structure.has_space_group_number = true;
            structure.notes.push_back(
                "номер пространственной группы взят из поля символа: " +
                structure.space_group_symbol);
        }
    }
    double z_value = 0.0;
    if (toDouble(block.getOrLoop({"_cell_formula_units_Z"}), z_value) && z_value > 0.0) {
        structure.z = static_cast<int>(z_value);
        structure.has_z = true;
    }
    double density = 0.0;
    if (toDouble(block.getOrLoop({"_cell_density", "_exptl_crystal_density_density"}),
                 density)) {
        structure.density = density;
        structure.has_density = true;
    }

    Cell cell;
    toDouble(block.getOrLoop({"_cell_length_a"}), cell.a);
    toDouble(block.getOrLoop({"_cell_length_b"}), cell.b);
    toDouble(block.getOrLoop({"_cell_length_c"}), cell.c);
    toDouble(block.getOrLoop({"_cell_angle_alpha"}), cell.alpha);
    toDouble(block.getOrLoop({"_cell_angle_beta"}), cell.beta);
    toDouble(block.getOrLoop({"_cell_angle_gamma"}), cell.gamma);
    if (cell.b <= 0.0) cell.b = cell.a;
    if (cell.c <= 0.0) cell.c = cell.a;
    if (cell.alpha <= 0.0) cell.alpha = 90.0;
    if (cell.beta <= 0.0) cell.beta = 90.0;
    if (cell.gamma <= 0.0) cell.gamma = 90.0;
    structure.cell = cell;

    // пространственная группа: номер из файла, иначе — по символу
    int setting = 0;
    if (!structure.has_space_group_number) {
        int found_number = 0;
        int found_setting = 0;
        if (spaceGroupNumberFromSymbol(structure.space_group_symbol, found_number,
                                      found_setting)) {
            structure.space_group_number = found_number;
            structure.has_space_group_number = true;
            setting = found_setting;
            structure.notes.push_back(
                "номер пространственной группы определён по символу «" +
                structure.space_group_symbol + "»");
        } else {
            // Встречаются файлы, где в поле H-M записан номер группы
            // (например «63» вместо «Cmcm»). Это не ошибка файла, а
            // нестандартная запись: без разбора система считалась бы
            // триклинной, и набор уточняемых параметров решётки был бы
            // неверным (шесть вместо трёх).
            double numeric = 0.0;
            if (toDouble(structure.space_group_symbol, numeric) && numeric > 0.0 &&
                numeric < 231.0 && numeric == std::floor(numeric)) {
                structure.space_group_number = static_cast<int>(numeric);
                structure.has_space_group_number = true;
                structure.notes.push_back(
                    "в поле названия группы записан номер (" +
                    structure.space_group_symbol +
                    ") — он использован как номер пространственной группы");
            }
        }
    }
    if (!structure.has_space_group_number) {
        // Магнитная структура: обычная группа указана как родительская.
        const std::string parent =
            cutOriginChoice(block.getOrLoop({"_parent_space_group.name_H-M"}));
        int found_number = 0;
        int found_setting = 0;
        if (!parent.empty() && spaceGroupNumberFromSymbol(parent, found_number,
                                                         found_setting)) {
            structure.space_group_number = found_number;
            structure.has_space_group_number = true;
            setting = found_setting;
            structure.notes.push_back(
                "номер пространственной группы взят из родительской группы "
                "магнитной структуры «" + parent + "»");
        }
    }

    // Система определяется по номеру группы, по явному тегу файла
    // («_symmetry_cell_setting») либо по геометрии ячейки, если группа не
    // указана (например, магнитный CIF в P1). Иначе фаза считалась бы
    // триклинной, и набор уточняемых параметров решётки был бы неверным.
    const std::string setting_name =
        cellSettingName(block.getOrLoop({"_symmetry_cell_setting",
                                          "_space_group_crystal_system"}));
    std::string system = structure.has_space_group_number
                             ? crystalSystemNameByNumber(structure.space_group_number)
                             : (setting_name.empty() ? std::string("triclinic")
                                                    : setting_name);
    if (!structure.has_space_group_number && setting_name.empty()) {
        const CrystalSystem by_cell = crystalSystemFromCell(cell);
        if (by_cell != CrystalSystem::Triclinic) {
            system = crystalSystemName(by_cell);
            structure.notes.push_back(
                "пространственная группа в файле не указана; система определена "
                "по геометрии ячейки (" + system + ")");
        }
    }
    if (system.empty()) system = "triclinic";
    CrystalSystem geometry = crystalSystemFor(system, cell);
    if (system == "trigonal" && geometry == CrystalSystem::Rhombohedral) {
        system = "rhombohedral";
    }
    structure.system = system;
    structure.geometry = geometry;

    // Для гексагональной и ромбоэдрической установки b = a по определению:
    // в файлах COD значение b иногда отличается от a, а расчёт (метрический
    // тензор) использует только a. Без этого в свойствах фазы печатались
    // несовпадающие a и b, и ячейка выглядела несогласованной.
    if (geometry == CrystalSystem::Hexagonal ||
        geometry == CrystalSystem::Rhombohedral) {
        cell.b = cell.a;
        structure.cell = cell;
    }

    // атомы
    const std::vector<std::string> labels = block.column({"_atom_site_label"});
    const std::vector<std::string> types = block.column({"_atom_site_type_symbol"});
    const std::vector<std::string> fx = block.column({"_atom_site_fract_x"});
    const std::vector<std::string> fy = block.column({"_atom_site_fract_y"});
    const std::vector<std::string> fz = block.column({"_atom_site_fract_z"});
    const std::vector<std::string> occupancies = block.column({"_atom_site_occupancy"});
    const std::vector<std::string> b_values = block.column({"_atom_site_B_iso_or_equiv"});
    const std::vector<std::string> u_values = block.column({"_atom_site_U_iso_or_equiv"});
    for (std::size_t i = 0; i < fx.size(); ++i) {
        CifAtom atom;
        atom.label = i < labels.size() ? labels[i] : std::string();
        const std::string type = i < types.size() ? types[i] : std::string();
        atom.element = elementFromLabel(type.empty() ? atom.label : type);
        if (atom.label.empty()) atom.label = atom.element;
        if (!toDouble(fx[i], atom.fx)) continue;
        if (!toDouble(fy[i], atom.fy)) continue;
        if (!toDouble(fz[i], atom.fz)) continue;
        if (i < occupancies.size()) {
            double value = 0.0;
            if (toDouble(occupancies[i], value)) atom.occupancy = value;
        }
        double b_value = 0.0;
        bool has_b = false;
        if (i < b_values.size() && toDouble(b_values[i], b_value)) has_b = true;
        if (!has_b && i < u_values.size()) {
            double u_value = 0.0;
            if (toDouble(u_values[i], u_value)) {
                b_value = u_value * 8.0 / (3.14159265358979323846 * 3.14159265358979323846);
                has_b = true;
            }
        }
        atom.has_b_iso = has_b;
        atom.b_iso = b_value;
        structure.atoms.push_back(atom);
    }
    if (structure.atoms.empty()) {
        structure.notes.push_back("в файле не найдено ни одного атома (_atom_site_fract_*)");
    }

    // операции симметрии
    const std::vector<std::string> op_tags = {"_symmetry_equiv_pos_as_xyz",
                                              "_space_group_symop_operation_xyz"};
    const CifBlock::Loop* loop = block.loopWith(op_tags);
    if (loop != nullptr) {
        std::size_t column_index = 0;
        for (const std::string& tag : op_tags) {
            const auto it = std::find(loop->tags.begin(), loop->tags.end(), tag);
            if (it != loop->tags.end()) {
                column_index = static_cast<std::size_t>(it - loop->tags.begin());
                break;
            }
        }
        for (const auto& row : loop->rows) {
            if (column_index >= row.size()) continue;
            const std::string text = trim(row[column_index]);
            if (text.empty()) continue;
            SymOp op;
            if (parseSymOp(text, op)) structure.symops.push_back(op);
        }
    }
    if (structure.symops.empty() && structure.has_space_group_number) {
        structure.symops = operationsFor(structure.space_group_number, setting);
        if (!structure.symops.empty()) {
            structure.notes.push_back(
                "операции симметрии взяты из таблицы International Tables (группа " +
                std::to_string(structure.space_group_number) + ")");
        }
    }
    if (structure.symops.empty()) {
        structure.symops.push_back(SymOp());
        structure.notes.push_back(
            "операции симметрии не заданы: структура обработана без расширения "
            "асимметричной единицы");
    }
    if (block.phase_count > 1) {
        structure.notes.push_back(
            "в файле " + std::to_string(block.phase_count) +
            " блоков данных (фазы): взята первая фаза «" + block.name + "»");
    }
    return structure;
}

}  // namespace xrd
