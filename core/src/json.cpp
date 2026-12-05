/**
 * @file json.cpp
 * @brief Реализация JSON-парсера и сериализатора.
 */

#include "xrd/json.hpp"

#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>

namespace xrd {
namespace {

/// Предельная глубина вложенности при разборе.
constexpr int kMaxDepth = 200;

/// Предел точности вещественного числа, при котором обратное чтение точно.
constexpr int kMaxPrecision = 17;

/// Статический null для обращений за пределами контейнера.
const Json& staticNull() {
    static const Json kNull;
    return kNull;
}

/// Пустой список элементов для значений не-массивов.
const std::vector<Json>& emptyItems() {
    static const std::vector<Json> kEmpty;
    return kEmpty;
}

/// Пустой список ключей для значений не-объектов.
const std::vector<std::string>& emptyKeys() {
    static const std::vector<std::string> kEmpty;
    return kEmpty;
}

/// Печатает вещественное число с минимальной точностью.
/**
 * Целое значение в разумном диапазоне печатается без дробной части и без
 * экспоненты; иначе подбирается кратчайшая запись, которая читается обратно
 * в то же самое число.
 */
std::string formatDouble(double value) {
    if (!std::isfinite(value)) {
        return "null";
    }
    if (value == std::floor(value) && std::fabs(value) < 1e15) {
        return std::to_string(static_cast<long long>(value));
    }
    char buffer[64];
    for (int precision = 15; precision <= kMaxPrecision; ++precision) {
        std::snprintf(buffer, sizeof(buffer), "%.*g", precision, value);
        if (std::strtod(buffer, nullptr) == value) {
            break;
        }
    }
    return std::string(buffer);
}

/// Добавляет символ в строку с экранированием по правилам JSON.
void escapeInto(std::string& out, const std::string& text) {
    out += '"';
    for (unsigned char c : text) {
        switch (c) {
        case '"':
            out += "\\\"";
            break;
        case '\\':
            out += "\\\\";
            break;
        case '\b':
            out += "\\b";
            break;
        case '\f':
            out += "\\f";
            break;
        case '\n':
            out += "\\n";
            break;
        case '\r':
            out += "\\r";
            break;
        case '\t':
            out += "\\t";
            break;
        default:
            if (c < 0x20) {
                char buffer[8];
                std::snprintf(buffer, sizeof(buffer), "\\u%04x", static_cast<unsigned int>(c));
                out += buffer;
            } else {
                out += static_cast<char>(c);
            }
            break;
        }
    }
    out += '"';
}

/// Кодирует кодовую точку Unicode в UTF-8 и дописывает её в строку.
void appendUtf8(std::string& out, unsigned int codePoint) {
    if (codePoint <= 0x7Fu) {
        out += static_cast<char>(codePoint);
    } else if (codePoint <= 0x7FFu) {
        out += static_cast<char>(0xC0u | (codePoint >> 6));
        out += static_cast<char>(0x80u | (codePoint & 0x3Fu));
    } else if (codePoint <= 0xFFFFu) {
        out += static_cast<char>(0xE0u | (codePoint >> 12));
        out += static_cast<char>(0x80u | ((codePoint >> 6) & 0x3Fu));
        out += static_cast<char>(0x80u | (codePoint & 0x3Fu));
    } else {
        out += static_cast<char>(0xF0u | (codePoint >> 18));
        out += static_cast<char>(0x80u | ((codePoint >> 12) & 0x3Fu));
        out += static_cast<char>(0x80u | ((codePoint >> 6) & 0x3Fu));
        out += static_cast<char>(0x80u | (codePoint & 0x3Fu));
    }
}

/// Добавляет перевод строки и отступ перед элементом контейнера.
void newlineInto(std::string& out, int indent, int level) {
    if (indent <= 0) {
        return;
    }
    out += '\n';
    out.append(static_cast<std::size_t>(indent) * static_cast<std::size_t>(level), ' ');
}

/**
 * @brief Рекурсивный нисходящий разборщик JSON-текста.
 */
class Parser {
public:
    explicit Parser(const std::string& text) : m_text(text) {}

    /// Разбирает текст целиком.
    bool parse(Json& out) {
        skipWhitespace();
        if (atEnd()) {
            return fail("пустой ввод");
        }
        if (!parseValue(out, 0)) {
            return false;
        }
        skipWhitespace();
        if (!atEnd()) {
            return fail("после значения идёт мусор");
        }
        return true;
    }

    /// Текст последней ошибки.
    const std::string& error() const { return m_error; }

private:
    /// Проверяет достижение конца текста.
    bool atEnd() const { return m_pos >= m_text.size(); }

    /// Текущий символ (или '\0' в конце текста).
    char peek() const { return m_pos < m_text.size() ? m_text[m_pos] : '\0'; }

    /// Пропускает пробельные символы.
    void skipWhitespace() {
        while (m_pos < m_text.size()) {
            const char c = m_text[m_pos];
            if (c == ' ' || c == '\t' || c == '\n' || c == '\r') {
                ++m_pos;
            } else {
                break;
            }
        }
    }

    /// Формирует сообщение об ошибке с указанием позиции.
    bool fail(const std::string& message) {
        if (m_error.empty()) {
            m_error = "Ошибка разбора JSON: " + message +
                      " (позиция " + std::to_string(m_pos) + ")";
        }
        return false;
    }

    /// Разбирает одно значение.
    bool parseValue(Json& out, int depth) {
        if (depth > kMaxDepth) {
            return fail("слишком глубокая вложенность");
        }
        skipWhitespace();
        if (atEnd()) {
            return fail("неожиданный конец ввода");
        }
        const char c = peek();
        switch (c) {
        case '{':
            return parseObject(out, depth);
        case '[':
            return parseArray(out, depth);
        case '"': {
            std::string text;
            if (!parseString(text)) {
                return false;
            }
            out = Json::string(std::move(text));
            return true;
        }
        case 't':
            return parseLiteral("true", Json::boolean(true), out);
        case 'f':
            return parseLiteral("false", Json::boolean(false), out);
        case 'n':
            return parseLiteral("null", Json::null(), out);
        default:
            if (c == '-' || (c >= '0' && c <= '9')) {
                return parseNumber(out);
            }
            return fail(std::string("недопустимый символ '") + c + "'");
        }
    }

    /// Разбирает ключевое слово (true/false/null).
    bool parseLiteral(const char* literal, Json value, Json& out) {
        const std::size_t length = std::string(literal).size();
        if (m_text.compare(m_pos, length, literal) != 0) {
            return fail(std::string("ожидалось '") + literal + "'");
        }
        m_pos += length;
        out = std::move(value);
        return true;
    }

    /// Разбирает объект.
    bool parseObject(Json& out, int depth) {
        ++m_pos;  // пропускаем '{'
        Json result = Json::object();
        skipWhitespace();
        if (peek() == '}') {
            ++m_pos;
            out = std::move(result);
            return true;
        }
        while (true) {
            skipWhitespace();
            if (peek() != '"') {
                return fail("ожидалась строка-ключ");
            }
            std::string key;
            if (!parseString(key)) {
                return false;
            }
            skipWhitespace();
            if (peek() != ':') {
                return fail("ожидалось ':' после ключа");
            }
            ++m_pos;
            Json value;
            if (!parseValue(value, depth + 1)) {
                return false;
            }
            result.set(key, std::move(value));
            skipWhitespace();
            const char c = peek();
            if (c == ',') {
                ++m_pos;
                continue;
            }
            if (c == '}') {
                ++m_pos;
                out = std::move(result);
                return true;
            }
            return fail("ожидалось ',' или '}'");
        }
    }

    /// Разбирает массив.
    bool parseArray(Json& out, int depth) {
        ++m_pos;  // пропускаем '['
        Json result = Json::array();
        skipWhitespace();
        if (peek() == ']') {
            ++m_pos;
            out = std::move(result);
            return true;
        }
        while (true) {
            Json value;
            if (!parseValue(value, depth + 1)) {
                return false;
            }
            result.push(std::move(value));
            skipWhitespace();
            const char c = peek();
            if (c == ',') {
                ++m_pos;
                continue;
            }
            if (c == ']') {
                ++m_pos;
                out = std::move(result);
                return true;
            }
            return fail("ожидалось ',' или ']'");
        }
    }

    /// Разбирает строку вместе с escape-последовательностями.
    bool parseString(std::string& out) {
        ++m_pos;  // пропускаем открывающую кавычку
        std::string result;
        while (true) {
            if (atEnd()) {
                return fail("незакрытая строка");
            }
            const char c = m_text[m_pos];
            if (c == '"') {
                ++m_pos;
                out = std::move(result);
                return true;
            }
            if (c == '\\') {
                ++m_pos;
                if (!parseEscape(result)) {
                    return false;
                }
                continue;
            }
            if (static_cast<unsigned char>(c) < 0x20) {
                return fail("недопустимый управляющий символ в строке");
            }
            result += c;
            ++m_pos;
        }
    }

    /// Разбирает одну escape-последовательность (после обратного слэша).
    bool parseEscape(std::string& out) {
        if (atEnd()) {
            return fail("незакрытая escape-последовательность");
        }
        const char c = m_text[m_pos++];
        switch (c) {
        case '"':
            out += '"';
            return true;
        case '\\':
            out += '\\';
            return true;
        case '/':
            out += '/';
            return true;
        case 'b':
            out += '\b';
            return true;
        case 'f':
            out += '\f';
            return true;
        case 'n':
            out += '\n';
            return true;
        case 'r':
            out += '\r';
            return true;
        case 't':
            out += '\t';
            return true;
        case 'u':
            return parseUnicodeEscape(out);
        default:
            return fail(std::string("неизвестная escape-последовательность '\\") + c + "'");
        }
    }

    /// Читает шестнадцатеричные цифры кода Unicode.
    bool parseHex4(unsigned int& value) {
        if (m_pos + 4 > m_text.size()) {
            return fail("некорректная escape-последовательность \\u");
        }
        value = 0;
        for (int i = 0; i < 4; ++i) {
            const char c = m_text[m_pos + static_cast<std::size_t>(i)];
            unsigned int digit = 0;
            if (c >= '0' && c <= '9') {
                digit = static_cast<unsigned int>(c - '0');
            } else if (c >= 'a' && c <= 'f') {
                digit = static_cast<unsigned int>(c - 'a' + 10);
            } else if (c >= 'A' && c <= 'F') {
                digit = static_cast<unsigned int>(c - 'A' + 10);
            } else {
                return fail("некорректная escape-последовательность \\u");
            }
            value = (value << 4) | digit;
        }
        m_pos += 4;
        return true;
    }

    /// Разбирает escape-последовательность \uXXXX с учётом пар-суррогатов.
    bool parseUnicodeEscape(std::string& out) {
        unsigned int codePoint = 0;
        if (!parseHex4(codePoint)) {
            return false;
        }
        if (codePoint >= 0xD800u && codePoint <= 0xDBFFu) {
            if (m_pos + 2 > m_text.size() || m_text[m_pos] != '\\' || m_text[m_pos + 1] != 'u') {
                return fail("ожидалась вторая половина суррогатной пары");
            }
            m_pos += 2;
            unsigned int low = 0;
            if (!parseHex4(low)) {
                return false;
            }
            if (low < 0xDC00u || low > 0xDFFFu) {
                return fail("некорректная вторая половина суррогатной пары");
            }
            codePoint = 0x10000u + ((codePoint - 0xD800u) << 10) + (low - 0xDC00u);
        } else if (codePoint >= 0xDC00u && codePoint <= 0xDFFFu) {
            return fail("неожиданная вторая половина суррогатной пары");
        }
        appendUtf8(out, codePoint);
        return true;
    }

    /// Разбирает число (целое, вещественное или с экспонентой).
    bool parseNumber(Json& out) {
        const std::size_t start = m_pos;
        if (peek() == '-') {
            ++m_pos;
        }
        if (atEnd() || peek() < '0' || peek() > '9') {
            return fail("ожидалась цифра в числе");
        }
        if (peek() == '0') {
            ++m_pos;
            if (!atEnd() && peek() >= '0' && peek() <= '9') {
                return fail("ведущие нули в числе не допускаются");
            }
        } else {
            while (!atEnd() && peek() >= '0' && peek() <= '9') {
                ++m_pos;
            }
        }
        bool isInteger = true;
        if (peek() == '.') {
            isInteger = false;
            ++m_pos;
            if (atEnd() || peek() < '0' || peek() > '9') {
                return fail("ожидалась цифра после точки");
            }
            while (!atEnd() && peek() >= '0' && peek() <= '9') {
                ++m_pos;
            }
        }
        if (peek() == 'e' || peek() == 'E') {
            isInteger = false;
            ++m_pos;
            if (peek() == '+' || peek() == '-') {
                ++m_pos;
            }
            if (atEnd() || peek() < '0' || peek() > '9') {
                return fail("ожидалась цифра в экспоненте");
            }
            while (!atEnd() && peek() >= '0' && peek() <= '9') {
                ++m_pos;
            }
        }
        const std::string token = m_text.substr(start, m_pos - start);
        if (isInteger) {
            errno = 0;
            char* end = nullptr;
            const long long value = std::strtoll(token.c_str(), &end, 10);
            if (errno != ERANGE && end != nullptr && *end == '\0') {
                out = Json::integer(value);
                return true;
            }
        }
        errno = 0;
        char* end = nullptr;
        const double value = std::strtod(token.c_str(), &end);
        if (end == nullptr || *end != '\0') {
            return fail("некорректное число");
        }
        if (!std::isfinite(value)) {
            return fail("число выходит за пределы диапазона");
        }
        out = Json::number(value);
        return true;
    }

    const std::string& m_text;  ///< Разбираемый текст.
    std::size_t m_pos = 0;      ///< Текущая позиция в тексте.
    std::string m_error;        ///< Описание последней ошибки.
};

}  // namespace

Json::Json()
    : m_type(Type::Null),
      m_bool(false),
      m_number(0.0),
      m_int(0),
      m_isInteger(false) {}

Json Json::null() {
    return Json();
}

Json Json::boolean(bool v) {
    Json result;
    result.m_type = Type::Bool;
    result.m_bool = v;
    return result;
}

Json Json::number(double v) {
    Json result;
    result.m_type = Type::Number;
    result.m_number = v;
    result.m_isInteger = false;
    // Целая часть сохраняется только в пределах long long, иначе
    // преобразование было бы неопределённым.
    const double limit = static_cast<double>(std::numeric_limits<long long>::max());
    if (std::isfinite(v) && v >= -limit && v <= limit) {
        result.m_int = static_cast<long long>(v);
    } else {
        result.m_int = 0;
    }
    return result;
}

Json Json::integer(long long v) {
    Json result;
    result.m_type = Type::Number;
    result.m_number = static_cast<double>(v);
    result.m_int = v;
    result.m_isInteger = true;
    return result;
}

Json Json::string(std::string v) {
    Json result;
    result.m_type = Type::String;
    result.m_string = std::move(v);
    return result;
}

Json Json::array() {
    Json result;
    result.m_type = Type::Array;
    return result;
}

Json Json::object() {
    Json result;
    result.m_type = Type::Object;
    return result;
}

Json Json::parse(const std::string& text, std::string* error) {
    if (error != nullptr) {
        error->clear();
    }
    Parser parser(text);
    Json result;
    if (!parser.parse(result)) {
        if (error != nullptr) {
            *error = parser.error();
        }
        return Json::null();
    }
    return result;
}

Json::Type Json::type() const {
    return m_type;
}

bool Json::isNull() const {
    return m_type == Type::Null;
}

bool Json::isBool() const {
    return m_type == Type::Bool;
}

bool Json::isNumber() const {
    return m_type == Type::Number;
}

bool Json::isString() const {
    return m_type == Type::String;
}

bool Json::isArray() const {
    return m_type == Type::Array;
}

bool Json::isObject() const {
    return m_type == Type::Object;
}

bool Json::asBool(bool def) const {
    return m_type == Type::Bool ? m_bool : def;
}

double Json::asNumber(double def) const {
    if (m_type != Type::Number) {
        return def;
    }
    return m_isInteger ? static_cast<double>(m_int) : m_number;
}

long long Json::asInt(long long def) const {
    if (m_type != Type::Number) {
        return def;
    }
    if (m_isInteger) {
        return m_int;
    }
    const double limit = static_cast<double>(std::numeric_limits<long long>::max());
    if (!std::isfinite(m_number) || m_number < -limit || m_number > limit) {
        return def;
    }
    return static_cast<long long>(m_number);
}

std::string Json::asString(const std::string& def) const {
    return m_type == Type::String ? m_string : def;
}

void Json::push(Json v) {
    if (m_type != Type::Array) {
        m_type = Type::Array;
        m_array.clear();
        m_keys.clear();
        m_values.clear();
    }
    m_array.push_back(std::move(v));
}

std::size_t Json::size() const {
    if (m_type == Type::Array) {
        return m_array.size();
    }
    if (m_type == Type::Object) {
        return m_keys.size();
    }
    return 0;
}

const Json& Json::at(std::size_t i) const {
    if (m_type != Type::Array || i >= m_array.size()) {
        return staticNull();
    }
    return m_array[i];
}

Json& Json::at(std::size_t i) {
    if (m_type != Type::Array || i >= m_array.size()) {
        throw std::out_of_range("Json::at: индекс " + std::to_string(i) +
                                " выходит за границы массива");
    }
    return m_array[i];
}

const std::vector<Json>& Json::items() const {
    return m_type == Type::Array ? m_array : emptyItems();
}

void Json::set(const std::string& key, Json v) {
    if (m_type != Type::Object) {
        m_type = Type::Object;
        m_keys.clear();
        m_values.clear();
        m_array.clear();
    }
    for (std::size_t i = 0; i < m_keys.size(); ++i) {
        if (m_keys[i] == key) {
            m_values[i] = std::move(v);
            return;
        }
    }
    m_keys.push_back(key);
    m_values.push_back(std::move(v));
}

bool Json::has(const std::string& key) const {
    if (m_type != Type::Object) {
        return false;
    }
    for (const std::string& existing : m_keys) {
        if (existing == key) {
            return true;
        }
    }
    return false;
}

const Json& Json::operator[](const std::string& key) const {
    if (m_type != Type::Object) {
        return staticNull();
    }
    for (std::size_t i = 0; i < m_keys.size(); ++i) {
        if (m_keys[i] == key) {
            return m_values[i];
        }
    }
    return staticNull();
}

Json& Json::operator[](const std::string& key) {
    if (m_type != Type::Object) {
        m_type = Type::Object;
        m_keys.clear();
        m_values.clear();
        m_array.clear();
    }
    for (std::size_t i = 0; i < m_keys.size(); ++i) {
        if (m_keys[i] == key) {
            return m_values[i];
        }
    }
    m_keys.push_back(key);
    m_values.push_back(Json());
    return m_values.back();
}

const std::vector<std::string>& Json::keys() const {
    return m_type == Type::Object ? m_keys : emptyKeys();
}

std::string Json::dump() const {
    return dump(0);
}

std::string Json::dump(int indent) const {
    std::string out;
    dumpInto(out, indent, 0);
    return out;
}

void Json::dumpInto(std::string& out, int indent, int level) const {
    switch (m_type) {
    case Type::Null:
        out += "null";
        break;
    case Type::Bool:
        out += m_bool ? "true" : "false";
        break;
    case Type::Number:
        if (m_isInteger) {
            out += std::to_string(m_int);
        } else {
            out += formatDouble(m_number);
        }
        break;
    case Type::String:
        escapeInto(out, m_string);
        break;
    case Type::Array:
        if (m_array.empty()) {
            out += "[]";
            break;
        }
        out += '[';
        for (std::size_t i = 0; i < m_array.size(); ++i) {
            if (i > 0) {
                out += ',';
            }
            newlineInto(out, indent, level + 1);
            m_array[i].dumpInto(out, indent, level + 1);
        }
        newlineInto(out, indent, level);
        out += ']';
        break;
    case Type::Object:
        if (m_keys.empty()) {
            out += "{}";
            break;
        }
        out += '{';
        for (std::size_t i = 0; i < m_keys.size(); ++i) {
            if (i > 0) {
                out += ',';
            }
            newlineInto(out, indent, level + 1);
            escapeInto(out, m_keys[i]);
            out += ':';
            if (indent > 0) {
                out += ' ';
            }
            m_values[i].dumpInto(out, indent, level + 1);
        }
        newlineInto(out, indent, level);
        out += '}';
        break;
    }
}

}  // namespace xrd
