/**
 * @file json.hpp
 * @brief Минимальный JSON-парсер и сериализатор.
 *
 * Реализация опирается только на стандартную библиотеку C++17.
 * Ключи объекта хранятся в порядке вставки, поэтому сериализация
 * детерминирована и пригодна для сравнения файлов.
 */
#ifndef XRD_JSON_HPP
#define XRD_JSON_HPP

#include <cstddef>
#include <string>
#include <vector>

namespace xrd {

/**
 * @brief Значение JSON.
 *
 * Хранит одно из шести значений: null, логическое, число, строку,
 * массив или объект. Числа различаются на целые и вещественные:
 * целые сериализуются без дробной части, вещественные — с минимальной
 * точностью, достаточной для точного обратного преобразования.
 */
class Json {
public:
    /// Тип хранимого значения.
    enum class Type { Null, Bool, Number, String, Array, Object };

    /// Создаёт значение null.
    Json();

    /// Создаёт значение null.
    static Json null();

    /// Создаёт логическое значение.
    static Json boolean(bool v);

    /// Создаёт вещественное число.
    static Json number(double v);

    /// Создаёт целое число (сериализуется без дробной части).
    static Json integer(long long v);

    /// Создаёт строковое значение.
    static Json string(std::string v);

    /// Создаёт пустой массив.
    static Json array();

    /// Создаёт пустой объект.
    static Json object();

    /**
     * @brief Разбирает текст в формате JSON.
     *
     * Допускаются объекты, массивы, строки (включая escape-последовательности
     * \" \\ \/ \b \f \n \r \t \uXXXX), числа (в том числе с экспонентой),
     * literals true/false/null и пробельные символы. Любой мусор после
     * значения считается ошибкой.
     *
     * @param text исходный текст.
     * @param error необязательный указатель на строку с описанием ошибки;
     *        при успешном разборе строка очищается.
     * @return разобранное значение; при ошибке возвращается null.
     */
    static Json parse(const std::string& text, std::string* error = nullptr);

    /// Тип значения.
    Type type() const;

    /// Значение является null.
    bool isNull() const;

    /// Значение является логическим.
    bool isBool() const;

    /// Значение является числом.
    bool isNumber() const;

    /// Значение является строкой.
    bool isString() const;

    /// Значение является массивом.
    bool isArray() const;

    /// Значение является объектом.
    bool isObject() const;

    /// Возвращает логическое значение; для других типов — def.
    bool asBool(bool def = false) const;

    /// Возвращает числовое значение; для других типов — def.
    double asNumber(double def = 0.0) const;

    /// Возвращает целое значение (усечение дробной части); для других типов — def.
    long long asInt(long long def = 0) const;

    /// Возвращает строковое значение; для других типов — def.
    std::string asString(const std::string& def = std::string()) const;

    /// Добавляет элемент в конец массива.
    void push(Json v);

    /**
     * @brief Размер контейнера.
     * @return число элементов массива, число ключей объекта, иначе 0.
     */
    std::size_t size() const;

    /**
     * @brief Элемент массива.
     * @param i индекс элемента.
     * @return элемент; при выходе за границы — статический null.
     */
    const Json& at(std::size_t i) const;

    /**
     * @brief Элемент массива с правом изменения.
     * @param i индекс элемента.
     * @return элемент; при выходе за границы бросается std::out_of_range.
     */
    Json& at(std::size_t i);

    /// Ссылка на элементы массива; для других типов — пустой вектор.
    const std::vector<Json>& items() const;

    /// Записывает значение по ключу объекта; существующий ключ заменяется,
    /// новый добавляется в конец (порядок вставки сохраняется).
    void set(const std::string& key, Json v);

    /// Проверяет наличие ключа в объекте.
    bool has(const std::string& key) const;

    /**
     * @brief Значение по ключу объекта.
     * @param key имя ключа.
     * @return значение; если ключа нет — статический null.
     */
    const Json& operator[](const std::string& key) const;

    /**
     * @brief Значение по ключу объекта с правом изменения.
     * @param key имя ключа.
     * @return значение; при отсутствии ключа он создаётся со значением null,
     *         а объект при необходимости превращается в объект.
     */
    Json& operator[](const std::string& key);

    /// Ключи объекта в порядке вставки; для других типов — пустой вектор.
    const std::vector<std::string>& keys() const;

    /// Компактная сериализация без пробелов.
    std::string dump() const;

    /**
     * @brief Сериализация с отступами.
     * @param indent число пробелов на уровень; при значении <= 0 выводится
     *        компактный вариант.
     */
    std::string dump(int indent) const;

private:
    /// Добавляет сериализованное значение в строку с заданными отступами.
    void dumpInto(std::string& out, int indent, int level) const;

    Type m_type;             ///< Текущий тип значения.
    bool m_bool;             ///< Значение типа Bool.
    double m_number;         ///< Значение типа Number (вещественная часть).
    long long m_int;         ///< Значение типа Number (целая часть).
    bool m_isInteger;        ///< Число хранится как целое.
    std::string m_string;    ///< Значение типа String.
    std::vector<Json> m_array;      ///< Элементы массива.
    std::vector<std::string> m_keys; ///< Ключи объекта (порядок вставки).
    std::vector<Json> m_values;      ///< Значения объекта, параллельно m_keys.
};

}  // namespace xrd

#endif  // XRD_JSON_HPP
