/**
 * @file test_main.hpp
 * @brief Минимальный тест-раннер на макросах.
 *
 * Каждый тест — обычная функция, объявленная макросом TEST(). Регистрация
 * происходит автоматически при объявлении функции. Провал любой проверки
 * печатает имя теста, файл и строку; в конце выводится сводка
 * "N тестов, M провалов" и возвращается код 1, если были провалы.
 */
#ifndef XRD_TEST_MAIN_HPP
#define XRD_TEST_MAIN_HPP

#include <cmath>
#include <cstddef>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

namespace xrdtest {

/// Тип функции теста.
using TestFn = void (*)();

/// Описание одного зарегистрированного теста.
struct TestCase {
    std::string name;  ///< Имя теста.
    std::string file;  ///< Файл, в котором объявлен тест.
    int line;          ///< Строка объявления теста.
    TestFn fn;         ///< Функция теста.
};

/// Реестр тестов (заполняется автоматически).
std::vector<TestCase>& registry();

/// Добавляет тест в реестр.
void addTest(const char* name, const char* file, int line, TestFn fn);

/// Счётчик провалов текущего теста.
int& currentFailures();

/// Имя текущего теста (изменяется раннером).
std::string& currentTestName();

/// Сообщает о провале проверки: печатает имя теста, файл и строку.
void reportFailure(const char* file, int line, const std::string& message);

/// Автоматическая регистрация теста при объявлении.
struct Registrar {
    Registrar(const char* name, const char* file, int line, TestFn fn) {
        addTest(name, file, line, fn);
    }
};

/**
 * @brief Приводит значение к строке для сообщения о провале.
 * @param value проверяемое значение.
 * @return текстовое представление значения.
 */
template <typename T>
std::string describe(const T& value) {
    std::ostringstream stream;
    stream << value;
    return stream.str();
}

/// Строковое представление логического значения.
inline std::string describe(bool value) { return value ? "true" : "false"; }

/// Строковое представление строки (в кавычках).
inline std::string describe(const std::string& value) { return "\"" + value + "\""; }

/// Строковое представление строкового литерала (в кавычках).
inline std::string describe(const char* value) {
    return value != nullptr ? ("\"" + std::string(value) + "\"") : std::string("(null)");
}

/// Строковое представление символьного массива (в кавычках).
template <std::size_t N>
std::string describe(const char (&value)[N]) {
    return "\"" + std::string(value, N - 1) + "\"";
}

/**
 * @brief Сравнивает два значения без предупреждений о знаковости.
 * @param a первое значение.
 * @param b второе значение.
 * @return true, если значения равны.
 */
template <typename A, typename B>
bool valuesEqual(const A& a, const B& b) {
    if constexpr (std::is_integral_v<A> && std::is_integral_v<B>) {
        if constexpr (std::is_signed_v<A> && std::is_signed_v<B>) {
            return static_cast<long long>(a) == static_cast<long long>(b);
        } else if constexpr (std::is_unsigned_v<A> && std::is_unsigned_v<B>) {
            return static_cast<unsigned long long>(a) == static_cast<unsigned long long>(b);
        } else if constexpr (std::is_unsigned_v<A>) {
            return b < 0 ? false : static_cast<unsigned long long>(a) == static_cast<unsigned long long>(b);
        } else {
            return a < 0 ? false : static_cast<unsigned long long>(a) == static_cast<unsigned long long>(b);
        }
    } else {
        return a == b;
    }
}

}  // namespace xrdtest

/// Склеивает макросы для генерации уникальных имён.
#define XRD_TEST_CONCAT_INNER(a, b) a##b
#define XRD_TEST_CONCAT(a, b) XRD_TEST_CONCAT_INNER(a, b)

/**
 * @brief Объявляет тест и регистрирует его автоматически.
 * @param name имя теста (используется как уникальный идентификатор).
 */
#define TEST(name)                                                                      \
    static void XRD_TEST_CONCAT(xrd_test_, name)();                                    \
    [[maybe_unused]] static const ::xrdtest::Registrar XRD_TEST_CONCAT(xrd_reg_, name)( \
        #name, __FILE__, __LINE__, &XRD_TEST_CONCAT(xrd_test_, name));                  \
    static void XRD_TEST_CONCAT(xrd_test_, name)()

/// Проверяет предусловие: при нарушении текущий тест прекращается.
/// Используется перед front(), back() и разыменованием необязательных
/// значений, чтобы нарушение предусловия не превращалось в падение процесса.
#define REQUIRE(cond)                                                      \
    do {                                                                   \
        if (!(cond)) {                                                     \
            ::xrdtest::reportFailure(__FILE__, __LINE__,                   \
                                     std::string("предусловие не выполнено: ") + #cond); \
            return;                                                        \
        }                                                                  \
    } while (false)

/// Проверяет истинность условия.
#define CHECK(cond)                                                        \
    do {                                                                   \
        if (!(cond)) {                                                     \
            ::xrdtest::reportFailure(__FILE__, __LINE__,                   \
                                     std::string("условие не выполнено: ") + #cond); \
        }                                                                  \
    } while (false)

/// Проверяет равенство двух значений.
#define CHECK_EQ(a, b)                                                                    \
    do {                                                                                  \
        const auto& xrd_value_a = (a);                                                    \
        const auto& xrd_value_b = (b);                                                    \
        if (!::xrdtest::valuesEqual(xrd_value_a, xrd_value_b)) {                           \
            ::xrdtest::reportFailure(                                                     \
                __FILE__, __LINE__,                                                       \
                std::string("CHECK_EQ(") + #a + ", " + #b + "): получено " +               \
                    ::xrdtest::describe(xrd_value_a) + ", ожидалось " +                    \
                    ::xrdtest::describe(xrd_value_b));                                    \
        }                                                                                 \
    } while (false)

/// Проверяет равенство двух строк.
#define CHECK_STR_EQ(a, b)                                                    \
    do {                                                                      \
        const std::string xrd_text_a = (a);                                   \
        const std::string xrd_text_b = (b);                                   \
        if (xrd_text_a != xrd_text_b) {                                       \
            ::xrdtest::reportFailure(                                         \
                __FILE__, __LINE__,                                           \
                std::string("CHECK_STR_EQ(") + #a + ", " + #b +                 \
                    "): получено \"" + xrd_text_a + "\", ожидалось \"" +    \
                    xrd_text_b + "\"");                                      \
        }                                                                     \
    } while (false)

/// Проверяет, что два числа отличаются не более чем на eps.
#define CHECK_NEAR(a, b, eps)                                                            \
    do {                                                                                  \
        const double xrd_value_a = static_cast<double>(a);                                \
        const double xrd_value_b = static_cast<double>(b);                                \
        const double xrd_value_e = static_cast<double>(eps);                              \
        if (!(std::fabs(xrd_value_a - xrd_value_b) <= xrd_value_e)) {                     \
            ::xrdtest::reportFailure(                                                     \
                __FILE__, __LINE__,                                                       \
                std::string("CHECK_NEAR(") + #a + ", " + #b + "): получено " +            \
                    ::xrdtest::describe(xrd_value_a) + ", ожидалось " +                   \
                    ::xrdtest::describe(xrd_value_b));                                    \
        }                                                                                 \
    } while (false)

#endif  // XRD_TEST_MAIN_HPP
