/**
 * @file version.hpp
 * @brief Версия вычислительного ядра XRD.
 *
 * Заголовочный файл не зависит от реализации и подключается как обычный
 * текст: макросы используются в CMake, в строках сборки и в диагностике.
 */
#ifndef XRD_VERSION_HPP
#define XRD_VERSION_HPP

/// Версия ядра в виде строки "major.minor.patch".
#define XRDCORE_VERSION_STR "2.1.0"

/**
 * Версия ядра в виде целого числа: major * 10000 + minor * 100 + patch.
 * Для версии 2.1.0 значение равно 20100.
 */
#define XRDCORE_VERSION_INT 20100

namespace xrd {

/// Версия ядра строкой (копия XRDCORE_VERSION_STR).
inline constexpr const char* kVersionString = XRDCORE_VERSION_STR;

/// Версия ядра числом (копия XRDCORE_VERSION_INT).
inline constexpr int kVersionInt = XRDCORE_VERSION_INT;

}  // namespace xrd

#endif  // XRD_VERSION_HPP
