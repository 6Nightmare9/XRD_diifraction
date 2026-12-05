// Спектр излучения: набор компонент (одночастотный случай — одна компонента).
#pragma once

#include <string>
#include <vector>

namespace xrd {

/// Компонента спектра излучения (одночастотный случай — одна компонента).
///
/// Длина волны в ангстремах; для дублета Kα1/Kα2 отношение интегральных
/// интенсивностей хранится в intensity_ratio. Поле source фиксирует
/// происхождение значения: header (из заголовка файла), preset (пресет
/// пользователя) или user (введено вручную).
struct SpectrumComponent {
  double wavelength_A = 1.5406;   ///< длина волны, Å
  double intensity_ratio = 1.0;   ///< отношение интегральных интенсивностей
  std::string role = "primary";   ///< primary | secondary
  std::string source = "preset";  ///< header | preset | user
};

}  // namespace xrd
