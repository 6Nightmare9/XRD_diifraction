// Небольшая плотная линейная алгебра: решение систем и метод наименьших квадратов.
#pragma once

#include <vector>

namespace xrd {

/// Решает систему A·x = b методом Гаусса с частичным выбором ведущего элемента.
/// Возвращает false, если матрица вырождена; тогда solution не определён.
bool solveLinearSystem(std::vector<double> a, std::vector<double> b,
                       std::vector<double>& solution);

/// Метод наименьших квадратов:minimize ||A·x − b||².
/// design — n×m (по столбцам), values — n. solution получает m коэффициентов.
/// Возвращает false при вырожденной системе.
bool leastSquares(const std::vector<std::vector<double>>& design,
                  const std::vector<double>& values,
                  std::vector<double>& solution);

/// Полином Лагранжа в форме базисных полиномов Лежандра на [−1, 1].
std::vector<double> legendreDesign(const std::vector<double>& x, int degree);

}  // namespace xrd
