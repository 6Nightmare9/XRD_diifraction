#pragma once

// ---------------------------------------------------------------------------
// CIF → эталон: структурные факторы, порошковые линии и рассеивающие
// характеристики фазы.
//
// Расчёт повторяет эталонный Python-конвейер (xrdtoolkit/cif.py и
// xrdtoolkit/scattering_factor.py):
//
//   * структурный фактор F(hkl) по коэффициентам Кромера–Манна;
//   * группировка отражений с одинаковым d в семейства;
//   * интенсивность |F|²·LP, нормированная на 100 для сильнейшей линии;
//   * коэффициент рассеяния B = P_max/(Z·M) и I/Ic к корундуму.
//
// Систематические и случайные погашения учитываются автоматически:
// у погашенного отражения структурный фактор равен нулю.
// ---------------------------------------------------------------------------

#include <map>
#include <string>
#include <vector>

#include "xrd/cif.hpp"
#include "xrd/engine.hpp"

namespace xrd {

/// Атом в ячейке (после раскрытия симметрии).
struct AtomPosition {
    std::string element;
    double x = 0.0, y = 0.0, z = 0.0;
    double occupancy = 1.0;
    bool has_b_iso = false;
    double b_iso = 0.0;
};

/// Одна линия порошкового паттерна.
struct PowderLine {
    Hkl hkl;                    ///< представитель семейства
    double d_A = 0.0;           ///< межплоскостное расстояние, Å
    double two_theta_deg = 0.0; ///< положение линии, ° 2θ
    int multiplicity = 1;       ///< кратность семейства
    double intensity_abs = 0.0;  ///< |F|²·LP (сумма по семейству, на ячейку)
    double intensity = 0.0;      ///< нормированная интенсивность (0…100)
};

/// Рассеивающие характеристики фазы.
struct PhaseScattering {
    std::string phase_id, name, formula;
    int z = 0;                    ///< число формульных единиц в ячейке
    double molar_mass = 0.0;      ///< молярная масса, г/моль
    double volume_A3 = 0.0;       ///< объём ячейки, Å³
    double density = 0.0;         ///< плотность, г/см³
    double zmv = 0.0;             ///< Z·M·V — константа интенсивности узора
    double peak_intensity = 0.0;  ///< P_max сильнейшей линии
    Hkl peak_hkl;
    double peak_d_A = 0.0;
    double peak_two_theta_deg = 0.0;
    int peak_multiplicity = 0;
    double scattering = 0.0;      ///< B = P_max/(Z·M)
    bool has_rir = false;         ///< задан ли коэффициент рассеяния
    double rir_iic = 0.0;         ///< I/Ic относительно корундума
    std::string rir_reason;       ///< причина, если I/Ic недоступно
    double wavelength_A = 1.5406;
    std::vector<std::string> notes;
};

/// Раскрывает асимметричную единицу в позиции всей ячейки.
///
/// Дубликаты (в том числе на границе периодической ячейки) удаляются по
/// правилу минимального образа: две позиции считаются одной и той же, если
/// они совпадают в пределах tolerance по долям ячейки.
/// @param structure  разобранная структура
/// @param tolerance  допуск совпадения позиций, доля ячейки
std::vector<AtomPosition> expandPositions(const CifStructure& structure,
                                           double tolerance = 1e-3);

/// Квадрат модуля структурного фактора |F(hkl)|².
///
/// Температурный фактор T = exp(−B·s²) применяется к каждому атому
/// отдельно; если задан общий B_iso, он используется для всех атомов.
/// @param positions  позиции атомов в ячейке
/// @param s          sinθ/λ, 1/Å
double structureFactorSquared(const Hkl& hkl, const std::vector<AtomPosition>& positions,
                              double s, bool has_global_b, double global_b);

/// Линии порошкового паттерна по структуре (как в базе эталонов).
///
/// Интенсивности нормированы на 100 для сильнейшей линии; линии отсортированы
/// по убыванию интенсивности, при равенстве — по возрастанию d.
/// @param structure           разобранная структура
/// @param wavelength          длина волны, Å
/// @param d_min               минимальное межплоскостное расстояние, Å
/// @param max_index           максимальный индекс отражения по каждой оси
/// @param temperature_factor  учитывать ли изотропный температурный фактор
std::vector<PowderLine> powderLines(const CifStructure& structure,
                                     double wavelength = 1.5406,
                                     double d_min = 1.0,
                                     int max_index = 24,
                                     bool temperature_factor = false);

/// Линии для расчёта рассеивающих характеристик (с температурным фактором,
/// сортировка по убыванию d) — как в эталонном конвейере.
std::vector<PowderLine> scatteringLines(const CifStructure& structure,
                                         double wavelength = 1.5406,
                                         double d_min = 0.8,
                                         int max_index = 14);

/// Рассеивающие характеристики фазы по структуре.
/// @param structure  разобранная структура
/// @param wavelength длина волны, Å
/// @param d_min      минимальное межплоскостное расстояние, Å
/// @param max_index  максимальный индекс отражения по каждой оси
PhaseScattering scatteringFromStructure(const CifStructure& structure,
                                         double wavelength = 1.5406,
                                         double d_min = 0.8,
                                         int max_index = 14);

/// Эталонный корунд (Al₂O₃, R-3c, гексагональные оси) — опорная фаза для I/Ic.
PhaseScattering corundumReference(double wavelength = 1.5406,
                                   double d_min = 0.8,
                                   int max_index = 14);

/// Разбирает химическую формулу в словарь «элемент → число атомов».
///
/// Коэффициенты хранятся как double: дробные коэффициенты (Co2.165)
/// сохраняются без округления до конечного расчёта. Поддерживаются скобки
/// (Ca(SO4)2) и гидраты (CaSO4·2H2O, CaSO4.2H2O).
///
/// Внимание: сигнатура изменилась — словарь коэффициентов стал
/// map<string, double> (было map<string, int>). Для внешних потребителей
/// заголовка это ломающее изменение: см. docs/DEFECTS_RU.md.
///
/// Правило чтения ASCII-точки (зафиксировано тестами):
///   * точка внутри скобок всегда десятичная — структура группы важнее;
///   * точка, после которой нет цифр, разделяет части формулы;
///   * точка перед ЦЕЛЫМ числом без ведущих нулей, за которым идёт вода
///     (состав ровно H2O), разделяет части формулы: это legacy-запись
///     гидрата («CaSO4.2H2O»); при этом перед точкой должно стоять не менее
///     двух различных элементов, иначе запись («Co1.5H2O») читается как
///     дробный коэффициент элемента;
///   * во всех остальных случаях точка десятичная, число относится к тому же
///     элементу («Co1.5Fe16.5O27Sr»).
///
/// Пробелы между частями формулы игнорируются; коэффициент элемента может
/// отделяться от элемента пробелом («Fe 2 O 3» → Fe2O3). Нулевые коэффициенты
/// в состав не входят («CaSO4.0H2O» → Ca1 S1 O4). Однозначные разделители
/// «·», «*», «–», «—» всегда разделяют части формулы.
/// @param formula  формула
/// @param counts   результат разбора
/// @param error    сообщение об ошибке, если формулу разобрать не удалось
/// @return true при успехе
bool parseFormula(const std::string& formula, std::map<std::string, double>& counts,
                  std::string& error);

/// Молярная масса формулы, г/моль (0, если формулу разобрать не удалось).
double molarMass(const std::string& formula);

/// Состав ячейки по развёрнутым позициям: сумма заселённостей по элементам.
///
/// Число позиций и число атомов — разные величины: смешанная позиция
/// (Fe/Co) даёт две записи с суммарной заселённостью 1, а дробная
/// заселённость даёт меньше одного атома.
/// @param positions  позиции атомов в ячейке
std::map<std::string, double> cellComposition(const std::vector<AtomPosition>& positions);

/// Ожидаемый состав ячейки: доли формулы, умноженные на Z.
/// @param counts  разбор формулы
/// @param z       число формульных единиц в ячейке
std::map<std::string, double> expectedCellComposition(const std::map<std::string, double>& counts,
                                                        double z);

/// Сравнивает ожидаемый и фактический состав ячейки.
///
/// @param expected             ожидаемый состав (формула × Z)
/// @param actual               фактический состав (сумма заселённостей)
/// @param absolute_tolerance   допуск в атомах на ячейку
/// @param relative_tolerance   допуск в долях от большего из двух значений
/// @return пустая строка, если расхождений нет; иначе их перечисление
std::string compositionDiff(const std::map<std::string, double>& expected,
                            const std::map<std::string, double>& actual,
                            double absolute_tolerance,
                            double relative_tolerance);

/// Готовит эталонную фазу для уточнения из структуры.
/// @param structure  разобранная структура
/// @param lines      линии порошкового паттерна
/// @param wavelength длина волны, Å
ReferencePhase referencePhaseFromStructure(const CifStructure& structure,
                                            const std::vector<PowderLine>& lines,
                                            double wavelength = 1.5406);

/// Готовит эталонную фазу из файла CIF по заданной длине волны.
///
/// Функция общая для командной строки и окна: длина волны передаётся
/// ЯВНО, значение по умолчанию не подставляется — иначе расчёт по CIF
/// разошёлся бы с уточнением, где излучение выбрано пользователем.
///
/// @param path      путь к файлу CIF
/// @param wavelength длина волны, Å
/// @param d_min     минимальное межплоскостное расстояние, Å
/// @param max_index максимальный индекс отражения по каждой оси
/// @param out       эталонная фаза
/// @param error     сообщение об ошибке (пусто — успех)
/// @return true при успехе
bool referencePhaseFromCif(const std::string& path, double wavelength,
                           double d_min, int max_index, ReferencePhase& out,
                           std::string& error);

}  // namespace xrd
