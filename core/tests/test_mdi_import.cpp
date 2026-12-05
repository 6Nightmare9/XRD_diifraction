/**
 * @file test_mdi_import.cpp
 * @brief Проверки импорта .mdi с позиционным заголовком (реальный формат STOE).
 *
 * Раскладка файла повторяет оригинальное измерение SrW N5: строка приборных
 * метаданных, позиционная строка параметров, пустая строка, затем по восемь
 * интенсивностей в строке; хвост «-1. 0. 0.» стоит в той же строке, что и
 * последние данные. Окончания строк смешанные (CRLF и LF).
 *
 * Число точек определяется объявленным в заголовке N: значения читаются
 * подряд, независимо от переносов строк, поэтому раскладка тела (1, 8 или 17
 * значений в строке) на результат не влияет. Проверяются все точки профиля,
 * а не только первая и последняя.
 */

#include "test_main.hpp"

#include "xrd/profile.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {

/// Каталог во временной папке системы с уникальным именем.
/// Имя складывается из метки, отсчёта часов и счётчика вызовов, поэтому
/// два теста никогда не попадут в один каталог.
std::filesystem::path tempDir(const std::string& name) {
  static unsigned long counter = 0;
  const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
  const std::filesystem::path dir =
      std::filesystem::temp_directory_path() /
      ("xrd_mdi_" + name + "_" + std::to_string(stamp) + "_" + std::to_string(++counter));
  std::filesystem::create_directories(dir);
  return dir;
}

/// Записывает файл; при ошибке возвращает пустую строку.
std::string writeFile(const std::filesystem::path& dir, const std::string& name,
                      const std::string& text) {
  const std::filesystem::path path = dir / name;
  std::ofstream out(path, std::ios::binary);
  if (!out) return std::string();
  out << text;
  out.close();
  if (!std::filesystem::exists(path)) return std::string();
  return path.string();
}

void removeTemp(const std::string& path) {
  if (path.empty()) return;
  std::error_code code;
  std::filesystem::remove_all(std::filesystem::path(path).parent_path(), code);
}

/// Поле фиксированной ширины с завершающей точкой, как в реальном файле.
std::string field(double value) {
  char buffer[64];
  std::snprintf(buffer, sizeof(buffer), "%9.0f.", value);
  return std::string(buffer);
}

/// Синтетическая интенсивность точки: целое число в том же формате записи,
/// что и в реальном файле («     178.»), поэтому чтение даёт то же число.
double syntheticIntensity(std::size_t index) {
  return 100.0 + static_cast<double>(index % 97);
}

/// Текст позиционного .mdi: n точек, заданная раскладка значений по строкам.
/// tail_values — сколько значений хвоста дописать после последней точки.
std::string positionalMdi(std::size_t n_points, double start, double step,
                          double wavelength, std::size_t values_per_line,
                          std::size_t tail_values = 3, bool vary = true) {
  std::string text;
  text += "       24/11/26 DIF  XRD SSC 40KV/30mA Slit:1deg&1deg&0.2mm"
          " Monochromator: ON Ts-Td 100 \r\n";
  char params[160];
  const double end = start + step * static_cast<double>(n_points - 1);
  std::snprintf(params, sizeof(params), "%06.3f  %6.4f  1 cu %.5f %06.3f  %6zu\n",
                start, step, wavelength, end, n_points);
  text += params;
  text += "\r\n";
  for (std::size_t i = 0; i < n_points; ++i) {
    if (values_per_line > 0 && i > 0 && i % values_per_line == 0) text += "\r\n";
    const double value = vary ? syntheticIntensity(i) : 150.0;
    text += field(value);
  }
  // хвост стоит в той же строке, что и последние данные
  for (std::size_t i = 0; i < tail_values; ++i) {
    text += field(i == 0 ? -1.0 : 0.0);
  }
  text += "\n";
  return text;
}

/// Максимальное расхождение профиля с ожидаемым; -1, если размеры не совпали.
struct Deviation {
  double max_angle = 0.0;
  double max_intensity = 0.0;
  std::size_t worst_index = 0;
};

Deviation compareWithExpected(const xrd::Profile& profile, double start, double step,
                              std::size_t n_points) {
  Deviation result;
  if (profile.size() != n_points) {
    result.worst_index = static_cast<std::size_t>(-1);
    return result;
  }
  for (std::size_t i = 0; i < n_points; ++i) {
    const double angle = std::fabs(profile.two_theta_deg[i] - (start + step * static_cast<double>(i)));
    const double value = std::fabs(profile.intensity[i] - syntheticIntensity(i));
    if (angle > result.max_angle) {
      result.max_angle = angle;
      result.worst_index = i;
    }
    result.max_intensity = std::max(result.max_intensity, value);
  }
  return result;
}

}  // namespace

TEST(mdi_positional_reads_real_layout) {
  const std::filesystem::path dir = tempDir("real_layout");
  const std::string path =
      writeFile(dir, "SrW_N5_positional.mdi",
                positionalMdi(4501, 5.0, 0.02, 1.54184, 8, 3, false));
  REQUIRE(!path.empty());
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  removeTemp(path);

  REQUIRE(read.error.empty());
  REQUIRE(read.profile.size() == static_cast<std::size_t>(4501));
  REQUIRE(!read.profile.two_theta_deg.empty());
  REQUIRE(!read.profile.intensity.empty());
  REQUIRE(!read.profile.spectrum.empty());
  REQUIRE(read.profile.monochromator.has_value());
  REQUIRE(read.profile.declared_n_points.has_value());
  REQUIRE(read.profile.header_lines.size() >= 2);

  // обязательные утверждения приёмки
  CHECK_NEAR(read.profile.two_theta_deg.front(), 5.0, 1e-9);
  CHECK_NEAR(read.profile.two_theta_deg.back(), 95.0, 1e-9);
  CHECK_NEAR(read.profile.step_mean(), 0.02, 1e-9);
  CHECK_NEAR(read.profile.intensity.front(), 150.0, 1e-12);
  CHECK_NEAR(read.profile.intensity.back(), 150.0, 1e-12);
  CHECK_NEAR(read.profile.spectrum.front().wavelength_A, 1.54184, 1e-9);
  CHECK_STR_EQ(read.profile.spectrum.front().source, "header");
  CHECK(!read.profile.has_sigma);
  CHECK(!read.profile.sigma_reason.empty());
  CHECK(read.profile.has_tail);
  CHECK(read.profile.tail_raw.rfind("-1", 0) == 0);
  CHECK_STR_EQ(read.profile.anode, "cu");
  CHECK(*read.profile.monochromator);
  CHECK_EQ(read.profile.declared_n_points.value_or(0), static_cast<std::size_t>(4501));
  // хвост исключён из профиля: точек ровно столько, сколько заявлено
  CHECK_EQ(read.profile.intensity.size(), static_cast<std::size_t>(4501));
  // исходный заголовок и приборные метаданные сохранены
  CHECK(read.profile.header_lines[1].find("4501") != std::string::npos);
  CHECK(read.profile.header_fields.count("voltage_current") == 1);
  CHECK(read.profile.header_fields.count("monochromator") == 1);
}

/// Раскладка тела не влияет на результат: 1, 8 и 17 значений в строке дают
/// один и тот же профиль. Сравниваются все точки, а не только края.
TEST(mdi_positional_body_layout_does_not_change_result) {
  const std::size_t layouts[] = {1, 8, 17};
  for (std::size_t layout = 0; layout < 3; ++layout) {
    const std::filesystem::path dir = tempDir("layout");
    const std::string path =
        writeFile(dir, "layout.mdi", positionalMdi(1201, 5.0, 0.02, 1.54184, layouts[layout]));
    REQUIRE(!path.empty());
    const xrd::ProfileRead read = xrd::readMdiFile(path);
    removeTemp(path);

    REQUIRE(read.error.empty());
    REQUIRE(read.profile.size() == static_cast<std::size_t>(1201));
    const Deviation deviation = compareWithExpected(read.profile, 5.0, 0.02, 1201);
    CHECK(deviation.worst_index != static_cast<std::size_t>(-1));
    CHECK_NEAR(deviation.max_angle, 0.0, 1e-9);
    CHECK_NEAR(deviation.max_intensity, 0.0, 1e-12);
    // хвост отделён от данных
    CHECK(read.profile.has_tail);
    CHECK_EQ(read.profile.intensity.size(), static_cast<std::size_t>(1201));
  }
}

/// Шаг 0,01° при тех же концах диапазона даёт вдвое больше интервалов:
/// 9001 точка вместо 4501. Число точек берётся из объявленного N.
TEST(mdi_positional_step_0_01_gives_9001_points) {
  const std::filesystem::path dir = tempDir("step_001");
  const std::string path =
      writeFile(dir, "step001.mdi", positionalMdi(9001, 5.0, 0.01, 1.54184, 8));
  REQUIRE(!path.empty());
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  removeTemp(path);

  REQUIRE(read.error.empty());
  REQUIRE(read.profile.size() == static_cast<std::size_t>(9001));
  CHECK_EQ(read.profile.declared_n_points.value_or(0), static_cast<std::size_t>(9001));
  CHECK_NEAR(read.profile.two_theta_deg.front(), 5.0, 1e-12);
  CHECK_NEAR(read.profile.two_theta_deg.back(), 95.0, 1e-9);
  CHECK_NEAR(read.profile.step_mean(), 0.01, 1e-12);
  const Deviation deviation = compareWithExpected(read.profile, 5.0, 0.01, 9001);
  CHECK(deviation.worst_index != static_cast<std::size_t>(-1));
  CHECK_NEAR(deviation.max_angle, 0.0, 1e-9);
  CHECK_NEAR(deviation.max_intensity, 0.0, 1e-12);
  // хвост не попал в данные
  CHECK(read.profile.has_tail);
  CHECK_EQ(read.profile.intensity.size(), static_cast<std::size_t>(9001));
}

/// Хвост в той же строке, что и последние данные, отделяется корректно.
TEST(mdi_positional_tail_on_last_data_line_is_separated) {
  const std::filesystem::path dir = tempDir("tail_line");
  const std::string path =
      writeFile(dir, "tail.mdi", positionalMdi(101, 5.0, 0.02, 1.54184, 8));
  REQUIRE(!path.empty());
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  removeTemp(path);

  REQUIRE(read.error.empty());
  REQUIRE(read.profile.size() == static_cast<std::size_t>(101));
  CHECK(read.profile.has_tail);
  CHECK_EQ(read.profile.tail_lines.size(), static_cast<std::size_t>(1));
  CHECK(read.profile.tail_raw.find("-1") != std::string::npos);
  CHECK(read.profile.tail_raw.find("0") != std::string::npos);
  // последняя точка профиля — последнее значение до хвоста
  CHECK_NEAR(read.profile.intensity.back(), syntheticIntensity(100), 1e-12);
  CHECK_NEAR(read.profile.intensity.front(), syntheticIntensity(0), 1e-12);
}

TEST(mdi_positional_truncated_file_is_error) {
  const std::filesystem::path dir = tempDir("truncated");
  std::string text = positionalMdi(4501, 5.0, 0.02, 1.54184, 8);
  // убираем хвост и часть значений: файл обрезан
  const std::size_t marker = text.rfind("-1.");
  REQUIRE(marker != std::string::npos);
  text.erase(marker);
  text.erase(text.size() / 2);
  const std::string path = writeFile(dir, "truncated.mdi", text);
  REQUIRE(!path.empty());
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  removeTemp(path);
  CHECK(!read.error.empty());
  CHECK(read.error.find("обрезан") != std::string::npos);
  CHECK(read.error.find("4501") != std::string::npos);
}

/// Преждевременный хвост: маркер «-1 0 0» стоит до последней заявленной точки.
TEST(mdi_positional_early_tail_is_error) {
  const std::filesystem::path dir = tempDir("early_tail");
  std::string text =
      "       24/11/26 DIF  XRD SSC 40KV/30mA Monochromator: ON Ts-Td 100 \r\n"
      "005.000  0.0200  1 cu 1.54184 015.000      501\n"
      "\r\n";
  for (int i = 0; i < 100; ++i) text += field(150.0);
  text += field(-1.0) + field(0.0) + field(0.0);   // хвост внутри данных
  for (int i = 0; i < 100; ++i) text += field(150.0);
  text += "\n";
  const std::string path = writeFile(dir, "early_tail.mdi", text);
  REQUIRE(!path.empty());
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  removeTemp(path);
  CHECK(!read.error.empty());
  CHECK(read.error.find("маркер хвоста") != std::string::npos);
  CHECK(read.error.find("обрезан") != std::string::npos);
}

/// Противоречивое число измерений: значений больше, чем заявлено в заголовке.
TEST(mdi_positional_extra_values_are_error) {
  const std::filesystem::path dir = tempDir("extra_values");
  std::string text =
      "       24/11/26 DIF  XRD SSC 40KV/30mA Monochromator: ON Ts-Td 100 \r\n"
      "005.000  0.0200  1 cu 1.54184 007.000      101\n"
      "\r\n";
  for (int i = 0; i < 110; ++i) text += field(150.0);   // десять лишних значений
  text += field(-1.0) + field(0.0) + field(0.0);
  text += "\n";
  const std::string path = writeFile(dir, "extra.mdi", text);
  REQUIRE(!path.empty());
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  removeTemp(path);
  CHECK(!read.error.empty());
  CHECK(read.error.find("противоречивое число измерений") != std::string::npos);
  CHECK(read.error.find("101") != std::string::npos);
}

/// Несогласованный заголовок: конец диапазона не сходится с шагом и числом точек.
TEST(mdi_positional_inconsistent_header_is_error) {
  const std::filesystem::path dir = tempDir("bad_header");
  std::string text =
      "       24/11/26 DIF  XRD SSC 40KV/30mA Monochromator: ON Ts-Td 100 \r\n"
      "005.000  0.0200  1 cu 1.54184 090.000     4501\n"
      "\r\n";
  for (int i = 0; i < 4501; ++i) text += field(150.0);
  text += "\n";
  const std::string path = writeFile(dir, "bad_header.mdi", text);
  REQUIRE(!path.empty());
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  removeTemp(path);
  CHECK(!read.error.empty());
  CHECK(read.error.find("несогласован") != std::string::npos);
  // в сообщении есть числа: диапазон, шаг и ожидаемое число точек
  CHECK(read.error.find("4251") != std::string::npos);
  CHECK(read.error.find("4501") != std::string::npos);
}

/// Допуск сверки заголовка учитывает точность записи (3–5 знаков).
TEST(mdi_header_consistency_accounts_for_recording_precision) {
  // согласованный заголовок реального файла
  const xrd::MdiHeaderConsistency good =
      xrd::checkMdiHeaderConsistency("005.000", "0.0200", "095.000", 4501);
  CHECK(good.consistent);
  CHECK(good.error.empty());
  CHECK_EQ(good.expected_points, static_cast<std::size_t>(4501));
  CHECK_NEAR(good.last_point_deg, 95.0, 1e-9);

  // тот же диапазон с шагом 0,01° — 9001 точка
  const xrd::MdiHeaderConsistency fine =
      xrd::checkMdiHeaderConsistency("005.000", "0.0100", "095.000", 9001);
  CHECK(fine.consistent);
  CHECK_EQ(fine.expected_points, static_cast<std::size_t>(9001));

  // противоречие: конец диапазона не соответствует шагу и числу точек
  const xrd::MdiHeaderConsistency bad =
      xrd::checkMdiHeaderConsistency("005.000", "0.0200", "090.000", 4501);
  CHECK(!bad.consistent);
  CHECK(bad.error.find("несогласован") != std::string::npos);
  CHECK(bad.error.find("4251") != std::string::npos);

  // шаг, записанный двумя знаками, даёт больший допуск: заголовок из
  // «грубых» значений не отвергается из-за округления
  const xrd::MdiHeaderConsistency coarse =
      xrd::checkMdiHeaderConsistency("5", "0.02", "95", 4501);
  CHECK(coarse.consistent);
  CHECK(coarse.tolerance_deg > good.tolerance_deg);

  // нулевой шаг — ошибка
  const xrd::MdiHeaderConsistency zero =
      xrd::checkMdiHeaderConsistency("005.000", "0.0000", "095.000", 4501);
  CHECK(!zero.consistent);
  CHECK(!zero.error.empty());
}

TEST(mdi_positional_glued_fields_report_error) {
  // поля без разделителя не разбираются — сообщение должно быть понятным
  const std::filesystem::path dir = tempDir("glued");
  std::string text =
      "       24/11/26 DIF  XRD SSC 40KV/30mA Monochromator: ON\r\n"
      "005.000  0.0200  1 cu 1.54184 005.200      11\n"
      "\r\n";
  for (int i = 0; i < 10; ++i) text += field(150.0);
  text += "178.192.";   // два значения слиплись
  text += "\n";
  const std::string path = writeFile(dir, "glued.mdi", text);
  REQUIRE(!path.empty());
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  removeTemp(path);
  CHECK(!read.error.empty());
  CHECK(read.error.find("значение") != std::string::npos);
}

TEST(mdi_positional_path_with_cyrillic_and_degree) {
  const std::filesystem::path dir = tempDir("cyrillic") / "Новая папка (5) °C";
  std::filesystem::create_directories(dir);
  const std::string path = writeFile(dir, "образец °C.mdi",
                                     positionalMdi(11, 5.0, 0.5, 1.54184, 1));
  REQUIRE(!path.empty());
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  removeTemp(path);
  REQUIRE(read.error.empty());
  CHECK_EQ(read.profile.size(), static_cast<std::size_t>(11));
}

TEST(mdi_single_value_per_line_variant_still_works) {
  // уже поддерживаемый вариант: заголовок «ключ: значение», одно значение в строке
  std::string text =
      "File format: STOE .mdi\n"
      "Two theta range: 5.000 10.000 deg\n"
      "Two theta step: 0.500 deg\n"
      "Number of points: 11\n"
      "Anode: cu 1.54184\n";
  for (int i = 0; i < 11; ++i) text += std::to_string(100 + i) + ".0\n";
  text += "-1 0 0\n";
  const std::filesystem::path dir = tempDir("single");
  const std::string path = writeFile(dir, "single.mdi", text);
  REQUIRE(!path.empty());
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  removeTemp(path);
  REQUIRE(read.error.empty());
  REQUIRE(read.profile.size() == static_cast<std::size_t>(11));
  CHECK(read.profile.has_tail);
  CHECK_STR_EQ(read.profile.tail_raw, "-1 0 0");
}

/// Проверка на настоящем файле измерения. Файл задаётся переменной окружения
/// XRD_MDI_ORIGINAL: если её нет, проверка не выполняется (в сборке файла
/// измерения может не быть).
TEST(mdi_original_measurement_file_facts) {
  const char* path = std::getenv("XRD_MDI_ORIGINAL");
  if (path == nullptr || *path == '\0') return;
  const xrd::ProfileRead read = xrd::readMdiFile(path);
  REQUIRE(read.error.empty());
  CHECK_EQ(read.profile.size(), static_cast<std::size_t>(4501));
  CHECK_NEAR(read.profile.two_theta_deg.front(), 5.0, 1e-9);
  CHECK_NEAR(read.profile.two_theta_deg.back(), 95.0, 1e-9);
  CHECK_NEAR(read.profile.step_mean(), 0.02, 1e-9);
  CHECK_NEAR(read.profile.intensity.front(), 178.0, 1e-12);
  CHECK_NEAR(read.profile.intensity.back(), 37.0, 1e-12);
  CHECK_NEAR(read.profile.spectrum.front().wavelength_A, 1.54184, 1e-9);
  CHECK(!read.profile.has_sigma);
  CHECK(read.profile.has_tail);
  CHECK_EQ(read.profile.intensity.size(), static_cast<std::size_t>(4501));
}
