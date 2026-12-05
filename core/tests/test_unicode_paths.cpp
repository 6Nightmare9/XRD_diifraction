/**
 * @file test_unicode_paths.cpp
 * @brief Проверки путей в Unicode: кириллица, знак «°», пробелы и скобки.
 *
 * Ядро читает и пишет файлы через xrd::existingPath() и xrd::pathFromUtf8()
 * (core/include/xrd/args.hpp): на Windows путь сначала трактуется как UTF-16,
 * и только потом — как ANSI. Тест проверяет, что один и тот же файл читается
 * одинаково при четырёх именах — ASCII, только кириллица, только «°» и
 * кириллица вместе с «°» — и что результаты совпадают ПОТОЧЕЧНО (каждый угол
 * и каждая интенсивность), а не «примерно».
 *
 * Проверяется также:
 *   * чтение из другой рабочей директории (абсолютный и относительный путь);
 *   * экспорт JSON, CSV и PNG в каталог с кириллицей: файлы создаются,
 *     читаются обратно и совпадают с исходным профилем.
 *
 * Каталог для проверок — уникальный подкаталог системной временной папки
 * (std::filesystem::temp_directory_path()), он удаляется в конце теста.
 *
 * Ядро не умеет экспортировать PNG, поэтому минимальный кодировщик PNG
 * (8-битная серая картинка, zlib без сжатия) находится в самом тесте: проверяются
 * путь, побайтовая целостность файла и структура PNG (сигнатура, IHDR, IDAT,
 * IEND, контрольные суммы CRC-32).
 *
 * Имена файлов и каталогов записаны прямо в UTF-8: исходник на Windows
 * собирается MinGW GCC, который читает файл как UTF-8.
 */

#include "test_main.hpp"

#include "xrd/args.hpp"
#include "xrd/csv.hpp"
#include "xrd/json.hpp"
#include "xrd/profile.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

namespace {

/// Имена каталогов: ASCII, кириллица, «°», кириллица вместе с «°».
const char* const kAsciiDir = "ascii";
const char* const kCyrillicDir = "кириллица";
const char* const kDegreeDir = "градус °";
const char* const kMixedDir = "смесь кириллица °";
const char* const kWorkDir = "другая папка (1)";

/// Имя файла-образца в ASCII-каталоге.
const char* const kAsciiName = "SrW_N5_synthetic.mdi";
/// Имя файла с кириллицей, пробелами и скобками.
const char* const kCyrillicName = "Образец SrW N5 (синтетика).mdi";
/// Имя файла только со знаком «°».
const char* const kDegreeName = "Sample 1400 °C (N5).mdi";
/// Имя файла с кириллицей и знаком «°» вместе.
const char* const kMixedName = "SrW_relax_Co3O4_X=2_1400°C_16h_N5 (образец).mdi";

/// Единственный временный каталог на запуск тестов: создаётся один раз.
std::filesystem::path& tempRoot() {
  static std::filesystem::path root;
  if (root.empty()) {
    std::error_code code;
    std::filesystem::path base = std::filesystem::temp_directory_path(code);
    if (code) base = std::filesystem::path(".");
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    for (int attempt = 0; attempt < 1000; ++attempt) {
      const std::filesystem::path candidate =
          base / ("xrd_unicode_paths_" + std::to_string(stamp) + "_" +
                  std::to_string(attempt));
      if (std::filesystem::create_directory(candidate, code)) {
        root = candidate;
        break;
      }
    }
  }
  return root;
}

/// Удаляет временный каталог (в конце прогона).
void removeTempRoot() {
  std::error_code code;
  // Если тест сменил рабочий каталог на каталог внутри временного, вернуть
  // его назад: удалять текущий каталог нельзя (и следующий вызов
  // current_path() упадёт).
  const std::filesystem::path cwd = std::filesystem::current_path(code);
  if (!code && cwd.string().rfind(tempRoot().string(), 0) == 0) {
    std::filesystem::current_path(tempRoot().parent_path(), code);
  }
  std::filesystem::remove_all(tempRoot(), code);
}

/// Путь UTF-8 → путь файловой системы (на Windows — через UTF-16).
std::filesystem::path systemPath(const std::string& utf8_path) {
  return xrd::pathFromUtf8(utf8_path);
}

/// Записывает текст в файл по пути UTF-8. Возвращает false при ошибке.
bool writeTextFile(const std::string& utf8_path, const std::string& text) {
  std::ofstream out(systemPath(utf8_path), std::ios::binary | std::ios::trunc);
  if (!out) return false;
  out.write(text.data(), static_cast<std::streamsize>(text.size()));
  out.close();
  return true;
}

/// Читает файл целиком по пути UTF-8.
std::string readTextFile(const std::string& utf8_path) {
  std::ifstream in(systemPath(utf8_path), std::ios::binary);
  if (!in) return std::string();
  return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
}

/// Читает файл целиком по пути UTF-8 в виде байтов.
std::vector<std::uint8_t> readBytes(const std::string& utf8_path) {
  std::ifstream in(systemPath(utf8_path), std::ios::binary);
  std::vector<std::uint8_t> bytes;
  if (!in) return bytes;
  bytes.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  return bytes;
}

/// Создаёт каталог по пути UTF-8.
bool makeDirectory(const std::string& utf8_path) {
  std::error_code code;
  return std::filesystem::create_directories(systemPath(utf8_path), code);
}

/// Ожидаемая интенсивность точки i (та же формула, что в sampleMdi).
double expectedIntensity(std::size_t index, double start, double step) {
  const double angle = start + step * static_cast<double>(index);
  return 100.0 + 80.0 * std::sin(angle * 0.7) + 30.0 * std::cos(angle * 0.31) +
         static_cast<double>(index) * 0.01;
}

/// Текст файла .mdi в формате STOE: заголовок, по одной интенсивности в строке,
/// хвост «-1 0 0». Числа вычисляются по формуле, поэтому эталон известен.
std::string sampleMdi(std::size_t n_points, double start, double step,
                      double wavelength) {
  std::string text;
  char header[320];
  std::snprintf(header, sizeof(header),
                "File format: STOE .mdi\r\n"
                "Version: 1.0\r\n"
                "Sample: SrW N5\r\n"
                "Two theta range: %.3f %.3f deg\r\n"
                "Two theta step: %.3f deg\r\n"
                "Number of points: %zu\r\n"
                "Anode: cu %.5f\r\n"
                "Monochromator: ON\r\n",
                start, start + step * static_cast<double>(n_points - 1), step,
                n_points, wavelength);
  text += header;
  for (std::size_t i = 0; i < n_points; ++i) {
    const double value = expectedIntensity(i, start, step);
    char line[64];
    std::snprintf(line, sizeof(line), "%.6f\r\n", value);
    text += line;
  }
  text += "-1 0 0\r\n";
  return text;
}

/// Профиль, прочитанный ядром, и его эталонные массивы.
struct Loaded {
  xrd::ProfileRead read;
  std::vector<double> angles;
  std::vector<double> intensities;
};

/// Читает профиль по пути UTF-8 и запоминает массивы для точечного сравнения.
Loaded loadProfile(const std::string& utf8_path) {
  Loaded loaded;
  loaded.read = xrd::readProfileFile(utf8_path);
  loaded.angles = loaded.read.profile.two_theta_deg;
  loaded.intensities = loaded.read.profile.intensity;
  return loaded;
}

/// Сравнивает два массива ПОТОЧЕЧНО: расхождение даже в одной точке — провал.
bool arraysEqual(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() != b.size()) return false;
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (a[i] != b[i]) return false;
  }
  return true;
}

/// CRC-32 (как в PNG): таблица считается один раз.
std::uint32_t crc32(const std::uint8_t* data, std::size_t length) {
  static const std::vector<std::uint32_t> table = [] {
    std::vector<std::uint32_t> values(256, 0);
    for (std::uint32_t i = 0; i < 256; ++i) {
      std::uint32_t value = i;
      for (int bit = 0; bit < 8; ++bit) {
        value = (value & 1u) ? (0xEDB88320u ^ (value >> 1)) : (value >> 1);
      }
      values[i] = value;
    }
    return values;
  }();
  std::uint32_t crc = 0xFFFFFFFFu;
  for (std::size_t i = 0; i < length; ++i) {
    crc = table[(crc ^ data[i]) & 0xFFu] ^ (crc >> 8);
  }
  return crc ^ 0xFFFFFFFFu;
}

/// Контрольная сумма Адлера-32 (zlib).
std::uint32_t adler32(const std::vector<std::uint8_t>& data) {
  std::uint32_t a = 1;
  std::uint32_t b = 0;
  for (std::uint8_t byte : data) {
    a = (a + byte) % 65521u;
    b = (b + a) % 65521u;
  }
  return (b << 16) | a;
}

/// zlib-поток без сжатия (тип stored) — понимается любым декодером PNG.
std::vector<std::uint8_t> zlibStored(const std::vector<std::uint8_t>& raw) {
  std::vector<std::uint8_t> out;
  out.push_back(0x78);
  out.push_back(0x01);
  const std::size_t max_block = 65535;
  std::size_t offset = 0;
  do {
    const std::size_t chunk = std::min(max_block, raw.size() - offset);
    const bool last = (offset + chunk) >= raw.size();
    out.push_back(last ? 1u : 0u);
    const std::uint16_t length = static_cast<std::uint16_t>(chunk);
    out.push_back(static_cast<std::uint8_t>(length & 0xFFu));
    out.push_back(static_cast<std::uint8_t>((length >> 8) & 0xFFu));
    const std::uint16_t inverted = static_cast<std::uint16_t>(~length);
    out.push_back(static_cast<std::uint8_t>(inverted & 0xFFu));
    out.push_back(static_cast<std::uint8_t>((inverted >> 8) & 0xFFu));
    for (std::size_t i = 0; i < chunk; ++i) {
      out.push_back(raw[offset + i]);
    }
    offset += chunk;
  } while (offset < raw.size());
  const std::uint32_t sum = adler32(raw);
  out.push_back(static_cast<std::uint8_t>((sum >> 24) & 0xFFu));
  out.push_back(static_cast<std::uint8_t>((sum >> 16) & 0xFFu));
  out.push_back(static_cast<std::uint8_t>((sum >> 8) & 0xFFu));
  out.push_back(static_cast<std::uint8_t>(sum & 0xFFu));
  return out;
}

/// Добавляет chunk PNG (длина, тип, данные, CRC-32).
void appendChunk(std::vector<std::uint8_t>& out, const char type[4],
                 const std::vector<std::uint8_t>& data) {
  const std::uint32_t length = static_cast<std::uint32_t>(data.size());
  out.push_back(static_cast<std::uint8_t>((length >> 24) & 0xFFu));
  out.push_back(static_cast<std::uint8_t>((length >> 16) & 0xFFu));
  out.push_back(static_cast<std::uint8_t>((length >> 8) & 0xFFu));
  out.push_back(static_cast<std::uint8_t>(length & 0xFFu));
  const std::size_t crc_begin = out.size();
  for (int i = 0; i < 4; ++i) out.push_back(static_cast<std::uint8_t>(type[i]));
  for (std::uint8_t byte : data) out.push_back(byte);
  const std::uint32_t crc = crc32(out.data() + crc_begin, out.size() - crc_begin);
  out.push_back(static_cast<std::uint8_t>((crc >> 24) & 0xFFu));
  out.push_back(static_cast<std::uint8_t>((crc >> 16) & 0xFFu));
  out.push_back(static_cast<std::uint8_t>((crc >> 8) & 0xFFu));
  out.push_back(static_cast<std::uint8_t>(crc & 0xFFu));
}

/// Картинка PNG (8 бит, серая) по профилю: ось X — 2θ, ось Y — интенсивность.
std::vector<std::uint8_t> makePng(const std::vector<double>& intensities) {
  const std::uint32_t width = 96;
  const std::uint32_t height = 32;
  double max_value = 0.0;
  for (double value : intensities) max_value = std::max(max_value, value);
  if (!(max_value > 0.0)) max_value = 1.0;

  std::vector<std::uint8_t> raw;
  raw.reserve(static_cast<std::size_t>(width) * height * 2);
  for (std::uint32_t row = 0; row < height; ++row) {
    raw.push_back(0);  // фильтр строки: None
    for (std::uint32_t column = 0; column < width; ++column) {
      const std::size_t position =
          static_cast<std::size_t>(row) * width + column;
      std::size_t index = 0;
      if (!intensities.empty()) {
        index = position * intensities.size() /
                (static_cast<std::size_t>(width) * height);
        if (index >= intensities.size()) index = intensities.size() - 1;
      }
      const double value = intensities.empty() ? 0.0 : intensities[index];
      const double scaled = value / max_value * 255.0;
      raw.push_back(
          static_cast<std::uint8_t>(std::min(255.0, std::max(0.0, scaled))));
    }
  }

  std::vector<std::uint8_t> png;
  const std::uint8_t signature[8] = {0x89, 0x50, 0x4E, 0x47, 0x0D, 0x0A, 0x1A, 0x0A};
  for (std::uint8_t byte : signature) png.push_back(byte);

  std::vector<std::uint8_t> ihdr;
  const std::uint32_t values[2] = {width, height};
  for (std::uint32_t value : values) {
    ihdr.push_back(static_cast<std::uint8_t>((value >> 24) & 0xFFu));
    ihdr.push_back(static_cast<std::uint8_t>((value >> 16) & 0xFFu));
    ihdr.push_back(static_cast<std::uint8_t>((value >> 8) & 0xFFu));
    ihdr.push_back(static_cast<std::uint8_t>(value & 0xFFu));
  }
  ihdr.push_back(8);  // глубина бита
  ihdr.push_back(0);  // тип цвета: серый
  ihdr.push_back(0);  // сжатие: deflate
  ihdr.push_back(0);  // фильтр
  ihdr.push_back(0);  // без чередования
  appendChunk(png, "IHDR", ihdr);
  appendChunk(png, "IDAT", zlibStored(raw));
  appendChunk(png, "IEND", std::vector<std::uint8_t>());
  return png;
}

/// Записывает байты в файл по пути UTF-8.
bool writeBytes(const std::string& utf8_path, const std::vector<std::uint8_t>& bytes) {
  std::ofstream out(systemPath(utf8_path), std::ios::binary | std::ios::trunc);
  if (!out) return false;
  if (!bytes.empty()) {
    out.write(reinterpret_cast<const char*>(bytes.data()),
              static_cast<std::streamsize>(bytes.size()));
  }
  out.close();
  return true;
}

}  // namespace

TEST(unicode_paths_read_same_file_under_four_names) {
  const std::string root = tempRoot().string();
  const std::string content = sampleMdi(4501, 5.0, 0.02, 1.54184);

  // Эталон: ASCII-путь.
  const std::string ascii_dir = root + "/" + kAsciiDir;
  REQUIRE(makeDirectory(ascii_dir));
  const std::string ascii_path = ascii_dir + "/" + kAsciiName;
  REQUIRE(writeTextFile(ascii_path, content));

  const Loaded reference = loadProfile(ascii_path);
  REQUIRE(reference.read.error.empty());
  REQUIRE(reference.angles.size() == static_cast<std::size_t>(4501));
  REQUIRE(reference.intensities.size() == static_cast<std::size_t>(4501));
  // Эталон совпадает с формулой, по которой файл записан.
  for (std::size_t i = 0; i < reference.angles.size(); ++i) {
    // Углы ядро считает как start + step·i — совпадение точное.
    REQUIRE(reference.angles[i] == 5.0 + 0.02 * static_cast<double>(i));
    // Интенсивности записаны в файл с шестью знаками после запятой,
    // поэтому сравнение идёт с допуском на округление.
    CHECK_NEAR(reference.intensities[i], expectedIntensity(i, 5.0, 0.02), 1e-6);
  }
  CHECK(reference.read.profile.has_tail);
  CHECK_EQ(reference.read.profile.size(), static_cast<std::size_t>(4501));

  // Три других варианта имени: кириллица, «°», кириллица вместе с «°».
  struct Variant {
    const char* directory;
    const char* name;
  };
  const Variant variants[3] = {
      {kCyrillicDir, kCyrillicName},
      {kDegreeDir, kDegreeName},
      {kMixedDir, kMixedName},
  };
  for (const Variant& variant : variants) {
    const std::string directory = root + "/" + variant.directory;
    REQUIRE(makeDirectory(directory));
    const std::string path = directory + "/" + variant.name;
    std::error_code code;
    std::filesystem::copy_file(systemPath(ascii_path), systemPath(path),
                               std::filesystem::copy_options::overwrite_existing, code);
    REQUIRE(!code);
    REQUIRE(std::filesystem::exists(systemPath(path)));

    const Loaded loaded = loadProfile(path);
    REQUIRE(loaded.read.error.empty());
    CHECK_STR_EQ(loaded.read.profile.source_kind, std::string("mdi"));
    CHECK_STR_EQ(loaded.read.profile.source_path, path);
    // ПОТОЧЕЧНОЕ совпадение с эталоном: углы и интенсивности.
    CHECK(arraysEqual(reference.angles, loaded.angles));
    CHECK(arraysEqual(reference.intensities, loaded.intensities));
    if (!arraysEqual(reference.angles, loaded.angles)) {
      CHECK_EQ(loaded.angles.size(), reference.angles.size());
    }
    if (!arraysEqual(reference.intensities, loaded.intensities)) {
      CHECK_EQ(loaded.intensities.size(), reference.intensities.size());
    }
  }

  // Путь из аргументов ядра (UTF-8) тоже указывает на существующий файл.
  const std::filesystem::path resolved = xrd::existingPath(ascii_path);
  CHECK(std::filesystem::exists(resolved));

  removeTempRoot();
}

TEST(unicode_paths_read_from_another_working_directory) {
  const std::string root = tempRoot().string();
  const std::string directory = root + "/" + kMixedDir;
  REQUIRE(makeDirectory(directory));
  const std::string path = directory + "/" + kMixedName;
  REQUIRE(writeTextFile(path, sampleMdi(451, 5.0, 0.02, 1.54184)));

  const Loaded reference = loadProfile(path);
  REQUIRE(reference.read.error.empty());

  // Рабочая директория — другая папка с кириллицей и скобками.
  const std::string work = root + "/" + kWorkDir;
  REQUIRE(makeDirectory(work));
  const std::filesystem::path previous = std::filesystem::current_path();
  // Рабочий каталог задаётся через UTF-16: узкий путь на Windows
  // трактуется как ANSI, и кириллица в нём теряется — каталог не находится.
  const std::filesystem::path work_path = systemPath(work);
  std::filesystem::current_path(work_path);
  REQUIRE(std::filesystem::current_path() == work_path);

  // Абсолютный путь из другой директории.
  const Loaded absolute = loadProfile(path);
  CHECK(absolute.read.error.empty());
  CHECK(arraysEqual(reference.angles, absolute.angles));
  CHECK(arraysEqual(reference.intensities, absolute.intensities));

  // Относительный путь из той же директории.
  const std::string relative = std::string("../") + kMixedDir + "/" + kMixedName;
  const Loaded relative_loaded = loadProfile(relative);
  CHECK(relative_loaded.read.error.empty());
  CHECK(arraysEqual(reference.angles, relative_loaded.angles));
  CHECK(arraysEqual(reference.intensities, relative_loaded.intensities));

  std::error_code code;
  std::filesystem::current_path(previous, code);
  CHECK(!code);

  removeTempRoot();
}

TEST(unicode_paths_export_json_csv_png_into_cyrillic_directory) {
  const std::string root = tempRoot().string();
  const std::string source_dir = root + "/" + kAsciiDir;
  REQUIRE(makeDirectory(source_dir));
  const std::string source = source_dir + "/" + kAsciiName;
  REQUIRE(writeTextFile(source, sampleMdi(1201, 5.0, 0.02, 1.54184)));

  const Loaded profile = loadProfile(source);
  REQUIRE(profile.read.error.empty());
  REQUIRE(profile.angles.size() == static_cast<std::size_t>(1201));

  // Каталог экспорта: кириллица, «°», пробелы и скобки.
  const std::string export_dir = root + "/" + kCyrillicDir + " ° (экспорт)";
  REQUIRE(makeDirectory(export_dir));

  // --- JSON ---------------------------------------------------------------
  const std::string json_path = export_dir + "/профиль (JSON).json";
  xrd::Json root_json = xrd::Json::object();
  root_json.set("n_points",
                xrd::Json::integer(static_cast<long long>(profile.angles.size())));
  xrd::Json angles = xrd::Json::array();
  xrd::Json intensities = xrd::Json::array();
  for (std::size_t i = 0; i < profile.angles.size(); ++i) {
    angles.push(xrd::Json::number(profile.angles[i]));
    intensities.push(xrd::Json::number(profile.intensities[i]));
  }
  root_json.set("two_theta_deg", angles);
  root_json.set("intensity", intensities);
  REQUIRE(writeTextFile(json_path, root_json.dump(2) + "\n"));
  REQUIRE(std::filesystem::exists(systemPath(json_path)));

  const std::string json_text = readTextFile(json_path);
  CHECK(!json_text.empty());
  std::string json_error;
  const xrd::Json parsed = xrd::Json::parse(json_text, &json_error);
  CHECK(json_error.empty());
  CHECK(parsed.isObject());
  CHECK_EQ(parsed["n_points"].asInt(), static_cast<long long>(1201));
  REQUIRE(parsed["two_theta_deg"].size() == profile.angles.size());
  REQUIRE(parsed["intensity"].size() == profile.intensities.size());
  for (std::size_t i = 0; i < profile.angles.size(); ++i) {
    REQUIRE(parsed["two_theta_deg"].at(i).asNumber() == profile.angles[i]);
    REQUIRE(parsed["intensity"].at(i).asNumber() == profile.intensities[i]);
  }

  // --- CSV ----------------------------------------------------------------
  const std::string csv_path = export_dir + "/профиль (CSV).csv";
  std::vector<std::string> header;
  header.push_back("two_theta_deg");
  header.push_back("intensity");
  std::vector<std::vector<std::string>> rows;
  for (std::size_t i = 0; i < profile.angles.size(); ++i) {
    char angle[64];
    char intensity[64];
    std::snprintf(angle, sizeof(angle), "%.6f", profile.angles[i]);
    std::snprintf(intensity, sizeof(intensity), "%.6f", profile.intensities[i]);
    rows.push_back({std::string(angle), std::string(intensity)});
  }
  bool csv_ok = true;
  try {
    xrd::writeCsvFile(csv_path, header, rows);
  } catch (const std::exception&) {
    csv_ok = false;
  }
  CHECK(csv_ok);
  REQUIRE(std::filesystem::exists(systemPath(csv_path)));
  const std::string csv_text = readTextFile(csv_path);
  CHECK(!csv_text.empty());
  const std::vector<std::vector<std::string>> csv_rows = xrd::readCsvRows(csv_text);
  CHECK_EQ(csv_rows.size(), static_cast<std::size_t>(1201));
  CHECK_STR_EQ(xrd::readCsvHeader(csv_text)[0], std::string("two_theta_deg"));
  if (csv_rows.size() == static_cast<std::size_t>(1201)) {
    CHECK_STR_EQ(csv_rows.front()[0], "5.000000");
    CHECK_STR_EQ(csv_rows.back()[0], "29.000000");
  }

  // --- PNG ----------------------------------------------------------------
  const std::string png_path = export_dir + "/профиль (PNG).png";
  const std::vector<std::uint8_t> png = makePng(profile.intensities);
  REQUIRE(!png.empty());
  REQUIRE(writeBytes(png_path, png));
  REQUIRE(std::filesystem::exists(systemPath(png_path)));

  const std::vector<std::uint8_t> written = readBytes(png_path);
  REQUIRE(written.size() == png.size());
  bool identical = written.size() == png.size();
  for (std::size_t i = 0; identical && i < written.size(); ++i) {
    identical = written[i] == png[i];
  }
  CHECK(identical);

  // Структура PNG: сигнатура, IHDR с верными размерами, IDAT, IEND, CRC-32.
  REQUIRE(written.size() > 8);
  const std::uint8_t expected_signature[8] = {0x89, 0x50, 0x4E, 0x47,
                                               0x0D, 0x0A, 0x1A, 0x0A};
  for (std::size_t i = 0; i < 8; ++i) {
    REQUIRE(written[i] == expected_signature[i]);
  }
  std::size_t offset = 8;
  bool seen_ihdr = false;
  bool seen_idat = false;
  bool seen_iend = false;
  while (offset + 8 <= written.size()) {
    const std::uint32_t length =
        (static_cast<std::uint32_t>(written[offset]) << 24) |
        (static_cast<std::uint32_t>(written[offset + 1]) << 16) |
        (static_cast<std::uint32_t>(written[offset + 2]) << 8) |
        static_cast<std::uint32_t>(written[offset + 3]);
    const std::string type(reinterpret_cast<const char*>(&written[offset + 4]), 4);
    REQUIRE(offset + 12 + length <= written.size());
    const std::uint32_t stored_crc =
        (static_cast<std::uint32_t>(written[offset + 8 + length]) << 24) |
        (static_cast<std::uint32_t>(written[offset + 9 + length]) << 16) |
        (static_cast<std::uint32_t>(written[offset + 10 + length]) << 8) |
        static_cast<std::uint32_t>(written[offset + 11 + length]);
    const std::uint32_t computed_crc = crc32(&written[offset + 4], length + 4);
    CHECK(stored_crc == computed_crc);
    if (type == "IHDR") {
      seen_ihdr = true;
      REQUIRE(length == 13);
      const std::uint32_t width =
          (static_cast<std::uint32_t>(written[offset + 8]) << 24) |
          (static_cast<std::uint32_t>(written[offset + 9]) << 16) |
          (static_cast<std::uint32_t>(written[offset + 10]) << 8) |
          static_cast<std::uint32_t>(written[offset + 11]);
      const std::uint32_t height =
          (static_cast<std::uint32_t>(written[offset + 12]) << 24) |
          (static_cast<std::uint32_t>(written[offset + 13]) << 16) |
          (static_cast<std::uint32_t>(written[offset + 14]) << 8) |
          static_cast<std::uint32_t>(written[offset + 15]);
      CHECK_EQ(width, 96u);
      CHECK_EQ(height, 32u);
    } else if (type == "IDAT") {
      seen_idat = true;
      REQUIRE(length > 2);
      // zlib-заголовок и контрольная сумма Адлера в конце потока.
      CHECK_EQ(written[offset + 8], 0x78);
      const std::size_t adler_at = offset + 8 + length - 4;
      const std::uint32_t stored_adler =
          (static_cast<std::uint32_t>(written[adler_at]) << 24) |
          (static_cast<std::uint32_t>(written[adler_at + 1]) << 16) |
          (static_cast<std::uint32_t>(written[adler_at + 2]) << 8) |
          static_cast<std::uint32_t>(written[adler_at + 3]);
      CHECK(stored_adler != 0u);
    } else if (type == "IEND") {
      seen_iend = true;
      CHECK_EQ(length, 0u);
    }
    offset += 12 + length;
  }
  CHECK(seen_ihdr);
  CHECK(seen_idat);
  CHECK(seen_iend);
  CHECK_EQ(offset, written.size());

  removeTempRoot();
}
