#include "xrd/args.hpp"
#include "xrd/profile.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace xrd {

/// Число пи: своя константа, чтобы код собирался и при строгом стандарте
/// C++17 без расширений GNU (M_PI там не определён).
constexpr double kPi = 3.14159265358979323846;
namespace {

/// Разбор числа из строки (разделитель — запятая или точка).
bool parseDouble(const std::string& text, double& value) {
  std::string s = text;
  for (char& ch : s) {
    if (ch == ',') ch = '.';
  }
  try {
    size_t used = 0;
    const double parsed = std::stod(s, &used);
    if (used == 0 || used > s.size()) return false;
    if (!std::isfinite(parsed)) return false;
    value = parsed;
    return true;
  } catch (...) {
    return false;
  }
}

std::string trim(const std::string& text) {
  const char* spaces = " \t\r\n";
  const size_t begin = text.find_first_not_of(spaces);
  if (begin == std::string::npos) return std::string();
  const size_t end = text.find_last_not_of(spaces);
  return text.substr(begin, end - begin + 1);
}

std::string lower(std::string text) {
  for (char& ch : text) {
    if (ch >= 'A' && ch <= 'Z') ch = static_cast<char>(ch - 'A' + 'a');
  }
  return text;
}

std::vector<std::string> splitTokens(const std::string& line) {
  std::vector<std::string> tokens;
  std::string current;
  for (const char ch : line) {
    if (ch == ' ' || ch == '\t' || ch == ',' || ch == ';') {
      if (!current.empty()) {
        tokens.push_back(current);
        current.clear();
      }
    } else {
      current.push_back(ch);
    }
  }
  if (!current.empty()) tokens.push_back(current);
  return tokens;
}

/// Строгий разбор числа: запятая десятичным разделителем не поддерживается.
/// Используется std::from_chars — он заметно быстрее std::stod (последний
/// работает через локаль и бросает исключения) и не зависит от настроек
/// локали.
bool parseDoubleStrict(const std::string& text, double& value) {
  if (text.empty()) return false;
  double parsed = 0.0;
  const char* begin = text.data();
  const char* end = begin + text.size();
  const std::from_chars_result result = std::from_chars(begin, end, parsed);
  if (result.ec != std::errc() || result.ptr != end) return false;
  if (!std::isfinite(parsed)) return false;
  value = parsed;
  return true;
}

/// Разбивает строку по пробельным символам (без запятых и точек с запятой).
std::vector<std::string> splitWhitespace(const std::string& line) {
  std::vector<std::string> tokens;
  std::string current;
  for (const char ch : line) {
    if (ch == ' ' || ch == '\t' || ch == '\r') {
      if (!current.empty()) {
        tokens.push_back(current);
        current.clear();
      }
    } else {
      current.push_back(ch);
    }
  }
  if (!current.empty()) tokens.push_back(current);
  return tokens;
}

/// Извлекает из строки все числа подряд (знак, точка, экспонента).
std::vector<double> extractNumbers(const std::string& text) {
  std::vector<double> result;
  std::size_t i = 0;
  while (i < text.size()) {
    const char ch = text[i];
    bool starts = (ch >= '0' && ch <= '9') || ch == '.';
    if (!starts && (ch == '-' || ch == '+') && i + 1 < text.size()) {
      const char next = text[i + 1];
      starts = (next >= '0' && next <= '9') || next == '.';
    }
    if (!starts) {
      ++i;
      continue;
    }
    double value = 0.0;
    std::size_t used = 0;
    try {
      value = std::stod(text.substr(i), &used);
    } catch (...) {
      ++i;
      continue;
    }
    if (used == 0 || !std::isfinite(value)) {
      ++i;
      continue;
    }
    result.push_back(value);
    i += used;
  }
  return result;
}

/// Приводит ключ заголовка к каноническому виду: нижний регистр, буквы и цифры,
/// остальные символы — пробелы, повторные пробелы схлопываются.
std::string normalizeKey(const std::string& text) {
  std::string result;
  for (const char ch : lower(text)) {
    const bool alnum = (ch >= 'a' && ch <= 'z') || (ch >= '0' && ch <= '9');
    result.push_back(alnum ? ch : ' ');
  }
  std::string collapsed;
  bool space = false;
  for (const char ch : result) {
    if (ch == ' ') {
      space = true;
      continue;
    }
    if (space && !collapsed.empty()) collapsed.push_back(' ');
    space = false;
    collapsed.push_back(ch);
  }
  return collapsed;
}

/// Делит строку заголовка на ключ и значение: по «:», «=» или пробелу.
bool splitKeyValue(const std::string& line, std::string& key, std::string& value) {
  std::size_t pos = line.find(':');
  if (pos == std::string::npos) pos = line.find('=');
  if (pos != std::string::npos) {
    key = trim(line.substr(0, pos));
    value = trim(line.substr(pos + 1));
    return !key.empty();
  }
  pos = line.find_first_of(" \t");
  if (pos == std::string::npos) {
    key = trim(line);
    value.clear();
    return !key.empty();
  }
  key = trim(line.substr(0, pos));
  value = trim(line.substr(pos + 1));
  return !key.empty();
}

/// Таблицы канонических полей заголовка .mdi и их синонимов.
const std::vector<std::pair<std::string, std::vector<std::string>>>& headerTables() {
  static const std::vector<std::pair<std::string, std::vector<std::string>>> tables = {
      {"two_theta_range",
       {"two theta range", "2theta range", "twotheta range", "2th range",
        "two theta limits", "theta range", "scan range", "range", "two theta", "2theta"}},
      {"two_theta_start",
       {"two theta start", "2theta start", "twotheta start", "two theta start angle",
        "2th start", "theta start", "scan start", "start angle", "start", "from"}},
      {"two_theta_end",
       {"two theta end", "2theta end", "twotheta end", "two theta end angle", "2th end",
        "theta end", "scan end", "end angle", "end", "stop angle", "stop", "to"}},
      {"two_theta_step",
       {"two theta step", "2theta step", "twotheta step", "two theta step size", "2th step",
        "theta step", "scan step", "step size", "step", "increment", "delta"}},
      {"n_points",
       {"number of points", "number of data points", "n points", "npoints", "points",
        "data points", "scan points", "number of scan points", "number of values",
        "count", "n"}},
      {"anode",
       {"anode", "anode material", "x ray anode", "source", "x ray source", "xray source",
        "tube", "tube anode", "radiation source", "radiation", "target", "target material"}},
      {"wavelength",
       {"wavelength", "wave length", "lambda", "k alpha", "kalpha", "k alpha 1", "kalpha1",
        "characteristic wavelength", "x ray wavelength", "xray wavelength", "wavelength a",
        "wavelength angstrom", "lambda a", "lambda angstrom"}},
      {"monochromator",
       {"monochromator", "mono", "monochromator status", "monochromator state"}},
      {"file_format", {"file format", "format", "format type", "file type"}},
      {"version", {"version", "file version", "format version"}},
      {"sample", {"sample", "sample name", "sample id", "specimen", "specimen name", "title"}},
  };
  return tables;
}

/// Ищет каноническое имя поля по точному совпадению нормализованного ключа.
std::string lookupCanonical(const std::string& normalized) {
  const auto& tables = headerTables();
  for (std::size_t i = 0; i < tables.size(); ++i) {
    const std::vector<std::string>& synonyms = tables[i].second;
    for (std::size_t j = 0; j < synonyms.size(); ++j) {
      if (normalizeKey(synonyms[j]) == normalized) return tables[i].first;
    }
  }
  return std::string();
}

/// Ищет каноническое имя поля по началу нормализованного ключа (самый длинный
/// совпавший синоним выигрывает).
std::string matchCanonicalPrefix(const std::string& normalized) {
  const auto& tables = headerTables();
  std::string best;
  std::size_t best_length = 0;
  for (std::size_t i = 0; i < tables.size(); ++i) {
    const std::vector<std::string>& synonyms = tables[i].second;
    for (std::size_t j = 0; j < synonyms.size(); ++j) {
      const std::string key = normalizeKey(synonyms[j]);
      if (key.size() <= best_length) continue;
      if (normalized.size() < key.size()) continue;
      if (normalized.compare(0, key.size(), key) != 0) continue;
      if (normalized.size() > key.size() && normalized[key.size()] != ' ') continue;
      best = tables[i].first;
      best_length = key.size();
    }
  }
  return best;
}

/// Символ анода: короткая последовательность букв (cu, co, cr, fe, mo …).
bool looksLikeAnodeSymbol(const std::string& key) {
  if (key.empty() || key.size() > 4) return false;
  for (const char ch : key) {
    if (ch < 'a' || ch > 'z') return false;
  }
  return true;
}

/// Число для сообщения без лишних нулей.
std::string formatNumber(double value) {
  std::ostringstream out;
  out.setf(std::ios::fixed, std::ios::floatfield);
  out.precision(6);
  out << value;
  return out.str();
}

/// Токен состоит только из букв и похож на символ анода (cu, co, mo …).
bool isAnodeToken(const std::string& token) {
  if (token.empty() || token.size() > 4) return false;
  for (const char ch : token) {
    const char low = (ch >= 'A' && ch <= 'Z') ? static_cast<char>(ch - 'A' + 'a') : ch;
    if (low < 'a' || low > 'z') return false;
  }
  return true;
}

/// Позиционная строка параметров .mdi:
/// «005.000  0.0200  1 cu 1.54184 095.000     4501».
/// Признак — ровно один буквенный токен (символ анода) и не меньше пяти чисел.
bool isPositionalParamLine(const std::string& line) {
  const std::string trimmed = trim(line);
  if (trimmed.empty()) return false;
  const std::vector<std::string> tokens = splitWhitespace(trimmed);
  if (tokens.size() < 6) return false;
  std::size_t numbers = 0;
  std::size_t anodes = 0;
  for (const std::string& token : tokens) {
    double probe = 0.0;
    if (parseDoubleStrict(token, probe)) {
      ++numbers;
      continue;
    }
    if (!isAnodeToken(token)) return false;
    ++anodes;
  }
  return anodes == 1 && numbers >= 5;
}

/// Есть ли в первых строках файла позиционная строка параметров.
bool looksLikePositionalMdi(const std::string& content) {
  std::size_t position = 0;
  for (std::size_t line_index = 0; line_index < 40 && position < content.size(); ++line_index) {
    const std::size_t newline = content.find('\n', position);
    const std::string line = (newline == std::string::npos)
                                 ? content.substr(position)
                                 : content.substr(position, newline - position);
    if (isPositionalParamLine(line)) return true;
    if (newline == std::string::npos) break;
    position = newline + 1;
  }
  return false;
}

/// Границы очередного числового токена в тексте (в пределах limit).
///
/// Токен начинается с цифры, точки или знака (за знаком — цифра или точка) и
/// продолжается цифрами, точкой и экспонентой. Служебный текст («end of
/// measurement») числом не считается. Слипшиеся поля без разделителя («178.192.»)
/// остаются одним токеном и не разбираются — об этом сообщает ошибка чтения
/// с указанием номера значения.
bool nextNumberSpan(const std::string& text, std::size_t limit, std::size_t& pos,
                    std::size_t& begin, std::size_t& end) {
  while (pos < limit) {
    const char ch = text[pos];
    const bool digit = (ch >= '0' && ch <= '9');
    bool starts = digit || ch == '.';
    if (!starts && (ch == '-' || ch == '+')) {
      const std::size_t next = pos + 1;
      starts = next < limit &&
               ((text[next] >= '0' && text[next] <= '9') || text[next] == '.');
    }
    if (!starts) {
      ++pos;
      continue;
    }
    begin = pos;
    std::size_t j = pos;
    while (j < limit) {
      const char c = text[j];
      if ((c >= '0' && c <= '9') || c == '.') {
        ++j;
        continue;
      }
      // Знак в начале числа («-1.», «+5.»).
      if ((c == '-' || c == '+') && j == begin) {
        ++j;
        continue;
      }
      if ((c == '-' || c == '+') && j > begin && (text[j - 1] == 'e' || text[j - 1] == 'E')) {
        ++j;
        continue;
      }
      if (c == 'e' || c == 'E') {
        ++j;
        continue;
      }
      break;
    }
    end = j;
    pos = j;
    return true;
  }
  return false;
}

/// Числовой токен потока значений: текст и номер строки, на которой он стоит.
struct NumberToken {
  std::string text;
  std::size_t line = 0;  ///< номер строки внутри переданного текста (с нуля)
};

/// Числовые токены потока значений: поля фиксированной ширины, разделённые
/// пробелами. Переносы строк на разбор не влияют: значения читаются подряд.
std::vector<NumberToken> scanNumberTokens(const std::string& text) {
  std::vector<NumberToken> tokens;
  std::size_t line = 0;
  std::size_t pos = 0;
  while (pos <= text.size()) {
    const std::size_t newline = text.find('\n', pos);
    const std::size_t line_end = (newline == std::string::npos) ? text.size() : newline;
    std::size_t local = pos;
    std::size_t begin = 0;
    std::size_t end = 0;
    while (nextNumberSpan(text, line_end, local, begin, end)) {
      tokens.push_back(NumberToken{text.substr(begin, end - begin), line});
    }
    if (newline == std::string::npos) break;
    pos = newline + 1;
    ++line;
  }
  return tokens;
}

/// Все числовые подстроки строки (текстом, без преобразования в число).
/// Нужны, чтобы по записи значения определить точность его записи.
std::vector<std::string> extractNumberTexts(const std::string& text) {
  std::vector<std::string> result;
  std::size_t pos = 0;
  std::size_t begin = 0;
  std::size_t end = 0;
  while (nextNumberSpan(text, text.size(), pos, begin, end)) {
    result.push_back(text.substr(begin, end - begin));
  }
  return result;
}
}  // namespace

double mdiRecordingTolerance(const std::string& text, double value) {
  // Экспоненциальная запись: погрешность считается относительной.
  if (text.find_first_of("eE") != std::string::npos) {
    return 1e-6 * std::fabs(value) + 1e-12;
  }
  const std::size_t dot = text.find('.');
  if (dot == std::string::npos) {
    // Запись без дробной части: половина единицы последнего разряда.
    return 0.5;
  }
  std::size_t digits = 0;
  for (std::size_t i = dot + 1; i < text.size() && text[i] >= '0' && text[i] <= '9'; ++i) {
    ++digits;
  }
  double scale = 1.0;
  for (std::size_t i = 0; i < digits; ++i) scale *= 0.1;
  return 0.5 * scale;
}

MdiHeaderConsistency checkMdiHeaderConsistency(const std::string& start_text,
                                                const std::string& step_text,
                                                const std::string& end_text,
                                                std::size_t declared_points) {
  MdiHeaderConsistency result;
  double start = 0.0;
  double step = 0.0;
  double end = 0.0;
  if (!parseDoubleStrict(start_text, start) || !parseDoubleStrict(step_text, step) ||
      !parseDoubleStrict(end_text, end)) {
    result.error = "параметры заголовка не разобраны как числа: начало «" + start_text +
                   "», шаг «" + step_text + "», конец «" + end_text + "»";
    return result;
  }
  if (step <= 0.0) {
    result.error = "шаг 2theta должен быть положительным, в заголовке " + formatNumber(step);
    return result;
  }
  const double tol_start = mdiRecordingTolerance(start_text, start);
  const double tol_end = mdiRecordingTolerance(end_text, end);
  const double tol_step = mdiRecordingTolerance(step_text, step);
  const double intervals =
      declared_points > 0 ? static_cast<double>(declared_points - 1) : 0.0;
  result.last_point_deg = start + intervals * step;
  result.expected_points_raw = (end - start) / step + 1.0;
  result.expected_points =
      static_cast<std::size_t>(std::floor(result.expected_points_raw + 0.5));
  // Допуск: половина младшего разряда каждого записанного значения плюс
  // накопленная погрешность шага на всём интервале (start + (N−1)·step).
  result.tolerance_deg = tol_start + tol_end + intervals * tol_step;
  result.tolerance_points = 0.5 + result.tolerance_deg / step;
  const double delta_points =
      std::fabs(result.expected_points_raw - static_cast<double>(declared_points));
  const double delta_deg = std::fabs(result.last_point_deg - end);
  if (delta_deg > result.tolerance_deg) {
    result.error = "заголовок несогласован — диапазон " + formatNumber(start) + "–" +
                   formatNumber(end) + " с шагом " + formatNumber(step) + " даёт " +
                   std::to_string(result.expected_points) + " точек (последняя точка " +
                   formatNumber(result.last_point_deg) + "°, допуск по точности записи ±" +
                   formatNumber(result.tolerance_deg) + "°), а заявлено " +
                   std::to_string(declared_points);
    return result;
  }
  result.consistent = true;
  if (delta_points > 0.5) {
    result.warning = "заголовок: диапазон " + formatNumber(start) + "–" + formatNumber(end) +
                     " с шагом " + formatNumber(step) + " даёт " +
                     std::to_string(result.expected_points) + " точек, заявлено " +
                     std::to_string(declared_points) +
                     " — расхождение в пределах точности записи (допуск ±" +
                     formatNumber(result.tolerance_points) + " точек)";
  }
  return result;
}

double Profile::two_theta_min() const {
  if (two_theta_deg.empty()) return 0.0;
  return *std::min_element(two_theta_deg.begin(), two_theta_deg.end());
}

double Profile::two_theta_max() const {
  if (two_theta_deg.empty()) return 0.0;
  return *std::max_element(two_theta_deg.begin(), two_theta_deg.end());
}

double Profile::step_mean() const {
  if (two_theta_deg.size() < 2) return 0.0;
  return (two_theta_deg.back() - two_theta_deg.front()) /
         static_cast<double>(two_theta_deg.size() - 1);
}

double Profile::grid_deviation() const {
  if (two_theta_deg.size() < 3) return 0.0;
  const double mean = step_mean();
  if (mean <= 0.0) return 0.0;
  double worst = 0.0;
  for (size_t i = 1; i < two_theta_deg.size(); ++i) {
    worst = std::max(worst, std::fabs(two_theta_deg[i] - two_theta_deg[i - 1] - mean));
  }
  return worst;
}

std::optional<double> Profile::wavelength_A() const {
  if (spectrum.empty()) return std::nullopt;
  return spectrum.front().wavelength_A;
}

/// Читает .mdi с позиционным заголовком: строка параметров, затем числовой
/// поток до заявленного числа точек; хвост отделяется по количеству значений.
/// В одной строке тела может быть несколько интенсивностей.
ProfileRead readMdiPositional(const std::string& path) {
  ProfileRead result;
  std::ifstream stream(xrd::existingPath(path), std::ios::binary);
  if (!stream) {
    result.error = "не удалось прочитать файл (" + path + ")";
    return result;
  }
  std::string content;
  stream.seekg(0, std::ios::end);
  const std::streamoff size = stream.tellg();
  stream.seekg(0, std::ios::beg);
  if (size > 0) {
    content.resize(static_cast<std::size_t>(size));
    stream.read(&content[0], size);
    content.resize(static_cast<std::size_t>(stream.gcount()));
  }

  // Строки файла: CRLF, LF и одиночный CR приводятся к одному переводу строки.
  std::vector<std::string> lines;
  {
    std::string current;
    for (std::size_t i = 0; i < content.size(); ++i) {
      const char ch = content[i];
      if (ch == '\r') {
        lines.push_back(current);
        current.clear();
        if (i + 1 < content.size() && content[i + 1] == '\n') ++i;
        continue;
      }
      if (ch == '\n') {
        lines.push_back(current);
        current.clear();
        continue;
      }
      current.push_back(ch);
    }
    if (!current.empty()) lines.push_back(current);
  }

  std::size_t param_index = lines.size();
  for (std::size_t i = 0; i < lines.size(); ++i) {
    if (isPositionalParamLine(lines[i])) {
      param_index = i;
      break;
    }
  }
  if (param_index == lines.size()) {
    result.error = "в файле не найдена позиционная строка параметров .mdi";
    return result;
  }

  Profile profile;
  profile.source_path = path;
  profile.source_kind = "mdi";
  profile.sample_id = path;

  // Исходный заголовок: всё до строки параметров включительно.
  for (std::size_t i = 0; i <= param_index; ++i) {
    const std::string trimmed = trim(lines[i]);
    if (!trimmed.empty()) profile.header_lines.push_back(trimmed);
  }

  // Приборные метаданные из свободного текста (дата, напряжение и ток, щели,
  // монохроматор). Неразобранное сохраняется как исходная строка заголовка.
  for (std::size_t i = 0; i < param_index; ++i) {
    const std::string text = trim(lines[i]);
    if (text.empty()) continue;
    const std::vector<std::string> tokens = splitWhitespace(text);
    for (std::size_t t = 0; t < tokens.size(); ++t) {
      const std::string low = lower(tokens[t]);
      if (low.find("monochromator") != std::string::npos) {
        const std::string state = (t + 1 < tokens.size()) ? lower(tokens[t + 1]) : std::string();
        if (state == "on") {
          profile.monochromator = true;
          profile.header_fields["monochromator"] = "ON";
        } else if (state == "off") {
          profile.monochromator = false;
          profile.header_fields["monochromator"] = "OFF";
        }
        continue;
      }
      if (low.find("kv") != std::string::npos && low.find("ma") != std::string::npos) {
        profile.header_fields["voltage_current"] = tokens[t];
        continue;
      }
      if (low.rfind("slit", 0) == 0) {
        profile.header_fields["slit"] = tokens[t];
        continue;
      }
      if (tokens[t].size() == 8 && tokens[t][2] == '/' && tokens[t][5] == '/') {
        profile.header_fields["date"] = tokens[t];
        continue;
      }
      if (low == "ts-td" && t + 1 < tokens.size()) {
        profile.header_fields["ts_td"] = tokens[t] + " " + tokens[t + 1];
        continue;
      }
    }
  }

  // Параметры сканирования: числа до символа анода — начало и шаг,
  // после — длина волны, конец диапазона и число точек. Тексты значений
  // сохраняются: по ним определяется точность записи, а по ней — допуск
  // при сверке заголовка.
  const std::vector<std::string> param_tokens = splitWhitespace(trim(lines[param_index]));
  std::vector<std::string> before_text;
  std::vector<std::string> after_text;
  std::string anode;
  bool seen_anode = false;
  for (const std::string& token : param_tokens) {
    double value = 0.0;
    if (parseDoubleStrict(token, value)) {
      (seen_anode ? after_text : before_text).push_back(token);
    } else if (isAnodeToken(token) && !seen_anode) {
      anode = lower(token);
      seen_anode = true;
    }
  }
  if (before_text.size() < 2 || after_text.size() < 3) {
    result.error = "позиционная строка параметров разобрана не полностью: «" +
                   trim(lines[param_index]) + "»";
    return result;
  }
  const std::string start_text = before_text[0];
  const std::string step_text = before_text[1];
  const std::string end_text = after_text[1];
  double start = 0.0;
  double step = 0.0;
  double wavelength = 0.0;
  double end = 0.0;
  double declared_raw = 0.0;
  parseDoubleStrict(start_text, start);
  parseDoubleStrict(step_text, step);
  parseDoubleStrict(after_text[0], wavelength);
  parseDoubleStrict(end_text, end);
  parseDoubleStrict(after_text[2], declared_raw);
  if (step <= 0.0) {
    result.error = "шаг 2theta должен быть положительным, в строке параметров «" +
                   trim(lines[param_index]) + "»";
    return result;
  }
  if (std::fabs(declared_raw - std::floor(declared_raw + 0.5)) > 1e-9) {
    result.error = "заявленное число точек не целое (" + formatNumber(declared_raw) + ")";
    return result;
  }
  const std::size_t declared = static_cast<std::size_t>(std::floor(declared_raw + 0.5));
  profile.declared_n_points = declared;
  profile.anode = anode;
  profile.header_fields["two_theta_start"] = formatNumber(start);
  profile.header_fields["two_theta_step"] = formatNumber(step);
  profile.header_fields["two_theta_end"] = formatNumber(end);
  profile.header_fields["n_points"] = std::to_string(declared);
  profile.header_fields["wavelength"] = formatNumber(wavelength);
  if (!anode.empty()) profile.header_fields["anode"] = anode;

  // Согласованность заголовка: начало, конец, шаг и заявленное число точек.
  // Сравнение ведётся с допуском, который учитывает точность записи
  // значений (3–5 знаков); заголовок молча не «чинится».
  const MdiHeaderConsistency consistency =
      checkMdiHeaderConsistency(start_text, step_text, end_text, declared);
  if (!consistency.consistent) {
    result.error = consistency.error;
    return result;
  }
  if (!consistency.warning.empty()) result.warnings.push_back(consistency.warning);

  // Тело: числовой поток. Сначала идут заявленные значения, потом хвост;
  // переносы строк на разбор не влияют.
  std::string body_text;
  for (std::size_t i = param_index + 1; i < lines.size(); ++i) {
    body_text += lines[i];
    body_text.push_back('\n');
  }
  const std::vector<NumberToken> number_tokens = scanNumberTokens(body_text);

  // Маркер хвоста («-1 0 0») внутри заявленных данных: файл обрезан или
  // повреждён — часть точек потеряна.
  for (std::size_t i = 0; i < number_tokens.size() && i < declared; ++i) {
    double value = 0.0;
    if (!parseDoubleStrict(number_tokens[i].text, value)) continue;
    if (std::fabs(value + 1.0) > 1e-9) continue;
    result.error = "маркер хвоста «-1 0 0» встречен на значении №" + std::to_string(i + 1) +
                   " (строка " +
                   std::to_string(param_index + 2 + number_tokens[i].line) +
                   ") — в заголовке заявлено " + std::to_string(declared) +
                   " точек, а в теле только " + std::to_string(i) +
                   " интенсивностей: файл обрезан или повреждён";
    return result;
  }

  // Первые declared значений — данные профиля. Значение, которое не
  // разбирается как число, — самая конкретная причина, поэтому проверка идёт
  // раньше, чем сверка числа точек.
  std::vector<double> values;
  values.reserve(declared);
  std::size_t negative_count = 0;
  const std::size_t available = std::min(declared, number_tokens.size());
  for (std::size_t i = 0; i < available; ++i) {
    double value = 0.0;
    if (!parseDoubleStrict(number_tokens[i].text, value)) {
      result.error = "значение №" + std::to_string(i + 1) + " «" + number_tokens[i].text +
                     "» не удалось прочитать как число (возможно, поля слиплись без " +
                     "разделителя)";
      return result;
    }
    if (value < 0.0) ++negative_count;
    values.push_back(value);
  }

  // Значений меньше, чем заявлено: файл обрезан.
  if (number_tokens.size() < declared) {
    result.error = "в файле " + std::to_string(number_tokens.size()) +
                   " значений, а в заголовке заявлено " + std::to_string(declared) +
                   " точек — файл обрезан или повреждён";
    return result;
  }

  // Хвост: после заявленных точек должен стоять маркер «-1 0 0». Любые другие
  // значения означают противоречивое число измерений.
  std::string tail_raw;
  const std::size_t extra = number_tokens.size() - declared;
  if (extra > 0) {
    std::vector<double> tail_values;
    std::size_t broken_index = number_tokens.size();
    for (std::size_t i = declared; i < number_tokens.size(); ++i) {
      double value = 0.0;
      if (!parseDoubleStrict(number_tokens[i].text, value)) {
        broken_index = i;
        break;
      }
      tail_values.push_back(value);
    }
    if (broken_index < number_tokens.size()) {
      result.error = "значение после последней точки «" + number_tokens[broken_index].text +
                     "» не удалось прочитать как число (возможно, поля слиплись без " +
                     "разделителя)";
      return result;
    }
    const bool marker = tail_values.size() == 3 && std::fabs(tail_values[0] + 1.0) <= 1e-9 &&
                        std::fabs(tail_values[1]) <= 1e-9 && std::fabs(tail_values[2]) <= 1e-9;
    const bool short_marker =
        tail_values.size() == 1 && std::fabs(tail_values[0] + 1.0) <= 1e-9;
    if (!marker && !short_marker) {
      result.error = "противоречивое число измерений: в файле " +
                     std::to_string(number_tokens.size()) + " значений, а в заголовке " +
                     "заявлено " + std::to_string(declared) + " точек — после последней " +
                     "точки найдено " + std::to_string(extra) +
                     " значений, не являющихся маркером хвоста «-1 0 0»";
      return result;
    }
    for (std::size_t i = declared; i < number_tokens.size(); ++i) {
      if (!tail_raw.empty()) tail_raw += ' ';
      tail_raw += number_tokens[i].text;
    }
    if (short_marker) {
      result.warnings.push_back(
          "маркер хвоста записан без заполнителей («-1» вместо «-1 0 0»)");
    }
  }
  profile.two_theta_deg.reserve(declared);
  profile.intensity.reserve(declared);
  for (std::size_t i = 0; i < declared; ++i) {
    profile.two_theta_deg.push_back(start + step * static_cast<double>(i));
    profile.intensity.push_back(values[i]);
  }
  profile.has_tail = !tail_raw.empty();
  if (!tail_raw.empty()) {
    profile.tail_raw = tail_raw;
    profile.tail_lines.push_back(tail_raw);
  }

  if (wavelength > 0.0) {
    SpectrumComponent component;
    component.wavelength_A = wavelength;
    component.intensity_ratio = 1.0;
    component.role = "primary";
    component.source = "header";
    profile.spectrum.push_back(component);
  } else {
    profile.wavelength_reason =
        "длина волны в заголовке не найдена — значение по умолчанию не подставляется";
    result.warnings.push_back(profile.wavelength_reason);
  }
  if (profile.monochromator.has_value() && *profile.monochromator) {
    result.warnings.push_back(
        "Monochromator: ON — признак монохроматора включён; он НЕ означает, что в спектре "
        "единственная линия: состав спектра из файла не следует");
  }
  if (!profile.has_tail) {
    result.warnings.push_back("маркер хвоста «-1 0 0» в файле не найден — хвост пуст");
  }
  if (negative_count > 0) {
    result.warnings.push_back("в теле " + std::to_string(negative_count) +
                              " отрицательных интенсивностей");
  }
  profile.has_sigma = false;
  profile.sigma_reason = "в файле .mdi отсутствуют неопределённости интенсивностей (σ)";

  result.profile = profile;
  return result;
}

ProfileRead readMdiFile(const std::string& path) {
  ProfileRead result;

  // Позиционный вариант .mdi (строка параметров и несколько значений в строке
  // тела) разбирается отдельной функцией; остальные файлы читаются как раньше.
  {
    std::ifstream probe(xrd::existingPath(path), std::ios::binary);
    if (!probe) {
      result.error = "не удалось прочитать файл (" + path + ")";
      return result;
    }
    std::string probe_content;
    probe.seekg(0, std::ios::end);
    const std::streamoff probe_size = probe.tellg();
    probe.seekg(0, std::ios::beg);
    if (probe_size > 0) {
      probe_content.resize(static_cast<std::size_t>(probe_size));
      probe.read(&probe_content[0], probe_size);
      probe_content.resize(static_cast<std::size_t>(probe.gcount()));
    }
    if (looksLikePositionalMdi(probe_content)) return readMdiPositional(path);
  }

  std::ifstream stream{xrd::existingPath(path)};
  if (!stream) {
    result.error = "не удалось прочитать файл (" + path + ")";
    return result;
  }
  Profile profile;
  profile.source_path = path;
  profile.source_kind = "mdi";
  profile.sample_id = path;

  // 1. Граница заголовка и тела: тело начинается с первой строки, состоящей
  //    только из чисел. Число значений в строке роли не играет: в реальном
  //    файле их восемь, в других записях — одно или одиннадцать.
  std::vector<std::string> header;
  std::vector<std::pair<std::size_t, std::string>> body;
  bool in_body = false;
  // Файл читается целиком одним системным вызовом: построчное чтение из
  // потока даёт слишком много вызовов на больших профилях, а сетевое хранилище
  // делает каждый вызов заметно дороже.
  std::string content;
  stream.seekg(0, std::ios::end);
  const std::streamoff size = stream.tellg();
  stream.seekg(0, std::ios::beg);
  if (size > 0) {
    content.resize(static_cast<std::size_t>(size));
    stream.read(&content[0], size);
    content.resize(static_cast<std::size_t>(stream.gcount()));
  }

  std::string line;
  std::size_t lineno = 0;
  std::size_t position = 0;
  while (position <= content.size()) {
    const std::size_t newline = content.find('\n', position);
    if (newline == std::string::npos) {
      if (position >= content.size()) break;
      line = content.substr(position);
      position = content.size() + 1;
    } else {
      line = content.substr(position, newline - position);
      position = newline + 1;
    }
    ++lineno;
    const std::string trimmed = trim(line);
    if (trimmed.empty()) continue;
    if (!in_body) {
      // Тело начинается со строки, в которой все поля — числа.
      const std::vector<std::string> tokens = splitWhitespace(trimmed);
      bool only_numbers = !tokens.empty();
      for (std::size_t t = 0; t < tokens.size() && only_numbers; ++t) {
        double probe = 0.0;
        if (!parseDoubleStrict(tokens[t], probe)) only_numbers = false;
      }
      if (only_numbers) {
        in_body = true;
        body.push_back(std::make_pair(lineno, trimmed));
        continue;
      }
      header.push_back(trimmed);
      continue;
    }
    body.push_back(std::make_pair(lineno, trimmed));
  }

  // 2. Тело: числовой поток. Значения читаются подряд, независимо от
  //    разбивки по строкам (в реальном файле их восемь в строке), поэтому
  //    число значений в строке на результат не влияет. Маркер хвоста
  //    «-1 0 0» отделяется от данных.
  std::string body_text;
  for (std::size_t i = 0; i < body.size(); ++i) {
    body_text += body[i].second;
    body_text.push_back('\n');
  }
  const std::vector<NumberToken> number_tokens = scanNumberTokens(body_text);
  if (number_tokens.empty()) {
    result.error =
        "в теле файла не найдено ни одной интенсивности (возможно, файл повреждён "
        "или это не .mdi)";
    return result;
  }
  // Номер строки в файле для сообщения: первая строка тела плюс номер строки
  // внутри тела.
  const std::size_t body_first_line = body.empty() ? 0 : body.front().first;

  std::vector<double> values;
  values.reserve(number_tokens.size());
  std::size_t negative_count = 0;
  for (std::size_t i = 0; i < number_tokens.size(); ++i) {
    double value = 0.0;
    if (!parseDoubleStrict(number_tokens[i].text, value)) {
      result.error = "строка " +
                     std::to_string(body_first_line + number_tokens[i].line) + ": «" +
                     number_tokens[i].text +
                     "» — не удалось прочитать интенсивность (ожидается число)";
      return result;
    }
    if (!std::isfinite(value)) {
      result.error = "строка " +
                     std::to_string(body_first_line + number_tokens[i].line) +
                     ": интенсивность " + number_tokens[i].text +
                     " не является конечным числом";
      return result;
    }
    values.push_back(value);
  }

  // Хвост: маркер «-1 0 0» в конце потока (в реальном файле он стоит в той
  // же строке, что и последние данные).
  std::size_t data_count = values.size();
  std::vector<std::string> tail;
  std::size_t tail_line = 0;
  bool short_tail_marker = false;
  if (values.size() >= 3 && std::fabs(values[values.size() - 3] + 1.0) <= 1e-9 &&
      std::fabs(values[values.size() - 2]) <= 1e-9 &&
      std::fabs(values[values.size() - 1]) <= 1e-9) {
    data_count = values.size() - 3;
    tail_line = body_first_line + number_tokens[number_tokens.size() - 3].line;
    for (std::size_t i = values.size() - 3; i < values.size(); ++i) {
      tail.push_back(number_tokens[i].text);
    }
  } else if (!values.empty() && std::fabs(values.back() + 1.0) <= 1e-9) {
    data_count = values.size() - 1;
    tail_line = body_first_line + number_tokens.back().line;
    tail.push_back(number_tokens.back().text);
    short_tail_marker = true;
  }
  if (short_tail_marker) {
    result.warnings.push_back(
        "маркер хвоста записан без заполнителей («-1» вместо «-1 0 0»)");
  }
  // Преждевременный хвост: маркер «-1 0 0» до последней заявленной точки —
  // файл обрезан или повреждён.
  for (std::size_t i = 0; i < data_count; ++i) {
    if (std::fabs(values[i] + 1.0) > 1e-9) continue;
    result.error = "маркер хвоста «-1 0 0» встречен на значении №" +
                   std::to_string(i + 1) + " (строка " +
                   std::to_string(body_first_line + number_tokens[i].line) +
                   ") — файл обрезан или повреждён";
    return result;
  }
  values.resize(data_count);
  if (values.empty()) {
    result.error =
        "в теле файла не найдено ни одной интенсивности (возможно, файл повреждён "
        "или это не .mdi)";
    return result;
  }
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (values[i] < 0.0) ++negative_count;
  }

  // 3. Разбор заголовка.
  bool have_start = false;
  bool have_end = false;
  bool have_step = false;
  double start = 0.0;
  double end = 0.0;
  double step = 0.0;
  // Тексты значений: по ним определяется точность записи, а по ней — допуск
  // при сверке заголовка.
  std::string start_text;
  std::string end_text;
  std::string step_text;
  bool have_declared = false;
  std::size_t declared = 0;
  bool have_wavelength = false;
  double wavelength = 0.0;
  bool have_mono = false;
  bool mono_value = false;

  for (std::size_t i = 0; i < header.size(); ++i) {
    const std::string& text = header[i];
    std::string key;
    std::string value;
    if (!splitKeyValue(text, key, value)) continue;
    const std::string normalized = normalizeKey(key);
    std::string canonical = lookupCanonical(normalized);
    if (canonical.empty()) canonical = matchCanonicalPrefix(normalized);

    if (canonical.empty() && looksLikeAnodeSymbol(normalized)) {
      // Строка вида «cu 1.54184»: символ анода и длина волны без ключа.
      const std::vector<double> numbers = extractNumbers(value);
      if (!numbers.empty() && numbers[0] > 0.0) {
        if (!have_wavelength) {
          have_wavelength = true;
          wavelength = numbers[0];
        }
        profile.anode = normalized;
        profile.header_fields["anode"] = value;
        continue;
      }
      profile.anode = normalized;
      profile.header_fields["anode"] = value;
      continue;
    }

    if (canonical.empty()) {
      profile.unrecognized_header_lines.push_back(text);
      continue;
    }

    if (canonical == "two_theta_range") {
      const std::vector<double> numbers = extractNumbers(value);
      const std::vector<std::string> texts = extractNumberTexts(value);
      if (numbers.size() < 2) {
        result.warnings.push_back("заголовок: «" + text +
                                  "» — в значении нет двух чисел, ключ не использован");
        profile.unrecognized_header_lines.push_back(text);
        continue;
      }
      if (have_start && std::fabs(start - numbers[0]) > 1e-9) {
        result.warnings.push_back("заголовок: значения «" + formatNumber(start) + "» и «" +
                                  formatNumber(numbers[0]) +
                                  "» расходятся — принято первое (" +
                                  formatNumber(start) + ")");
        continue;
      }
      if (!have_start) {
        start = numbers[0];
        end = numbers[1];
        have_start = true;
        have_end = true;
        if (texts.size() >= 2) {
          start_text = texts[0];
          end_text = texts[1];
        }
      }
      profile.header_fields[canonical] = value;
      continue;
    }
    if (canonical == "two_theta_start" || canonical == "two_theta_end" ||
        canonical == "two_theta_step") {
      const std::vector<double> numbers = extractNumbers(value);
      const std::vector<std::string> texts = extractNumberTexts(value);
      if (numbers.empty()) {
        result.warnings.push_back("заголовок: «" + text +
                                  "» — в значении нет числа, ключ не использован");
        profile.unrecognized_header_lines.push_back(text);
        continue;
      }
      if (canonical == "two_theta_start") {
        if (have_start && std::fabs(start - numbers[0]) > 1e-9) {
          result.warnings.push_back("заголовок: значения «" + formatNumber(start) + "» и «" +
                                    formatNumber(numbers[0]) +
                                    "» расходятся — принято первое (" +
                                    formatNumber(start) + ")");
          continue;
        }
        start = numbers[0];
        have_start = true;
        if (!texts.empty()) start_text = texts[0];
      } else if (canonical == "two_theta_end") {
        if (have_end && std::fabs(end - numbers[0]) > 1e-9) {
          result.warnings.push_back("заголовок: значения «" + formatNumber(end) + "» и «" +
                                    formatNumber(numbers[0]) +
                                    "» расходятся — принято первое (" +
                                    formatNumber(end) + ")");
          continue;
        }
        end = numbers[0];
        have_end = true;
        if (!texts.empty()) end_text = texts[0];
      } else {
        if (numbers[0] <= 0.0) {
          result.error = "шаг 2theta должен быть положительным, в заголовке «" + text + "»";
          return result;
        }
        step = numbers[0];
        have_step = true;
        if (!texts.empty()) step_text = texts[0];
      }
      profile.header_fields[canonical] = value;
      continue;
    }
    if (canonical == "n_points") {
      const std::vector<double> numbers = extractNumbers(value);
      if (numbers.empty()) {
        result.warnings.push_back("заголовок: «" + text +
                                  "» — в значении нет числа, ключ не использован");
        profile.unrecognized_header_lines.push_back(text);
        continue;
      }
      const double rounded = numbers[0];
      if (std::fabs(rounded - std::floor(rounded + 0.5)) > 1e-9) {
        result.error = "заявленное число точек в заголовке не целое (" +
                       formatNumber(rounded) + ")";
        return result;
      }
      declared = static_cast<std::size_t>(std::floor(rounded + 0.5));
      have_declared = true;
      profile.header_fields[canonical] = value;
      continue;
    }
    if (canonical == "anode") {
      const std::vector<std::string> tokens = splitWhitespace(value);
      std::string symbol;
      for (std::size_t t = 0; t < tokens.size(); ++t) {
        double probe = 0.0;
        if (!parseDoubleStrict(tokens[t], probe)) {
          symbol = lower(tokens[t]);
          break;
        }
      }
      if (!symbol.empty()) profile.anode = symbol;
      const std::vector<double> numbers = extractNumbers(value);
      if (!numbers.empty() && numbers[0] > 0.0 && !have_wavelength) {
        have_wavelength = true;
        wavelength = numbers[0];
      }
      profile.header_fields[canonical] = value;
      continue;
    }
    if (canonical == "wavelength") {
      const std::vector<double> numbers = extractNumbers(value);
      if (numbers.empty()) {
        result.warnings.push_back("заголовок: «" + text +
                                  "» — в значении нет числа, ключ не использован");
        profile.unrecognized_header_lines.push_back(text);
        continue;
      }
      if (!have_wavelength) {
        have_wavelength = true;
        wavelength = numbers[0];
      }
      profile.header_fields[canonical] = value;
      continue;
    }
    if (canonical == "monochromator") {
      const std::string state = lower(value);
      if (state == "on" || state == "yes" || state == "true" || state == "1") {
        have_mono = true;
        mono_value = true;
      } else if (state == "off" || state == "no" || state == "false" || state == "0") {
        have_mono = true;
        mono_value = false;
      } else {
        result.warnings.push_back("заголовок: «" + text +
                                  "» — значение признака монохроматора не распознано "
                                  "(принимается ON/OFF)");
      }
      profile.header_fields[canonical] = value;
      continue;
    }
    if (canonical == "sample") {
      profile.header_fields[canonical] = value;
      profile.sample_id = value;
      continue;
    }
    profile.header_fields[canonical] = value;
  }

  // 4. Сверка числа точек.
  const std::size_t actual = values.size();
  if (have_declared) {
    profile.declared_n_points = declared;
    if (actual < declared) {
      if (!tail.empty()) {
        result.error = "маркер хвоста «-1 0 0» встречен на строке " +
                       std::to_string(tail_line) +
                       " — файл обрезан или повреждён";
      } else {
        result.error = "в теле " + std::to_string(actual) +
                       " интенсивностей, а в заголовке заявлено " +
                       std::to_string(declared) + " точек — данных недостаточно";
      }
      return result;
    }
    if (actual > declared) {
      result.error = "в теле " + std::to_string(actual) +
                     " интенсивностей, а в заголовке заявлено " +
                     std::to_string(declared) + " точек — лишние точки, проверьте хвост файла";
      return result;
    }
  } else {
    result.warnings.push_back("заголовок: заявленное число точек не найдено — используется "
                              "фактическое (" + std::to_string(actual) + ")");
  }

  // 5. Восстановление угловой оси.
  if (!have_start) {
    result.error = "в заголовке не найден диапазон 2theta (начало и/или конец) — угловую ось "
                   "восстановить нельзя";
    return result;
  }
  if (!have_step) {
    if (have_end && actual > 1) {
      step = (end - start) / static_cast<double>(actual - 1);
      result.warnings.push_back("шаг 2theta в заголовке не найден — восстановлен из диапазона " +
                                formatNumber(start) + "–" + formatNumber(end));
    } else {
      result.error = "в заголовке не найден шаг 2theta — угловую ось восстановить нельзя";
      return result;
    }
    have_step = true;
  }
  if (!have_end) {
    end = start + (static_cast<double>(actual) - 1.0) * step;
    result.warnings.push_back("конец диапазона 2theta в заголовке не найден — восстановлен как " +
                              formatNumber(end));
    have_end = true;
  }
  if (have_start && have_end && have_step) {
    // Согласованность «начало — конец — шаг — число точек»: сравнение с
    // допуском, который учитывает точность записи значений заголовка.
    const std::string start_record = start_text.empty() ? formatNumber(start) : start_text;
    const std::string end_record = end_text.empty() ? formatNumber(end) : end_text;
    const std::string step_record = step_text.empty() ? formatNumber(step) : step_text;
    const MdiHeaderConsistency consistency = checkMdiHeaderConsistency(
        start_record, step_record, end_record, have_declared ? declared : actual);
    if (!consistency.consistent) {
      result.error = consistency.error;
      return result;
    }
    if (!consistency.warning.empty()) result.warnings.push_back(consistency.warning);
  }

  // 6. Заполнение профиля.
  profile.two_theta_deg.reserve(actual);
  profile.intensity.reserve(actual);
  for (std::size_t i = 0; i < actual; ++i) {
    profile.two_theta_deg.push_back(start + step * static_cast<double>(i));
    profile.intensity.push_back(values[i]);
  }
  profile.header_lines = header;
  profile.has_tail = !tail.empty();
  if (!tail.empty()) {
    // Хвост сохраняется в записи файла: «-1 0 0» (или «-1» без заполнителей).
    std::string tail_raw;
    for (std::size_t i = 0; i < tail.size(); ++i) {
      if (!tail_raw.empty()) tail_raw += ' ';
      tail_raw += tail[i];
    }
    profile.tail_raw = tail_raw;
    profile.tail_lines.push_back(tail_raw);
  }

  if (have_wavelength && wavelength > 0.0) {
    SpectrumComponent component;
    component.wavelength_A = wavelength;
    component.intensity_ratio = 1.0;
    component.role = "primary";
    component.source = "header";
    profile.spectrum.push_back(component);
  } else {
    profile.wavelength_reason =
        "длина волны в заголовке не найдена — wavelength_A остаётся None "
        "(значение по умолчанию не подставляется)";
    result.warnings.push_back(profile.wavelength_reason);
  }

  if (have_mono) {
    profile.monochromator = mono_value;
    if (mono_value) {
      result.warnings.push_back(
          "Monochromator: ON — признак монохроматора включён; он НЕ означает, что в спектре "
          "единственная линия: состав спектра из файла не следует");
    } else {
      result.warnings.push_back(
          "Monochromator: OFF — состав спектра (например Kalpha/Kbeta) из файла не следует");
    }
  }

  if (tail.empty()) {
    result.warnings.push_back("маркер хвоста «-1 0 0» в файле не найден — хвост пуст");
  }
  if (negative_count > 0) {
    result.warnings.push_back("в теле " + std::to_string(negative_count) +
                              " отрицательных интенсивностей");
  }

  profile.has_sigma = false;
  profile.sigma_reason = "в файле .mdi отсутствуют неопределённости интенсивностей (σ)";

  result.profile = profile;
  return result;
}

ProfileRead readTextProfile(const std::string& path) {
  ProfileRead result;
  // Путь приходит в UTF-8: на Windows узкая строка трактуется как ANSI, и
  // имя с кириллицей или знаком «°» не находится. Исходное имя при этом
  // сохраняется в отчёте (profile.source_path).
  std::ifstream stream(xrd::existingPath(path));
  if (!stream) {
    result.error = "не удалось открыть файл: " + path;
    return result;
  }
  Profile profile;
  profile.source_path = path;
  profile.source_kind = "text";
  profile.sample_id = path;

  int column_x = 0;
  int column_y = 1;
  int column_sigma = -1;
  bool header_seen = false;
  std::string line;
  while (std::getline(stream, line)) {
    const std::string trimmed = trim(line);
    if (trimmed.empty()) continue;
    if (trimmed[0] == '#' || trimmed[0] == ';') {
      profile.header_lines.push_back(line);
      continue;
    }
    const std::vector<std::string> tokens = splitTokens(trimmed);
    if (!header_seen) {
      double probe = 0.0;
      if (!tokens.empty() && !parseDouble(tokens[0], probe)) {
        for (size_t i = 0; i < tokens.size(); ++i) {
          const std::string name = lower(tokens[i]);
          if (name.find("2theta") != std::string::npos ||
              name.find("two_theta") != std::string::npos ||
              name.find("theta") != std::string::npos || name == "x") {
            column_x = static_cast<int>(i);
          } else if (name.find("sigma") != std::string::npos ||
                     name.find("std") != std::string::npos) {
            column_sigma = static_cast<int>(i);
          } else if (name.find("intens") != std::string::npos ||
                     name.find("count") != std::string::npos ||
                     name == "y" || name == "i") {
            column_y = static_cast<int>(i);
          }
        }
        header_seen = true;
        continue;
      }
      header_seen = true;
    }
    if (static_cast<int>(tokens.size()) <= std::max(column_x, column_y)) continue;
    double x = 0.0;
    double y = 0.0;
    if (!parseDouble(tokens[column_x], x)) continue;
    if (!parseDouble(tokens[column_y], y)) continue;
    profile.two_theta_deg.push_back(x);
    profile.intensity.push_back(y);
    if (column_sigma >= 0 && static_cast<int>(tokens.size()) > column_sigma) {
      double sigma = 0.0;
      if (parseDouble(tokens[column_sigma], sigma) && sigma > 0.0) {
        profile.sigma.push_back(sigma);
        profile.has_sigma = true;
      }
    }
  }
  if (profile.two_theta_deg.size() < 2) {
    result.error = "в файле не найдено ни одной пары «2θ — интенсивность»";
    return result;
  }
  if (profile.has_sigma && profile.sigma.size() != profile.two_theta_deg.size()) {
    profile.sigma.clear();
    profile.has_sigma = false;
    profile.sigma_reason = "столбец σ заполнен не для всех точек";
  }
  if (!profile.has_sigma) {
    profile.sigma_reason = "в файле отсутствует столбец неопределённостей (σ)";
  }
  result.profile = profile;
  return result;
}

ProfileRead readProfileFile(const std::string& path) {
  const size_t dot = path.find_last_of('.');
  const std::string suffix =
      dot == std::string::npos ? std::string() : lower(path.substr(dot));
  if (suffix == ".mdi") return readMdiFile(path);
  return readTextProfile(path);
}

Profile cropProfile(const Profile& profile, double min_deg, double max_deg,
                    int min_points) {
  Profile cropped = profile;
  cropped.two_theta_deg.clear();
  cropped.intensity.clear();
  cropped.sigma.clear();
  const bool keep_sigma = profile.has_sigma;
  for (size_t i = 0; i < profile.two_theta_deg.size(); ++i) {
    const double x = profile.two_theta_deg[i];
    if (x < min_deg || x > max_deg) continue;
    cropped.two_theta_deg.push_back(x);
    cropped.intensity.push_back(profile.intensity[i]);
    if (keep_sigma && i < profile.sigma.size()) cropped.sigma.push_back(profile.sigma[i]);
  }
  if (static_cast<int>(cropped.two_theta_deg.size()) < min_points) {
    cropped.two_theta_deg.clear();
    cropped.intensity.clear();
    cropped.sigma.clear();
    cropped.has_sigma = false;
    cropped.sigma_reason = "после обрезки осталось меньше минимума точек";
  }
  return cropped;
}

double braggD(double two_theta_deg, double wavelength_A) {
  // Без длины волны расстояние d не вычисляется: значение по умолчанию
  // не подставляется, результат — 0 (в отчёте помечается как недоступный).
  if (wavelength_A <= 0.0) return 0.0;
  const double theta = two_theta_deg * 0.5 * kPi / 180.0;
  const double sin_theta = std::sin(theta);
  if (sin_theta <= 1e-12) return 0.0;
  return wavelength_A / (2.0 * sin_theta);
}

bool twoThetaFromD(double d_A, double wavelength_A, double& two_theta_deg) {
  if (d_A <= 0.0 || wavelength_A <= 0.0) return false;
  const double sin_theta = wavelength_A / (2.0 * d_A);
  if (sin_theta > 1.0 || sin_theta < 0.0) return false;
  two_theta_deg = 2.0 * std::asin(sin_theta) * 180.0 / kPi;
  return true;
}

}  // namespace xrd
