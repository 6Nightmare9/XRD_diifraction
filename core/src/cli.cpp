/**
 * @file cli.cpp
 * @brief Команды командной строки вычислительного ядра XRD.
 *
 * Каждая команда читает входной файл, выполняет одно вычисление и
 * выводит результат в JSON (схема xrdtoolkit/2) и, при желании, в CSV.
 * Форматы вывода заданы документом docs/CONTRACTS_RU.md и совпадают
 * с тем, что читает настольное окно.
 *
 * Реализация опирается только на стандартную библиотеку C++17.
 */

#include "xrd/args.hpp"
#include "xrd/cli.hpp"

#include "xrd/absorption.hpp"
#include "xrd/analysis_service.hpp"
#include "xrd/background.hpp"
#include "xrd/cif.hpp"
#include "xrd/crystal.hpp"
#include "xrd/csv.hpp"
#include "xrd/denoise.hpp"
#include "xrd/reference.hpp"
#include "xrd/spectrum.hpp"

#ifdef XRD_WITH_ENGINE
#include "xrd/engine.hpp"
#endif  // XRD_WITH_ENGINE
#include "xrd/json.hpp"
#include "xrd/metrics.hpp"
#include "xrd/model_io.hpp"
#include "xrd/peaks.hpp"
#include "xrd/profile.hpp"
#include "xrd/radiation.hpp"
#include "xrd/ranking.hpp"
#include "xrd/quantify.hpp"
#include "xrd/version.hpp"

#include <algorithm>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

/// Разобранные аргументы командной строки.
struct Options {
  std::map<std::string, std::string> values;  ///< именованные параметры
  std::vector<std::string> positional;         ///< позиционные параметры
};

/// Печатает справку по командам ядра.
void printCliUsage() {
  std::cout <<
      "xrd-core " XRDCORE_VERSION_STR " — вычислительное ядро XRD\n\n"
      "Использование: xrd-core <команда> [опции]\n\n"
      "Команды:\n"
      "  profile     прочитать профиль (.mdi или текст) и вывести его в JSON\n"
      "  background  рассчитать фон профиля\n"
      "  peaks       найти пики над фоном\n"
      "  metrics     посчитать Rp, Rwp и статистику по двум профилям\n"
      "  cif         эталонная фаза по файлу CIF (структура → линии)\n"
      "  refine      полнопрофильное уточнение по набору эталонов\n"
      "  rank        оценка кандидатов по пробной подгонке\n"
      "  curve       полная кривая: фон → I_corr → I_smooth → пики → I_fit\n"
      "  help        эта справка\n\n"
      "Общие опции:\n"
      "  --out ФАЙЛ     записать JSON в файл (иначе — в stdout)\n"
      "  --csv ФАЙЛ     дополнительно записать результат в CSV\n";
}

/// Печатает справку по одной команде.
void printCommandUsage(const std::string& command) {
  if (command == "profile") {
    std::cout <<
        "xrd-core profile --input ФАЙЛ [--out ФАЙЛ] [--csv ФАЙЛ]\n\n"
        "Опции:\n"
        "  --input ФАЙЛ   исходный профиль: .mdi (STOE) или текст\n"
        "  --sample-id ID идентификатор образца\n"
        "  --wavelength A длина волны, Å (перекрывает заголовок файла)\n"
        "  --doublet       включить дублет Kα1/Kα2 (линии выводятся из\n"
        "                 эффективной длины волны заголовка, если она есть)\n"
        "  --doublet-absolute  дублет по абсолютным линиям Cu (1.5406/1.54439 Å)\n"
        "  --wavelength2 A вторая длина волны, Å (пользовательский набор)\n"
        "  --ratio R       отношение I(Kα2)/I(Kα1) для дублета\n";
  } else if (command == "background") {
    std::cout <<
        "xrd-core background --input ФАЙЛ [--method M] [--out ФАЙЛ] [--csv ФАЙЛ]\n\n"
        "Опции:\n"
        "  --input ФАЙЛ        исходный профиль\n"
        "  --method M          polynomial | snip | manual\n"
        "  --degree N          степень полинома (по умолчанию 8)\n"
        "  --iterations N      итерации исключения пиков (12)\n"
        "  --exclude-sigma X   порог отбрасывания точек, в σ (1.5)\n"
        "  --snip-iterations N итерации SNIP (25)\n"
        "  --snip-window X     окно SNIP, ° 2θ (1.0)\n"
        "  --anchors СПИСОК   ручные опоры: 12.4:95,30.1:120\n"
        "  --interpolation K   linear | pchip | cubic (pchip)\n"
        "  --boundary B        clamp | extrapolate (clamp)\n";
  } else if (command == "peaks") {
    std::cout <<
        "xrd-core peaks --input ФАЙЛ [--out ФАЙЛ] [--csv ФАЙЛ]\n\n"
        "Опции:\n"
        "  --input ФАЙЛ            исходный профиль\n"
        "  --background-method M   метод фона под пиками (polynomial)\n"
        "  --background-degree N   степень полинома фона (8)\n"
        "  --threshold-mode M      fraction | absolute (fraction)\n"
        "  --min-height X          порог высоты (0.02 от максимума)\n"
        "  --min-prominence X      порог значимости (0.02)\n"
        "  --min-distance X        минимальное расстояние между пиками, ° (0.3)\n"
        "  --smooth-window N       окно сглаживания, точек (11)\n"
        "  --smooth-window-deg X   окно сглаживания в градусах 2θ; число точек\n"
        "                         пересчитывается по шагу сетки образца\n"
        "  --no-smooth             сглаживание выключено: сигнал детекции —\n"
        "                         исходный сигнал без фильтра\n"
        "  --smooth-poly N         порядок полинома сглаживания (3)\n"
        "  --wavelength A          длина волны, Å (из заголовка файла)\n";
  } else if (command == "cif") {
    std::cout <<
        "xrd-core cif --input ФАЙЛ [--out ФАЙЛ] [--csv ФАЙЛ] [--phases-out ФАЙЛ]\n\n"
        "Опции:\n"
        "  --input ФАЙЛ      файл CIF со структурой\n"
        "  --wavelength A    длина волны, Å (1.5406; чтобы считать по\n"
        "                   эффективной λ измерения, укажите её явно)\n"
        "  --d-min X         минимальное межплоскостное расстояние, Å (1.0)\n"
        "  --max-index N     максимальный индекс отражения по каждой оси (24)\n"
        "  --phase-id ID     идентификатор фазы (иначе — из _cod_database_code)\n"
        "  --phases-out ФАЙЛ дополнительно записать JSON со списком фаз\n"
        "                     (формат для команд refine и rank)\n";
  } else if (command == "refine") {
    std::cout <<
        "xrd-core refine --input ФАЙЛ --phases ФАЙЛ [--out ФАЙЛ] [--csv ФАЙЛ]\n\n"
        "Опции:\n"
        "  --input ФАЙЛ        наблюдаемый профиль\n"
        "  --phases ФАЙЛ       JSON со списком фаз (контракт §4)\n"
        "  --method M          le_bail | pawley\n"
        "  --weights W         unit | poisson_from_sigma | poisson_from_counts\n"
        "  --counts            пуассоновская модель счётчиков (только по\n"
        "                      явному выбору; применима к исходным целым счётам)\n"
        "  --fwhm X            начальная ширина пиков, ° 2θ\n"
        "  --mixing X          доля гауссовой составляющей псевдо-Войга\n"
        "  --refine-cell       уточнять параметры ячейки\n"
        "  --refine-zero       уточнять сдвиг нуля\n"
        "  --mask-from X       нижняя граница окна 2θ, ° (без окна)\n"
        "  --mask-to X         верхняя граница окна 2θ, ° (без окна)\n"
        "  --background-method M метод фона (polynomial)\n"
        "  --background-degree N степень полинома фона (8)\n"
        "  --max-iter N        максимум итераций\n"
        "\n"
        "Остаток и все метрики считаются по одному набору точек: точки вне\n"
        "окна 2θ не входят ни в уточнение, ни в метрики (point_set в отчёте).\n";
  } else if (command == "rank") {
    std::cout <<
        "xrd-core rank --input ФАЙЛ --candidates ФАЙЛ [--active ФАЙЛ] [--out ФАЙЛ]\n\n"
        "Опции:\n"
        "  --input ФАЙЛ        наблюдаемый профиль\n"
        "  --candidates ФАЙЛ   JSON со списком кандидатов\n"
        "  --active ФАЙЛ       JSON с уже подтверждёнными фазами\n"
        "  --min-delta-rwp X   минимальное улучшение Rwp, п.п. (1.0)\n"
        "  --min-exclusive N   минимальное число независимых свидетельств —\n"
        "                       разных пиков, впервые объяснённых кандидатом (2)\n"
        "  --mask-from X        нижняя граница диапазона 2θ, ° (без маски)\n"
        "  --mask-to X          верхняя граница диапазона 2θ, ° (без маски)\n"
        "  --background-mode M  режим фона при пробной подгонке:\n"
        "                       subtract (по умолчанию) — фон вычитается из сигнала;\n"
        "                       model — фон остаётся в модели (та же шкала Rwp,\n"
        "                       что и в окне при выключенном «вычесть фон»)\n";
  } else if (command == "curve") {
    std::cout <<
        "xrd-core curve --input ФАЙЛ [--mode empirical|phase] [--phases ФАЙЛ]\n\n"
        "Опции:\n"
        "  --input ФАЙЛ            исходный профиль\n"
        "  --mode M                empirical (по умолчанию) — разложение на\n"
        "                         компоненты; phase — фазовая модель\n"
        "  --phases ФАЙЛ           JSON со списком фаз (режим phase)\n"
        "  --background-method M   метод фона (polynomial)\n"
        "  --background-degree N   степень полинома фона (8)\n"
        "  --anchors СПИСОК        ручные опоры фона: 12.4:95,30.1:120\n"
        "  --threshold-mode M      fraction | absolute (fraction)\n"
        "  --min-height X          порог высоты пика (0.02 от максимума)\n"
        "  --min-prominence X      порог значимости пика (0.02)\n"
        "  --min-distance X        минимальное расстояние между пиками, ° (0.3)\n"
        "  --smooth-window N       окно сглаживания, точек (11)\n"
        "  --smooth-window-deg X   окно сглаживания в градусах 2θ; число точек\n"
        "                         пересчитывается по шагу сетки образца\n"
        "  --no-smooth             сглаживание выключено: I_smooth = I_corr\n"
        "  --smooth-poly N         порядок полинома сглаживания (3)\n"
        "  --local-window-deg X    ширина окна локального RMSE, ° 2θ (1.0)\n"
        "  --worst-intervals N     сколько интервалов с наибольшим остатком\n"
        "                         выделять (5)\n"
        "  --mask-from X           нижняя граница диапазона 2θ, °\n"
        "  --mask-to X             верхняя граница диапазона 2θ, °\n"
        "  --weights W             схема весов (unit)\n"
        "  --wavelength A          длина волны, Å (из заголовка файла)\n"
        "  --extended              экспериментальный режим: расширенная модель\n"
        "                         группы выбирается принудительно, правило\n"
        "                         принятия не проверяется\n"
        "  --group-details         подробный отчёт по группам: в JSON добавляется\n"
        "                         блок group_details (сводка по каждой группе)\n"
        "  --no-groups              разбор перекрывающихся профилей не выполняется\n"
        "  --model-sse-threshold X  порог улучшения по SSE для расширенной модели\n"
        "                         (0.05)\n"
        "  --model-separation X     минимальное разделение центров расширенной\n"
        "                         модели, ° 2θ (0.02)\n"
        "  --model-penalty-k X      штраф за лишние параметры k в условии\n"
        "                         ΔSSE/SSE > k·Δp/N (2.0)\n"
        "  --model-starts N         число стартов подгонки для оценки устойчивости\n"
        "                         решения (3)\n"
        "  --model-min-snr X        порог сигнал/шум для детекции группы (3.0)\n"
        "  --model-stability X      допустимый относительный разброс площадей между\n"
        "                         стартами (0.15)\n"
        "  --spectral-pair          спектральная пара Kα1/Kα2 внутри групп: одно\n"
        "                         отражение с общим reflection_id\n"
        "\n"
        "Порядок обработки: фон → I_corr = I_raw − B → I_smooth = Smooth(I_corr)\n"
        "(по сегментам) → пики по I_smooth → I_fit. Остатки ΔI_smooth и ΔI_raw\n"
        "считаются на одной сетке и одной маске; основное сравнение вариантов\n"
        "обработки — по ΔI_raw.\n";
  } else if (command == "metrics") {
    std::cout <<
        "xrd-core metrics --observed ФАЙЛ --calculated ФАЙЛ [--sigma ФАЙЛ]\n\n"
        "Опции:\n"
        "  --observed ФАЙЛ   наблюдаемый профиль (2θ, интенсивность)\n"
        "  --calculated ФАЙЛ расчётный профиль\n"
        "  --sigma ФАЙЛ      неопределённости интенсивностей (необязательно)\n"
        "  --params N        число независимых параметров модели\n"
        "  --weights W       схема весов: auto | unit | poisson_from_sigma (auto)\n"
        "  --angle-tolerance X  допуск расхождения углов, ° 2θ (1e-06)\n";
  }
}

/// Разбирает аргументы вида --ключ значение и --флаг.
Options parseOptions(int argc, char** argv, int from) {
  Options opts;
  for (int i = from; i < argc; ++i) {
    std::string arg = argv[i];
    if (arg.size() > 2 && arg.compare(0, 2, "--") == 0) {
      std::string key = arg.substr(2);
      std::size_t eq = key.find('=');
      if (eq != std::string::npos) {
        opts.values[key] = key.substr(eq + 1);
        continue;
      }
      if (i + 1 < argc && std::string(argv[i + 1]).compare(0, 2, "--") != 0) {
        opts.values[key] = argv[i + 1];
        ++i;
      } else {
        opts.values[key] = "1";
      }
      continue;
    }
    opts.positional.push_back(arg);
  }
  return opts;
}

/// Есть ли параметр с указанным именем.
bool has(const Options& opts, const std::string& key) {
  return opts.values.find(key) != opts.values.end();
}

/// Строковое значение параметра или значение по умолчанию.
std::string optString(const Options& opts, const std::string& key,
                       const std::string& def) {
  std::map<std::string, std::string>::const_iterator it = opts.values.find(key);
  return it == opts.values.end() ? def : it->second;
}

/// Целое значение параметра; при ошибке возвращает значение по умолчанию.
int optInt(const Options& opts, const std::string& key, int def) {
  std::map<std::string, std::string>::const_iterator it = opts.values.find(key);
  if (it == opts.values.end()) return def;
  try {
    return std::stoi(it->second);
  } catch (...) {
    return def;
  }
}

/// Вещественное значение параметра; при ошибке возвращает значение по умолчанию.
double optDouble(const Options& opts, const std::string& key, double def) {
  std::map<std::string, std::string>::const_iterator it = opts.values.find(key);
  if (it == opts.values.end()) return def;
  try {
    return std::stod(it->second);
  } catch (...) {
    return def;
  }
}

/// Записывает текст в файл; при ошибке возвращает false.
bool writeWholeFile(const std::string& path, const std::string& text) {
  std::ofstream out(xrd::existingPath(path), std::ios::binary);
  if (!out) return false;
  out << text;
  return static_cast<bool>(out);
}

/// Текущее время UTC в формате ISO 8601.
std::string isoUtcNow() {
  std::time_t now = std::time(nullptr);
  std::tm tm_utc;
#if defined(_WIN32)
  gmtime_s(&tm_utc, &now);
#else
  gmtime_r(&now, &tm_utc);
#endif
  char buffer[32];
  std::strftime(buffer, sizeof(buffer), "%Y-%m-%dT%H:%M:%SZ", &tm_utc);
  return std::string(buffer);
}

/// Базовая оболочка результата: схема, вид, время, программа.
xrd::Json envelope(const std::string& kind) {
  xrd::Json root = xrd::Json::object();
  root.set("schema", xrd::Json::string("xrdtoolkit/2"));
  root.set("kind", xrd::Json::string(kind));
  root.set("created_utc", xrd::Json::string(isoUtcNow()));
  root.set("program", xrd::Json::string("xrd-core"));
  root.set("program_version", xrd::Json::string(XRDCORE_VERSION_STR));
  return root;
}

/// Формирует массив чисел JSON.
xrd::Json numberArray(const std::vector<double>& values) {
  xrd::Json arr = xrd::Json::array();
  for (std::size_t i = 0; i < values.size(); ++i) {
    arr.push(xrd::Json::number(values[i]));
  }
  return arr;
}

/// Число с ограниченной точностью печати для CSV.
std::string num(double v, int digits = 6) {
  std::ostringstream out;
  out.setf(std::ios::fixed, std::ios::floatfield);
  out.precision(digits);
  out << v;
  return out.str();
}

/// Спектр излучения для командной строки: собирается тем же кодом ядра,
/// что и в окне (core/src/radiation.cpp), поэтому CLI и окно считают с одним
/// и тем же излучением.
///
/// Приоритет: --wavelength (одночастотное) → --doublet (дублет) →
/// --wavelength2 (пользовательские параметры) → заголовок файла.
std::vector<xrd::SpectrumComponent> cliSpectrum(const xrd::Profile& profile,
                                                 const Options& opts,
                                                 std::string& note) {
  const bool has_wavelength = has(opts, "wavelength");
  const bool has_doublet = has(opts, "doublet");
  const bool has_second = has(opts, "wavelength2");
  if (!has_wavelength && !has_doublet && !has_second && profile.spectrum.size() > 1) {
    note = "излучение взято из заголовка файла: компонент — " +
           std::to_string(profile.spectrum.size());
    return profile.spectrum;
  }
  xrd::SpectrumOptions options;
  options.ratio = optDouble(opts, "ratio", 0.5);
  options.doublet_absolute = has(opts, "doublet-absolute");
  if (has_wavelength) {
    options.mode = xrd::RadiationMode::Single;
    options.wavelength_A = optDouble(opts, "wavelength", 1.5406);
  } else if (has_doublet) {
    options.mode = xrd::RadiationMode::CuDoublet;
  } else if (has_second) {
    options.mode = xrd::RadiationMode::Custom;
    options.wavelength2_A = optDouble(opts, "wavelength2", 0.0);
  } else {
    options.mode = xrd::RadiationMode::FromHeader;
  }
  const double effective =
      profile.spectrum.empty() ? 0.0 : profile.spectrum.front().wavelength_A;
  return xrd::spectrumForWavelength(effective, options, note);
}

/// Описывает спектр излучения в терминах контракта.
xrd::Json spectrumJson(const xrd::Profile& profile, const Options& opts,
                       bool doublet, double ratio) {
  xrd::Json spec = xrd::Json::object();
  std::string note;
  const std::vector<xrd::SpectrumComponent> components =
      cliSpectrum(profile, opts, note);
  if (!components.empty()) {
    spec.set("source", xrd::Json::string(components.front().source));
  } else {
    // длины волны в файле нет — значение по умолчанию не подставляется
    spec.set("source", xrd::Json::string("unknown"));
    spec.set("reason", xrd::Json::string(
        "длина волны в файле не указана; значение по умолчанию не подставляется"));
  }
  if (!note.empty()) spec.set("note", xrd::Json::string(note));

  xrd::Json arr = xrd::Json::array();
  for (std::size_t i = 0; i < components.size(); ++i) {
    xrd::Json item = xrd::Json::object();
    item.set("wavelength_A", xrd::Json::number(components[i].wavelength_A));
    item.set("intensity_ratio", xrd::Json::number(components[i].intensity_ratio));
    item.set("role", xrd::Json::string(components[i].role));
    item.set("source", xrd::Json::string(components[i].source));
    arr.push(item);
  }
  spec.set("components", arr);
  return spec;
}

/// Основная длина волны профиля (для пересчёта d по Брэггу).
///
/// Берётся из того же спектра, что идёт в уточнение, — иначе d пиков и
/// положения линий считались бы по разным длинам волн.
double primaryWavelength(const xrd::Profile& profile, const Options& opts) {
  std::string note;
  const std::vector<xrd::SpectrumComponent> components =
      cliSpectrum(profile, opts, note);
  if (components.empty()) return 0.0;
  return components.front().wavelength_A;
}

/// Разбирает список ручных опор фона "x:y,x:y".
bool parseAnchors(const std::string& text,
                  std::vector<xrd::BackgroundAnchor>& anchors) {
  std::stringstream parts(text);
  std::string item;
  while (std::getline(parts, item, ',')) {
    if (item.empty()) continue;
    const std::size_t colon = item.find(':');
    if (colon == std::string::npos) return false;
    try {
      xrd::BackgroundAnchor anchor;
      anchor.two_theta_deg = std::stod(item.substr(0, colon));
      anchor.intensity = std::stod(item.substr(colon + 1));
      anchors.push_back(anchor);
    } catch (...) {
      return false;
    }
  }
  std::sort(anchors.begin(), anchors.end(),
            [](const xrd::BackgroundAnchor& a, const xrd::BackgroundAnchor& b) {
              return a.two_theta_deg < b.two_theta_deg;
            });
  return true;
}

/// Конфигурация фона из аргументов командной строки.
xrd::BackgroundConfig backgroundConfig(const Options& opts) {
  xrd::BackgroundConfig cfg;
  cfg.method = optString(opts, "method", "polynomial");
  cfg.degree = optInt(opts, "degree", cfg.degree);
  cfg.iterations = optInt(opts, "iterations", cfg.iterations);
  cfg.exclude_sigma = optDouble(opts, "exclude-sigma", cfg.exclude_sigma);
  cfg.snip_iterations = optInt(opts, "snip-iterations", cfg.snip_iterations);
  cfg.snip_window_deg = optDouble(opts, "snip-window", cfg.snip_window_deg);
  cfg.interpolation = optString(opts, "interpolation", cfg.interpolation);
  cfg.boundary = optString(opts, "boundary", cfg.boundary);
  return cfg;
}

/// Параметры поиска пиков из аргументов командной строки.
xrd::PeakConfig peakConfig(const Options& opts) {
  xrd::PeakConfig cfg;
  cfg.threshold_mode = optString(opts, "threshold-mode", cfg.threshold_mode);
  cfg.min_height_fraction = optDouble(opts, "min-height", cfg.min_height_fraction);
  cfg.min_height_absolute = optDouble(opts, "min-height-absolute", cfg.min_height_absolute);
  cfg.min_prominence_fraction =
      optDouble(opts, "min-prominence", cfg.min_prominence_fraction);
  cfg.min_distance_deg = optDouble(opts, "min-distance", cfg.min_distance_deg);
  cfg.smoothing_window_points = optInt(opts, "smooth-window", cfg.smoothing_window_points);
  cfg.smoothing_polyorder = optInt(opts, "smooth-poly", cfg.smoothing_polyorder);
  return cfg;
}

/// Общий путь подготовки профиля для команд командной строки.
///
/// Фон → I_corr → I_smooth (по сегментам) → пики по I_smooth: тот же
/// порядок, что и в нативном окне, потому что используется один и тот же
/// код ядра (xrd::AnalysisService::prepare_profile). Вторая копия расчёта
/// в командной строке не заводится.
xrd::PreparedProfile prepareProfileForCli(const xrd::Profile& profile,
                                          const Options& opts,
                                          const xrd::BackgroundConfig& background,
                                          const xrd::PeakConfig& peaks_config,
                                          bool smooth_enabled) {
  xrd::Measurement measurement;
  measurement.profile = profile;
  xrd::PreparationOptions options;
  options.background = background;
  options.peaks = peaks_config;
  options.smooth = smooth_enabled;
  if (has(opts, "smooth-window-deg")) {
    options.smooth_window_deg = optDouble(opts, "smooth-window-deg", 0.0);
  }
  std::string spectrum_note;
  options.spectrum = cliSpectrum(profile, opts, spectrum_note);
  xrd::ManualEdits edits;
  if (has(opts, "anchors")) {
    parseAnchors(optString(opts, "anchors", ""), edits.background_anchors);
  }
  const xrd::AnalysisService service;
  return service.prepare_profile(measurement, options, edits);
}

/// Площадь пика интегралом сигнала после вычитания фона.
double peakArea(const std::vector<double>& x, const std::vector<double>& corrected,
                double left_deg, double right_deg) {
  double area = 0.0;
  bool inside = false;
  for (std::size_t i = 0; i + 1 < x.size() && i + 1 < corrected.size(); ++i) {
    if (!inside && x[i] >= left_deg) inside = true;
    if (inside) {
      area += 0.5 * (corrected[i] + corrected[i + 1]) * (x[i + 1] - x[i]);
      if (x[i + 1] > right_deg) break;
    }
  }
  return area;
}

/// Печатает сообщение об ошибке и её причину.
void reportError(const std::string& what, const std::string& reason) {
  std::cerr << "Ошибка: " << what;
  if (!reason.empty()) std::cerr << " — " << reason;
  std::cerr << "\n";
}

/// Сохраняет JSON: в файл или в stdout.
bool emitJson(const Options& opts, const xrd::Json& root) {
  const std::string text = root.dump(2);
  const std::string outPath = optString(opts, "out", "");
  if (outPath.empty()) {
    std::cout << text << "\n";
    return true;
  }
  if (!writeWholeFile(outPath, text + "\n")) {
    reportError("не удалось записать файл", outPath);
    return false;
  }
  return true;
}

/// Команда profile: чтение файла и вывод профиля в JSON.
int commandProfile(const Options& opts) {
  const std::string input = optString(opts, "input", opts.positional.empty() ? "" : opts.positional[0]);
  if (input.empty()) {
    printCommandUsage("profile");
    return 2;
  }
  const xrd::ProfileRead read = xrd::readProfileFile(input);
  if (!read.error.empty()) {
    reportError("не удалось прочитать профиль", read.error);
    return 1;
  }
  const xrd::Profile& profile = read.profile;

  xrd::Json root = envelope("profile");
  root.set("sample_id", xrd::Json::string(
      optString(opts, "sample-id", profile.sample_id.empty() ? "" : profile.sample_id)));
  xrd::Json source = xrd::Json::object();
  source.set("path", xrd::Json::string(profile.source_path));
  source.set("kind", xrd::Json::string(profile.source_kind));
  xrd::Json headerLines = xrd::Json::array();
  for (std::size_t i = 0; i < profile.header_lines.size(); ++i) {
    headerLines.push(xrd::Json::string(profile.header_lines[i]));
  }
  source.set("header_lines", headerLines);
  root.set("source", source);
  root.set("n_points", xrd::Json::integer(static_cast<long long>(profile.size())));
  root.set("two_theta_deg", numberArray(profile.two_theta_deg));
  root.set("intensity", numberArray(profile.intensity));
  if (profile.has_sigma) {
    root.set("sigma", numberArray(profile.sigma));
    root.set("sigma_reason", xrd::Json::null());
  } else {
    root.set("sigma", xrd::Json::null());
    root.set("sigma_reason", xrd::Json::string(
        profile.sigma_reason.empty()
            ? "в файле отсутствуют неопределённости интенсивностей (σ)"
            : profile.sigma_reason));
  }
  xrd::Json range = xrd::Json::array();
  range.push(xrd::Json::number(profile.two_theta_min()));
  range.push(xrd::Json::number(profile.two_theta_max()));
  root.set("two_theta_range_deg", range);
  root.set("step_deg", xrd::Json::number(profile.step_mean()));
  root.set("uniform", xrd::Json::boolean(profile.uniform()));
  root.set("wavelength", spectrumJson(profile, opts, has(opts, "doublet"),
                                     optDouble(opts, "ratio", 0.5)));
  xrd::Json tail = xrd::Json::object();
  tail.set("present", xrd::Json::boolean(profile.has_tail));
  tail.set("raw", xrd::Json::string(profile.tail_raw));
  tail.set("meaning", xrd::Json::string("хвост файла, не данные"));
  root.set("tail", tail);
  xrd::Json config = xrd::Json::object();
  config.set("doublet", xrd::Json::boolean(has(opts, "doublet")));
  config.set("ratio", xrd::Json::number(optDouble(opts, "ratio", 0.5)));
  root.set("config", config);

  xrd::Json warnings = xrd::Json::array();
  for (std::size_t i = 0; i < read.warnings.size(); ++i) {
    warnings.push(xrd::Json::string(read.warnings[i]));
  }
  root.set("warnings", warnings);

  if (!emitJson(opts, root)) return 1;

  const std::string csvPath = optString(opts, "csv", "");
  if (!csvPath.empty()) {
    std::vector<std::string> header;
    header.push_back("two_theta_deg");
    header.push_back("intensity");
    if (profile.has_sigma) header.push_back("sigma");
    std::vector<std::vector<std::string>> rows;
    rows.reserve(profile.size());
    for (std::size_t i = 0; i < profile.size(); ++i) {
      std::vector<std::string> row;
      row.push_back(num(profile.two_theta_deg[i]));
      row.push_back(num(profile.intensity[i]));
      if (profile.has_sigma) row.push_back(num(profile.sigma[i]));
      rows.push_back(row);
    }
    try {
      xrd::writeCsvFile(csvPath, header, rows);
    } catch (const std::exception& e) {
      reportError("не удалось записать CSV", e.what());
      return 1;
    }
  }
  return 0;
}

/// Команда cif: эталонная фаза по файлу CIF (контракт §4).
///
/// Читает CIF, раскрывает асимметричную единицу операциями симметрии,
/// считает структурные факторы и порошковые линии, оценивает коэффициент
/// рассеяния (I/Ic к корундуму) и выводит эталон в формате контракта §4.
int commandCif(const Options& opts) {
  const std::string input =
      optString(opts, "input", opts.positional.empty() ? "" : opts.positional[0]);
  if (input.empty()) {
    printCommandUsage("cif");
    return 2;
  }
  const double wavelength = optDouble(opts, "wavelength", 1.5406);
  const double d_min = optDouble(opts, "d-min", 1.0);
  const int max_index = optInt(opts, "max-index", 24);

  xrd::CifBlock block;
  std::string error;
  if (!xrd::readCif(input, block, error)) {
    reportError("не удалось прочитать CIF", error);
    return 1;
  }
  const xrd::CifStructure structure = xrd::structureFromCif(block, input);
  if (!(structure.cell.a > 0.0)) {
    reportError("в CIF нет параметров ячейки",
                "нужны теги _cell_length_a, _cell_length_b и _cell_length_c");
    return 1;
  }
  const std::vector<xrd::PowderLine> lines =
      xrd::powderLines(structure, wavelength, d_min, max_index);
  if (lines.empty()) {
    reportError("не найдено ни одной линии",
                "в диапазоне d ≥ " + num(d_min, 3) + " Å нет отражений");
    return 1;
  }

  xrd::PhaseScattering scattering =
      xrd::scatteringFromStructure(structure, wavelength, d_min, max_index);
  const xrd::PhaseScattering reference =
      xrd::corundumReference(wavelength, d_min, max_index);
  if (scattering.scattering > 0.0 && reference.scattering > 0.0) {
    scattering.rir_iic = 100.0 * scattering.scattering / reference.scattering;
    scattering.has_rir = true;
  } else {
    scattering.rir_reason =
        "недоступно: не определены число формульных единиц Z или молярная масса фазы";
  }

  std::string phase_id = optString(opts, "phase-id", "");
  if (phase_id.empty()) {
    const std::string cod = block.get({"_cod_database_code"});
    if (!cod.empty()) {
      phase_id = "COD-" + cod;
    } else {
      const std::size_t slash = input.find_last_of("/\\");
      const std::string stem =
          (slash == std::string::npos) ? input : input.substr(slash + 1);
      const std::size_t dot = stem.find_last_of('.');
      phase_id = (dot == std::string::npos) ? stem : stem.substr(0, dot);
    }
  }

  xrd::Json root = envelope("reference");
  root.set("phase_id", xrd::Json::string(phase_id));
  root.set("name", xrd::Json::string(structure.name));
  root.set("formula", xrd::Json::string(structure.formula));
  root.set("source", xrd::Json::string("cif:" + input));
  root.set("system", xrd::Json::string(structure.system));

  xrd::Json cell = xrd::Json::object();
  cell.set("a", xrd::Json::number(structure.cell.a));
  cell.set("b", xrd::Json::number(structure.cell.b));
  cell.set("c", xrd::Json::number(structure.cell.c));
  cell.set("alpha", xrd::Json::number(structure.cell.alpha));
  cell.set("beta", xrd::Json::number(structure.cell.beta));
  cell.set("gamma", xrd::Json::number(structure.cell.gamma));
  cell.set("volume_A3",
           xrd::Json::number(xrd::cellVolume(structure.geometry, structure.cell)));
  root.set("cell", cell);

  xrd::Json group = xrd::Json::object();
  if (structure.has_space_group_number) {
    group.set("number", xrd::Json::integer(structure.space_group_number));
  } else {
    group.set("number", xrd::Json::null());
    group.set("number_reason", xrd::Json::string(
        "номер пространственной группы в файле не указан и по символу не определён"));
  }
  group.set("symbol", xrd::Json::string(structure.space_group_symbol));
  root.set("space_group", group);

  xrd::Json reflections = xrd::Json::array();
  for (std::size_t i = 0; i < lines.size(); ++i) {
    const xrd::PowderLine& line = lines[i];
    xrd::Json item = xrd::Json::object();
    xrd::Json hkl = xrd::Json::array();
    hkl.push(xrd::Json::integer(line.hkl.h));
    hkl.push(xrd::Json::integer(line.hkl.k));
    hkl.push(xrd::Json::integer(line.hkl.l));
    item.set("hkl", hkl);
    item.set("two_theta_deg", xrd::Json::number(line.two_theta_deg));
    item.set("d_A", xrd::Json::number(line.d_A));
    item.set("intensity", xrd::Json::number(line.intensity));
    item.set("intensity_abs", xrd::Json::number(line.intensity_abs));
    item.set("multiplicity", xrd::Json::integer(line.multiplicity));
    reflections.push(item);
  }
  root.set("reflections", reflections);

  xrd::Json rir = xrd::Json::object();
  if (scattering.has_rir) {
    rir.set("value", xrd::Json::number(scattering.rir_iic));
    rir.set("source", xrd::Json::string("structure"));
    rir.set("note", xrd::Json::string("I/Ic относительно корундума (Al2O3, R-3c)"));
  } else {
    rir.set("value", xrd::Json::null());
    rir.set("source", xrd::Json::null());
    rir.set("reason", xrd::Json::string(scattering.rir_reason));
  }
  root.set("rir", rir);

  xrd::Json scatter = xrd::Json::object();
  scatter.set("z", xrd::Json::integer(scattering.z));
  scatter.set("molar_mass", xrd::Json::number(scattering.molar_mass));
  scatter.set("volume_A3", xrd::Json::number(scattering.volume_A3));
  scatter.set("density", xrd::Json::number(scattering.density));
  scatter.set("zmv", xrd::Json::number(scattering.zmv));
  scatter.set("scattering", xrd::Json::number(scattering.scattering));
  scatter.set("peak_intensity", xrd::Json::number(scattering.peak_intensity));
  scatter.set("peak_d_A", xrd::Json::number(scattering.peak_d_A));
  scatter.set("peak_two_theta_deg", xrd::Json::number(scattering.peak_two_theta_deg));
  scatter.set("peak_multiplicity", xrd::Json::integer(scattering.peak_multiplicity));
  scatter.set("wavelength_A", xrd::Json::number(wavelength));
  // массовый коэффициент поглощения (NIST XCOM) и поправка на поглощение
  const double mu_over_rho = xrd::phaseMuOverRho(structure.formula, wavelength);
  if (mu_over_rho > 0.0) {
    scatter.set("mu_over_rho", xrd::Json::number(mu_over_rho));
    scatter.set("absorption_correction",
                xrd::Json::number(xrd::absorptionCorrection(mu_over_rho)));
  } else {
    scatter.set("mu_over_rho", xrd::Json::null());
    scatter.set("mu_over_rho_reason", xrd::Json::string(
        "не удалось разобрать формулу фазы — массовый коэффициент поглощения "
        "не вычислен"));
  }
  root.set("scattering", scatter);

  xrd::Json notes = xrd::Json::array();
  for (std::size_t i = 0; i < structure.notes.size(); ++i) {
    notes.push(xrd::Json::string(structure.notes[i]));
  }
  for (std::size_t i = 0; i < scattering.notes.size(); ++i) {
    notes.push(xrd::Json::string(scattering.notes[i]));
  }
  root.set("notes", notes);

  xrd::Json config = xrd::Json::object();
  config.set("wavelength_A", xrd::Json::number(wavelength));
  config.set("d_min", xrd::Json::number(d_min));
  config.set("max_index", xrd::Json::integer(max_index));
  root.set("config", config);

  if (!emitJson(opts, root)) return 1;

  const std::string csvPath = optString(opts, "csv", "");
  if (!csvPath.empty()) {
    std::vector<std::string> header;
    header.push_back("hkl_h");
    header.push_back("hkl_k");
    header.push_back("hkl_l");
    header.push_back("d_A");
    header.push_back("two_theta_deg");
    header.push_back("intensity");
    header.push_back("intensity_abs");
    header.push_back("multiplicity");
    std::vector<std::vector<std::string>> rows;
    for (std::size_t i = 0; i < lines.size(); ++i) {
      const xrd::PowderLine& line = lines[i];
      std::vector<std::string> row;
      row.push_back(std::to_string(line.hkl.h));
      row.push_back(std::to_string(line.hkl.k));
      row.push_back(std::to_string(line.hkl.l));
      row.push_back(num(line.d_A));
      row.push_back(num(line.two_theta_deg));
      row.push_back(num(line.intensity));
      row.push_back(num(line.intensity_abs));
      row.push_back(std::to_string(line.multiplicity));
      rows.push_back(row);
    }
    try {
      xrd::writeCsvFile(csvPath, header, rows);
    } catch (const std::exception& e) {
      reportError("не удалось записать CSV", e.what());
      return 1;
    }
  }

  const std::string phasesPath = optString(opts, "phases-out", "");
  if (!phasesPath.empty()) {
    xrd::Json phases_root = envelope("reference_phases");
    xrd::Json array = xrd::Json::array();
    xrd::Json item = xrd::Json::object();
    item.set("phase_id", xrd::Json::string(phase_id));
    item.set("name", xrd::Json::string(structure.name));
    item.set("source", xrd::Json::string("cif:" + input));
    // Система берётся по геометрии ячейки — так же, как в окне: иначе
    // модель фаз и окно считали бы одну и ту же структуру по-разному.
    item.set("system", xrd::Json::string(xrd::crystalSystemName(structure.geometry)));
    xrd::Json phase_cell = xrd::Json::object();
    phase_cell.set("a", xrd::Json::number(structure.cell.a));
    phase_cell.set("b", xrd::Json::number(structure.cell.b));
    phase_cell.set("c", xrd::Json::number(structure.cell.c));
    phase_cell.set("alpha", xrd::Json::number(structure.cell.alpha));
    phase_cell.set("beta", xrd::Json::number(structure.cell.beta));
    phase_cell.set("gamma", xrd::Json::number(structure.cell.gamma));
    item.set("cell", phase_cell);
    xrd::Json hkl_array = xrd::Json::array();
    xrd::Json intensities = xrd::Json::array();
    for (std::size_t i = 0; i < lines.size(); ++i) {
      const xrd::PowderLine& line = lines[i];
      xrd::Json triple = xrd::Json::array();
      triple.push(xrd::Json::integer(line.hkl.h));
      triple.push(xrd::Json::integer(line.hkl.k));
      triple.push(xrd::Json::integer(line.hkl.l));
      hkl_array.push(triple);
      intensities.push(xrd::Json::number(line.intensity));
    }
    item.set("hkl", hkl_array);
    item.set("reference_intensities", intensities);
    xrd::Json phase_rir = xrd::Json::object();
    if (scattering.has_rir) {
      phase_rir.set("value", xrd::Json::number(scattering.rir_iic));
      phase_rir.set("source", xrd::Json::string("structure"));
    } else {
      phase_rir.set("value", xrd::Json::null());
      phase_rir.set("reason", xrd::Json::string(scattering.rir_reason));
    }
    item.set("rir", phase_rir);
    array.push(item);
    phases_root.set("phases", array);
    if (!writeWholeFile(phasesPath, phases_root.dump(2) + "\n")) {
      reportError("не удалось записать файл фаз", phasesPath);
      return 1;
    }
  }
  return 0;
}

/// Команда background: расчёт фона и вывод кривой фона.
int commandBackground(const Options& opts) {
  const std::string input = optString(opts, "input", opts.positional.empty() ? "" : opts.positional[0]);
  if (input.empty()) {
    printCommandUsage("background");
    return 2;
  }
  const xrd::ProfileRead read = xrd::readProfileFile(input);
  if (!read.error.empty()) {
    reportError("не удалось прочитать профиль", read.error);
    return 1;
  }
  const xrd::Profile& profile = read.profile;
  const xrd::BackgroundConfig cfg = backgroundConfig(opts);

  std::vector<xrd::BackgroundAnchor> anchors;
  if (has(opts, "anchors")) {
    if (!parseAnchors(optString(opts, "anchors", ""), anchors)) {
      reportError("не разобраны опорные точки фона",
                  "ожидается список вида 12.4:95,30.1:120");
      return 2;
    }
  }
  if (cfg.method == "manual" && anchors.empty()) {
    reportError("метод manual требует опорных точек", "задайте --anchors");
    return 2;
  }

  std::vector<double> weights;
  const std::vector<double> background =
      xrd::computeBackground(profile.two_theta_deg, profile.intensity, weights, cfg, anchors);

  xrd::Json root = envelope("background");
  root.set("method", xrd::Json::string(cfg.method));
  xrd::Json params = xrd::Json::object();
  params.set("degree", xrd::Json::integer(cfg.degree));
  params.set("iterations", xrd::Json::integer(cfg.iterations));
  params.set("exclude_sigma", xrd::Json::number(cfg.exclude_sigma));
  params.set("snip_iterations", xrd::Json::integer(cfg.snip_iterations));
  params.set("snip_window_deg", xrd::Json::number(cfg.snip_window_deg));
  root.set("params", params);
  xrd::Json anchorArr = xrd::Json::array();
  for (std::size_t i = 0; i < anchors.size(); ++i) {
    xrd::Json item = xrd::Json::object();
    item.set("two_theta_deg", xrd::Json::number(anchors[i].two_theta_deg));
    item.set("intensity", xrd::Json::number(anchors[i].intensity));
    item.set("manual", xrd::Json::boolean(true));
    anchorArr.push(item);
  }
  root.set("anchors", anchorArr);
  xrd::Json spline = xrd::Json::object();
  spline.set("kind", xrd::Json::string(cfg.interpolation));
  spline.set("boundary", xrd::Json::string(cfg.boundary));
  root.set("spline", spline);
  root.set("applied", xrd::Json::boolean(true));
  root.set("source", xrd::Json::string(cfg.method == "manual" ? "manual" : "calculated"));
  root.set("n_points", xrd::Json::integer(static_cast<long long>(background.size())));
  root.set("two_theta_deg", numberArray(profile.two_theta_deg));
  root.set("background_intensity", numberArray(background));
  std::vector<double> corrected(profile.intensity.size(), 0.0);
  for (std::size_t i = 0; i < corrected.size() && i < background.size(); ++i) {
    corrected[i] = profile.intensity[i] - background[i];
  }
  root.set("corrected_intensity", numberArray(corrected));

  if (!emitJson(opts, root)) return 1;

  const std::string csvPath = optString(opts, "csv", "");
  if (!csvPath.empty()) {
    std::vector<std::string> header;
    header.push_back("two_theta_deg");
    header.push_back("intensity");
    header.push_back("background");
    header.push_back("corrected");
    std::vector<std::vector<std::string>> rows;
    for (std::size_t i = 0; i < profile.size(); ++i) {
      std::vector<std::string> row;
      row.push_back(num(profile.two_theta_deg[i]));
      row.push_back(num(profile.intensity[i]));
      row.push_back(i < background.size() ? num(background[i]) : std::string(""));
      row.push_back(i < corrected.size() ? num(corrected[i]) : std::string(""));
      rows.push_back(row);
    }
    try {
      xrd::writeCsvFile(csvPath, header, rows);
    } catch (const std::exception& e) {
      reportError("не удалось записать CSV", e.what());
      return 1;
    }
  }
  return 0;
}

/// Команда peaks: поиск пиков над фоном.
int commandPeaks(const Options& opts) {
  const std::string input = optString(opts, "input", opts.positional.empty() ? "" : opts.positional[0]);
  if (input.empty()) {
    printCommandUsage("peaks");
    return 2;
  }
  const xrd::ProfileRead read = xrd::readProfileFile(input);
  if (!read.error.empty()) {
    reportError("не удалось прочитать профиль", read.error);
    return 1;
  }
  const xrd::Profile& profile = read.profile;

  xrd::BackgroundConfig bg = backgroundConfig(opts);
  bg.method = optString(opts, "background-method", bg.method);
  bg.degree = optInt(opts, "background-degree", bg.degree);

  xrd::PeakConfig cfg = peakConfig(opts);
  // Окно сглаживания можно задать в градусах 2θ — тогда число точек
  // пересчитывается по шагу сетки образца (как в окне). По умолчанию окно
  // задаётся в точках.
  if (has(opts, "smooth-window-deg")) {
    const double width_deg = optDouble(opts, "smooth-window-deg", 0.0);
    const double step = profile.step_mean();
    if (!(width_deg > 0.0) || !(step > 0.0)) {
      reportError("не удалось пересчитать окно сглаживания в градусах",
                  "окно: " + std::to_string(width_deg) + "°, шаг сетки: " +
                      std::to_string(step) + "°");
      return 1;
    }
  }
  // Сглаживание — независимая операция: без него сигнал детекции равен
  // сигналу за вычетом фона (I_corr) без скрытой фильтрации.
  const bool smooth_enabled = !has(opts, "no-smooth");
  // Подготовка идёт общим кодом ядра: тот же порядок «фон → I_corr →
  // I_smooth → пики», что и в нативном окне.
  const xrd::PreparedProfile prepared =
      prepareProfileForCli(profile, opts, bg, cfg, smooth_enabled);
  if (!prepared.ok()) {
    reportError("не удалось подготовить профиль", prepared.error);
    return 1;
  }
  const std::vector<double>& background = prepared.background;
  const std::vector<double>& corrected = prepared.corrected;
  const std::vector<xrd::Peak>& peaks = prepared.peaks;
  const double wavelength = primaryWavelength(profile, opts);

  xrd::Json root = envelope("peaks");
  xrd::Json arr = xrd::Json::array();
  for (std::size_t i = 0; i < peaks.size(); ++i) {
    const xrd::Peak& p = peaks[i];
    xrd::Json item = xrd::Json::object();
    item.set("index", xrd::Json::integer(p.index));
    item.set("two_theta_deg", xrd::Json::number(p.two_theta_deg));
    item.set("intensity", xrd::Json::number(p.intensity));
    item.set("area", xrd::Json::number(
        peakArea(profile.two_theta_deg, corrected, p.left_base_two_theta_deg,
                 p.right_base_two_theta_deg)));
    item.set("fwhm_deg", xrd::Json::number(p.fwhm_deg));
    if (wavelength > 0.0) {
      item.set("d_A", xrd::Json::number(p.d_A));
    } else {
      item.set("d_A", xrd::Json::null());
      item.set("d_reason", xrd::Json::string(
          "длина волны неизвестна — d по Брэггу не вычислено"));
    }
    item.set("snr", xrd::Json::number(p.snr_after));
    item.set("source", xrd::Json::string("detected"));
    item.set("fwhm_source", xrd::Json::string("detected"));
    item.set("prominence", xrd::Json::number(p.prominence));
    item.set("intensity_raw", xrd::Json::number(p.intensity_raw));
    item.set("background", xrd::Json::number(p.background));
    item.set("intensity_corrected", xrd::Json::number(p.intensity_corrected));
    item.set("snr_before", xrd::Json::number(p.snr_before));
    item.set("snr_after", xrd::Json::number(p.snr_after));
    item.set("left_base_two_theta_deg", xrd::Json::number(p.left_base_two_theta_deg));
    item.set("right_base_two_theta_deg", xrd::Json::number(p.right_base_two_theta_deg));
    arr.push(item);
  }
  root.set("peaks", arr);
  root.set("n_points", xrd::Json::integer(static_cast<long long>(profile.size())));
  root.set("two_theta_deg", numberArray(profile.two_theta_deg));
  root.set("background_intensity", numberArray(background));
  root.set("corrected_intensity", numberArray(corrected));
  // Сглаженный сигнал детекции — по этому массиву ищутся пики.
  root.set("smoothed_intensity", numberArray(prepared.smoothed));
  xrd::Json config = xrd::Json::object();
  config.set("threshold_mode", xrd::Json::string(cfg.threshold_mode));
  config.set("min_height_fraction", xrd::Json::number(cfg.min_height_fraction));
  config.set("min_prominence_fraction", xrd::Json::number(cfg.min_prominence_fraction));
  config.set("min_distance_deg", xrd::Json::number(cfg.min_distance_deg));
  config.set("smoothing_window_points",
               xrd::Json::integer(prepared.smooth_settings.window_points));
  config.set("smoothing_polyorder", xrd::Json::integer(cfg.smoothing_polyorder));
  // Единицы окон показаны явно: окно сглаживания задано в точках, его
  // угловой охват — в градусах 2θ; минимальное расстояние между пиками —
  // в градусах 2θ.
  config.set("smoothing_enabled", xrd::Json::boolean(smooth_enabled));
  {
    const double step = profile.step_mean();
    config.set("step_deg", xrd::Json::number(step));
    config.set("smoothing_window_deg", xrd::Json::number(
        prepared.smooth_settings.window_deg > 0.0
            ? prepared.smooth_settings.window_deg
            : (step > 0.0 ? step * prepared.smooth_settings.window_points : 0.0)));
    config.set("smoothing_window_points_used",
               xrd::Json::integer(prepared.smooth_settings.window_points_used));
    config.set("smoothing_note", xrd::Json::string(prepared.smooth_settings.note));
    config.set("n_segments", xrd::Json::integer(
        static_cast<long long>(prepared.segments.size())));
    config.set("order", xrd::Json::string(
        "фон → I_corr = I_raw − B → I_smooth = Smooth(I_corr) (по сегментам) → "
        "пики по I_smooth"));
    config.set("units", xrd::Json::string(
        "smoothing_window_points — точки; smoothing_window_deg и min_distance_deg — "
        "градусы 2θ; snip_window — градусы 2θ"));
  }
  config.set("background_method", xrd::Json::string(bg.method));
  config.set("background_degree", xrd::Json::integer(bg.degree));
  config.set("wavelength_A", xrd::Json::number(wavelength));
  root.set("config", config);

  if (!emitJson(opts, root)) return 1;

  const std::string csvPath = optString(opts, "csv", "");
  if (!csvPath.empty()) {
    std::vector<std::string> header;
    header.push_back("index");
    header.push_back("two_theta_deg");
    header.push_back("intensity");
    header.push_back("area");
    header.push_back("fwhm_deg");
    header.push_back("d_A");
    header.push_back("snr");
    header.push_back("source");
    header.push_back("fwhm_source");
    std::vector<std::vector<std::string>> rows;
    for (std::size_t i = 0; i < peaks.size(); ++i) {
      const xrd::Peak& p = peaks[i];
      std::vector<std::string> row;
      row.push_back(std::to_string(p.index));
      row.push_back(num(p.two_theta_deg));
      row.push_back(num(p.intensity));
      row.push_back(num(peakArea(profile.two_theta_deg, corrected,
                                p.left_base_two_theta_deg, p.right_base_two_theta_deg)));
      row.push_back(num(p.fwhm_deg));
      row.push_back(num(p.d_A));
      row.push_back(num(p.snr_after));
      row.push_back("detected");
      row.push_back("detected");
      rows.push_back(row);
    }
    try {
      xrd::writeCsvFile(csvPath, header, rows);
    } catch (const std::exception& e) {
      reportError("не удалось записать CSV", e.what());
      return 1;
    }
  }
  return 0;
}

/// Команда metrics: Rp, Rwp и статистика по двум профилям.
int commandMetrics(const Options& opts) {
  const std::string observedPath = optString(opts, "observed", "");
  const std::string calculatedPath = optString(opts, "calculated", "");
  if (observedPath.empty() || calculatedPath.empty()) {
    printCommandUsage("metrics");
    return 2;
  }
  const xrd::ProfileRead observedRead = xrd::readProfileFile(observedPath);
  if (!observedRead.error.empty()) {
    reportError("не удалось прочитать наблюдаемый профиль", observedRead.error);
    return 1;
  }
  const xrd::ProfileRead calculatedRead = xrd::readProfileFile(calculatedPath);
  if (!calculatedRead.error.empty()) {
    reportError("не удалось прочитать расчётный профиль", calculatedRead.error);
    return 1;
  }
  if (observedRead.profile.size() != calculatedRead.profile.size()) {
    reportError("число точек наблюдаемого и расчётного профилей различается",
                std::to_string(observedRead.profile.size()) + " и " +
                    std::to_string(calculatedRead.profile.size()));
    return 1;
  }

  std::vector<double> sigma;
  bool hasSigma = false;
  std::string sigmaReason = "файл не содержит σ";
  std::vector<double> sigmaAngles;
  if (has(opts, "sigma")) {
    const xrd::ProfileRead sigmaRead = xrd::readProfileFile(optString(opts, "sigma", ""));
    if (!sigmaRead.error.empty()) {
      reportError("не удалось прочитать файл неопределённостей", sigmaRead.error);
      return 1;
    }
    sigma = sigmaRead.profile.intensity;
    sigmaAngles = sigmaRead.profile.two_theta_deg;
    hasSigma = sigma.size() == observedRead.profile.size();
    if (!hasSigma) {
      sigma.clear();
      sigmaReason = "число неопределённостей не совпадает с числом точек профиля";
    }
  } else if (observedRead.profile.has_sigma) {
    sigma = observedRead.profile.sigma;
    hasSigma = sigma.size() == observedRead.profile.size();
  }

  // Сверка угловых координат: совпадения числа строк недостаточно — при
  // расхождении углов сообщается индекс и углы первой расходящейся точки.
  const double gridTolerance = optDouble(opts, "angle-tolerance", 1e-6);
  const xrd::AngleGridCheck grid = xrd::checkAngleGrids(
      observedRead.profile.two_theta_deg, calculatedRead.profile.two_theta_deg, sigmaAngles,
      gridTolerance);
  if (!grid.ok) {
    reportError("угловые сетки профилей не совпадают", grid.error);
    return 1;
  }

  // Схема весов: при известных σ — веса 1/σᵢ² (как в полнопрофильном
  // уточнении), иначе единичные. Схему можно задать явно: --weights.
  const std::string weightsOption = optString(opts, "weights", "auto");
  std::vector<double> weights;
  std::string weightsScheme = xrd::kWeightsUnit;
  if (weightsOption == xrd::kWeightsUnit) {
    // Явно запрошенные единичные веса: веса 1/σᵢ² не применяются.
    weightsScheme = xrd::kWeightsUnit;
  } else if (weightsOption == xrd::kWeightsFromSigma) {
    if (!hasSigma) {
      reportError("схема весов poisson_from_sigma требует неопределённостей (σ)",
                  "файл с σ не задан, в наблюдаемом профиле столбца σ нет");
      return 1;
    }
    weightsScheme = xrd::kWeightsFromSigma;
  } else if (weightsOption != "auto") {
    reportError("неизвестная схема весов",
                weightsOption + " (допустимо: auto, unit, poisson_from_sigma)");
    return 1;
  } else if (hasSigma) {
    weightsScheme = xrd::kWeightsFromSigma;
  }
  if (weightsScheme == xrd::kWeightsFromSigma) {
    weights.resize(sigma.size());
    for (std::size_t i = 0; i < sigma.size(); ++i) {
      weights[i] = 1.0 / (sigma[i] * sigma[i]);
    }
  } else {
    // Явные единичные веса: общая реализация не выводит их из σ.
    weights.assign(observedRead.profile.size(), 1.0);
  }

  const int nParams = optInt(opts, "params", 0);
  // Метрики считает та же функция, что и полнопрофильное уточнение
  // (xrd/metrics.hpp) — определения в отчётах не могут разойтись.
  xrd::MetricsInput metrics_input;
  metrics_input.observed = &observedRead.profile.intensity;
  metrics_input.calculated = &calculatedRead.profile.intensity;
  metrics_input.weights = weights.empty() ? nullptr : &weights;
  metrics_input.sigma = hasSigma ? &sigma : nullptr;
  metrics_input.n_independent_parameters = nParams;
  metrics_input.weights_scheme = weightsScheme;
  if (!hasSigma) metrics_input.sigma_reason = sigmaReason;
  metrics_input.r_factor_scale =
      "шкала переданного наблюдаемого профиля: фон из Icalc не вычитается, "
      "остаток считается как Iнабл − Icalc";
  metrics_input.point_set_note =
      "точки переданных профилей: N = " +
      std::to_string(observedRead.profile.size()) +
      " (профили должны иметь одинаковую угловую сетку — это проверено); "
      "остаток и все метрики считаются по этому же набору точек";
  metrics_input.weights_note =
      (weightsScheme == xrd::kWeightsUnit)
          ? "равные веса (wᵢ = 1): Σwᵢ·ΔIᵢ² = SSE — это значение целевой "
            "функции; статистические величины χ², χ²red, Rexp и GOF требуют "
            "весов 1/σᵢ²"
          : "веса 1/σᵢ² (столбец σ): Σwᵢ·ΔIᵢ² = χ² — это значение целевой "
            "функции; GOF² = χ²red выполняется при этих весах";
  const xrd::QualityMetrics m = xrd::computeMetricsCore(metrics_input);

  xrd::Json root = envelope("metrics");
  xrd::Json metrics = xrd::Json::object();
  metrics.set("Rp", xrd::Json::number(m.Rp));
  metrics.set("Rwp", xrd::Json::number(m.Rwp));
  metrics.set("SSE", xrd::Json::number(m.SSE));
  metrics.set("RMSE", xrd::Json::number(m.RMSE));
  metrics.set("weighted_SSE", xrd::Json::number(m.weighted_SSE));
  metrics.set("Rexp", m.has_Rexp ? xrd::Json::number(m.Rexp) : xrd::Json::null());
  metrics.set("GOF", m.has_GOF ? xrd::Json::number(m.GOF) : xrd::Json::null());
  metrics.set("chi2", m.has_chi2 ? xrd::Json::number(m.chi2) : xrd::Json::null());
  metrics.set("chi2_red",
              m.has_chi2_red ? xrd::Json::number(m.chi2_red) : xrd::Json::null());
  metrics.set("n_observations", xrd::Json::integer(m.n_observations));
  metrics.set("n_independent_parameters", xrd::Json::integer(m.n_independent_parameters));
  metrics.set("n_degrees_of_freedom", xrd::Json::integer(m.n_degrees_of_freedom));
  metrics.set("weights_scheme", xrd::Json::string(m.weights_scheme));
  metrics.set("weights_scheme_label", xrd::Json::string(m.weights_scheme_label));
  metrics.set("r_factor_scale", xrd::Json::string(m.r_factor_scale));
  metrics.set("weights_match_sigma", xrd::Json::boolean(m.weights_match_sigma));
  root.set("metrics", metrics);
  // Значение целевой функции (Σwᵢ·ΔIᵢ²) — его показывают отдельно от
  // статистических величин: при равных весах именно он несёт информацию о
  // согласии модели с данными.
  xrd::Json objective = xrd::Json::object();
  objective.set("name", xrd::Json::string(m.objective_name));
  objective.set("value", xrd::Json::number(m.weighted_SSE));
  objective.set("weights_scheme", xrd::Json::string(m.weights_scheme));
  objective.set("note", xrd::Json::string(m.weights_note));
  root.set("objective", objective);
  xrd::Json point_set = xrd::Json::object();
  point_set.set("n_selected", xrd::Json::integer(m.n_observations));
  point_set.set("n_total", xrd::Json::integer(m.n_observations));
  point_set.set("note", xrd::Json::string(m.point_set_note));
  root.set("point_set", point_set);
  xrd::Json reasons = xrd::Json::object();
  if (!m.has_Rexp) reasons.set("Rexp", xrd::Json::string(m.Rexp_reason));
  if (!m.has_GOF) reasons.set("GOF", xrd::Json::string(m.GOF_reason));
  if (!m.has_chi2) reasons.set("chi2", xrd::Json::string(m.chi2_reason));
  if (!m.has_chi2_red) reasons.set("chi2_red", xrd::Json::string(m.chi2_red_reason));
  if (!m.Rp_reason.empty()) reasons.set("Rp", xrd::Json::string(m.Rp_reason));
  if (!m.Rwp_reason.empty()) reasons.set("Rwp", xrd::Json::string(m.Rwp_reason));
  if (!m.size_reason.empty()) reasons.set("size", xrd::Json::string(m.size_reason));
  if (!m.weights_reason.empty()) reasons.set("weights", xrd::Json::string(m.weights_reason));
  root.set("metrics_reasons", reasons);
  root.set("weights_scheme", xrd::Json::string(m.weights_scheme));
  root.set("weights_scheme_label", xrd::Json::string(m.weights_scheme_label));
  root.set("n_observations", xrd::Json::integer(m.n_observations));
  root.set("n_independent_parameters", xrd::Json::integer(m.n_independent_parameters));
  root.set("n_degrees_of_freedom", xrd::Json::integer(m.n_degrees_of_freedom));
  if (!hasSigma) {
    root.set("sigma_reason", xrd::Json::string(sigmaReason));
  }
  // Сверка угловых сеток: совпадения числа строк недостаточно.
  xrd::Json grids = xrd::Json::object();
  grids.set("status", xrd::Json::string("совпадают"));
  grids.set("tolerance_deg", xrd::Json::number(gridTolerance));
  grids.set("n_points",
             xrd::Json::integer(static_cast<long long>(observedRead.profile.size())));
  grids.set("sigma_checked", xrd::Json::boolean(!sigmaAngles.empty()));
  root.set("angle_grids", grids);
  xrd::Json config = xrd::Json::object();
  config.set("observed", xrd::Json::string(observedPath));
  config.set("calculated", xrd::Json::string(calculatedPath));
  config.set("sigma_file", has(opts, "sigma") ? xrd::Json::string(optString(opts, "sigma", ""))
                                             : xrd::Json::null());
  root.set("config", config);

  if (!emitJson(opts, root)) return 1;
  return 0;
}

#ifdef XRD_WITH_ENGINE

/// Читает список эталонных фаз из JSON (контракт §4 «reference»).
///
/// Разбор модели живёт в ядре (xrd/model_io.hpp): командная строка и
/// настольное окно читают одни и те же поля одним и тем же кодом.
std::vector<xrd::ReferencePhase> parsePhases(const xrd::Json& root) {
  return xrd::parseReferencePhases(root);
}

/// Читает файл с эталонами и возвращает фазы.
bool loadPhases(const std::string& path, std::vector<xrd::ReferencePhase>& phases,
                std::string& error) {
  std::ifstream stream{xrd::existingPath(path)};
  if (!stream) {
    error = "не удалось открыть файл: " + path;
    return false;
  }
  std::ostringstream buffer;
  buffer << stream.rdbuf();
  std::string parse_error;
  const xrd::Json root = xrd::Json::parse(buffer.str(), &parse_error);
  if (!parse_error.empty()) {
    error = "не удалось разобрать JSON (" + path + "): " + parse_error;
    return false;
  }
  phases = parsePhases(root);
  if (phases.empty()) {
    error = "в файле нет ни одной фазы: " + path;
    return false;
  }
  return true;
}

/// Конфигурация уточнения из аргументов командной строки.
xrd::RefineConfig refineConfig(const Options& opts) {
  xrd::RefineConfig cfg;
  cfg.method = optString(opts, "method", cfg.method);
  cfg.width_model = optString(opts, "width-model", cfg.width_model);
  cfg.profile_model = optString(opts, "profile-model", cfg.profile_model);
  cfg.background_mode = optString(opts, "background-mode", cfg.background_mode);
  cfg.weights_scheme = optString(opts, "weights", cfg.weights_scheme);
  cfg.fwhm_deg = optDouble(opts, "fwhm", cfg.fwhm_deg);
  cfg.mixing = optDouble(opts, "mixing", cfg.mixing);
  cfg.max_iterations = optInt(opts, "max-iter", cfg.max_iterations);
  cfg.inner_iterations = optInt(opts, "inner-iter", cfg.inner_iterations);
  cfg.refine_cell = has(opts, "refine-cell");
  cfg.refine_zero_shift = has(opts, "refine-zero");
  cfg.output_threshold = optDouble(opts, "output-threshold", cfg.output_threshold);
  // Пуассоновская модель счётчиков включается только по явному выбору
  // пользователя (--counts): оговорка о применимости попадает в отчёт.
  cfg.counts = has(opts, "counts");
  return cfg;
}

/// Компоненты спектра излучения для уточнения.
///
/// Тот же спектр, что описан в отчёте команды (spectrumJson): один источник
/// излучения на весь расчёт.
std::vector<xrd::SpectrumComponent> engineSpectrum(const xrd::Profile& profile,
                                                   const Options& opts) {
  std::string note;
  return cliSpectrum(profile, opts, note);
}

#endif  // XRD_WITH_ENGINE

#ifdef XRD_WITH_ENGINE

/// Подробности по параметрам решётки фазы: начальное и конечное значения,
/// фактический статус (refined / fixed / unstable) и причина.
xrd::Json cellParameterDetailsJson(const std::vector<xrd::CellParameterResult>& items) {
    xrd::Json array = xrd::Json::array();
    for (const xrd::CellParameterResult& item : items) {
        xrd::Json entry = xrd::Json::object();
        entry.set("name", xrd::Json::string(item.name));
        entry.set("initial", xrd::Json::number(item.initial));
        entry.set("final", xrd::Json::number(item.final_value));
        entry.set("status", xrd::Json::string(item.status));
        entry.set("reason", item.reason.empty() ? xrd::Json::null()
                                                : xrd::Json::string(item.reason));
        entry.set("independent", xrd::Json::boolean(item.independent));
        entry.set("lower", xrd::Json::number(item.lower));
        entry.set("upper", xrd::Json::number(item.upper));
        // --- происхождение параметра (каждое поле отвечает на свой вопрос) ---
        entry.set("unit", xrd::Json::string(item.unit));
        entry.set("initial_source", xrd::Json::string(item.initial_source));
        entry.set("initial_source_label",
                  xrd::Json::string(xrd::cellSourceLabel(item.initial_source)));
        // Причина фиксации отделена от самого статуса: «задан симметрией»,
        // «зафиксирован пользователем» и «зафиксирован спецификацией фазы» —
        // разные причины, а не одно «fixed».
        entry.set("fix_cause", item.fix_cause.empty() ? xrd::Json::null()
                                                       : xrd::Json::string(item.fix_cause));
        entry.set("fix_cause_label", xrd::Json::string(
            xrd::cellFixCauseLabel(item.fix_cause)));
        entry.set("linked_to", item.linked_to.empty() ? xrd::Json::null()
                                                      : xrd::Json::string(item.linked_to));
        entry.set("refined", xrd::Json::boolean(item.refined));
        array.push(entry);
    }
    return array;
}

/// Сводка по статусам параметров решётки фазы: четыре НЕПЕРЕСЕКАЮЩИЕСЯ группы.
/// Нужна, чтобы по отчёту было видно, что именно уточнялось, что задано
/// симметрией, а что зафиксировано пользователем.
xrd::Json cellParameterStatusJson(const xrd::PhaseFit& fit) {
    xrd::Json item = xrd::Json::object();
    const auto names = [](const std::vector<std::string>& list) {
        xrd::Json array = xrd::Json::array();
        for (const std::string& name : list) array.push(xrd::Json::string(name));
        return array;
    };
    item.set("refined", names(fit.refined_parameters));
    item.set("fixed_by_symmetry", names(fit.symmetry_fixed_parameters));
    item.set("fixed_by_user", names(fit.user_fixed_parameters));
    item.set("fixed_by_phase_spec", names(fit.phase_spec_fixed_parameters));
    return item;
}

/// Команда refine: полнопрофильное уточнение по набору эталонных фаз.
int commandRefine(const Options& opts) {
  const std::string input =
      optString(opts, "input", opts.positional.empty() ? "" : opts.positional[0]);
  const std::string phasesPath = optString(opts, "phases", "");
  if (input.empty() || phasesPath.empty()) {
    printCommandUsage("refine");
    return 2;
  }
  const xrd::ProfileRead read = xrd::readProfileFile(input);
  if (!read.error.empty()) {
    reportError("не удалось прочитать профиль", read.error);
    return 1;
  }
  std::vector<xrd::ReferencePhase> phases;
  std::string error;
  if (!loadPhases(phasesPath, phases, error)) {
    reportError("не удалось прочитать эталоны", error);
    return 1;
  }

  const xrd::Profile& profile = read.profile;
  const xrd::RefineConfig cfg = refineConfig(opts);
  // Явно запрошенная схема весов по σ требует столбца неопределённостей —
  // иначе это ошибка, а не молчаливая подмена схемы.
  if (cfg.weights_scheme == xrd::kWeightsFromSigma && !profile.has_sigma) {
    reportError("схема весов poisson_from_sigma требует столбца неопределённостей (σ)",
                "в файле профиля «" + input + "» столбца σ нет");
    return 1;
  }

  // Фон: по умолчанию полином. Он включается в модель уточнения (то есть
  // входит в Icalc) и из наблюдаемого профиля не вычитается — поэтому
  // остаток и все метрики считаются по одному и тому же набору точек.
  xrd::BackgroundConfig bg_config;
  bg_config.method = optString(opts, "background-method", "polynomial");
  bg_config.degree = optInt(opts, "background-degree", bg_config.degree);
  std::vector<xrd::BackgroundAnchor> anchors;
  if (has(opts, "anchors")) parseAnchors(optString(opts, "anchors", ""), anchors);
  std::vector<double> weights;
  std::vector<double> background =
      xrd::computeBackground(profile.two_theta_deg, profile.intensity, weights, bg_config,
                            anchors);

  // Столбец σ из файла (если он есть) задаёт веса уточнения 1/σᵢ² и модель
  // неопределённостей для статистических метрик.
  const bool has_sigma_column = profile.has_sigma && profile.sigma.size() == profile.intensity.size();

  // Окно 2θ — тот же набор точек, что и в окне (маска) и в команде rank:
  // точки вне окна не участвуют ни в подгонке, ни в метриках.
  const bool has_window = has(opts, "mask-from") || has(opts, "mask-to");
  const double mask_from = optDouble(opts, "mask-from", -1e30);
  const double mask_to = optDouble(opts, "mask-to", 1e30);
  const std::size_t n_total = profile.two_theta_deg.size();
  std::vector<char> mask(n_total, 1);
  if (has_window) {
    for (std::size_t i = 0; i < n_total; ++i) {
      if (profile.two_theta_deg[i] < mask_from || profile.two_theta_deg[i] > mask_to) {
        mask[i] = 0;
      }
    }
  }

  // Расчёт идёт через тот же прикладной сервис, что и нативное окно:
  // один фон, одна маска, один спектр, одна подгонка — поэтому числа
  // командной строки и окна совпадают, а не «сходятся».
  xrd::FitInput fit_input;
  fit_input.sample_id = input;
  fit_input.profile_id = input;
  fit_input.source_path = input;
  fit_input.x = profile.two_theta_deg;
  fit_input.y = profile.intensity;
  fit_input.background = background;
  fit_input.background_offset.assign(n_total, 0.0);
  fit_input.mask = mask;
  if (has_sigma_column) {
    fit_input.sigma = profile.sigma;
    fit_input.has_sigma = true;
  }
  fit_input.weights.assign(n_total, 1.0);
  fit_input.spectrum = engineSpectrum(profile, opts);
  fit_input.config = cfg;
  fit_input.intensity_source = xrd::IntensitySource::Raw;
  fit_input.weights_scheme = cfg.weights_scheme;

  std::vector<xrd::PhaseModel> phase_models;
  phase_models.reserve(phases.size());
  for (const xrd::ReferencePhase& phase : phases) {
    xrd::PhaseModel model;
    model.phase = phase;
    model.label = phase.name.empty() ? phase.phase_id : phase.name;
    phase_models.push_back(model);
  }
  xrd::RefinementOptions refine_options;
  refine_options.config = cfg;
  refine_options.quantify = false;   // количественный анализ считается ниже отдельно
  const xrd::AnalysisService service;
  const xrd::ProfileComputation computation =
      service.compute_profile(fit_input, phase_models, refine_options);
  if (!computation.ok()) {
    reportError("уточнение не выполнено", computation.error);
    return 1;
  }
  const xrd::RefineResult& result = computation.refinement;
  const std::size_t n_selected = computation.n_selected();
  if (n_selected < 2) {
    reportError("после окна 2θ осталось слишком мало точек профиля",
                "точек: " + std::to_string(n_selected));
    return 1;
  }

  xrd::Json root = envelope("refinement");
  root.set("method", xrd::Json::string(cfg.method));
  // На каком профиле велось уточнение и входит ли фон в Icalc — это видно
  // из отчёта прямо, а не подразумевается.
  xrd::Json input_json = xrd::Json::object();
  input_json.set("kind", xrd::Json::string("raw"));
  input_json.set("column", xrd::Json::string("intensity"));
  input_json.set("source", xrd::Json::string(input));
  input_json.set("background_in_calculated",
                 xrd::Json::boolean(result.background_in_calculated));
  input_json.set("background_method", xrd::Json::string(bg_config.method));
  input_json.set("background_degree", xrd::Json::integer(bg_config.degree));
  input_json.set("note", xrd::Json::string(
      "уточнение велось на исходном профиле из файла (без сглаживания и "
      "нормировки); фон посчитан программой и включён в модель, то есть "
      "входит в Icalc и из Icalc не вычитается"));
  root.set("input", input_json);
  // Набор точек, по которому считаются остаток и все метрики.
  xrd::Json point_set = xrd::Json::object();
  point_set.set("n_total", xrd::Json::integer(static_cast<long long>(n_total)));
  point_set.set("n_selected", xrd::Json::integer(static_cast<long long>(n_selected)));
  point_set.set("mask_from_deg",
                has_window ? xrd::Json::number(mask_from) : xrd::Json::null());
  point_set.set("mask_to_deg",
                has_window ? xrd::Json::number(mask_to) : xrd::Json::null());
  point_set.set("note", xrd::Json::string(result.point_set_note));
  root.set("point_set", point_set);
  // Фактическая схема весов уточнения (может отличаться от запрошенной —
  // тогда рядом пишется причина расхождения).
  root.set("weights_scheme", xrd::Json::string(result.weights_scheme));
  root.set("weights_scheme_label", xrd::Json::string(result.weights_scheme_label));
  root.set("weights_scheme_requested", xrd::Json::string(cfg.weights_scheme));
  if (!result.weights_scheme_note.empty()) {
    root.set("weights_scheme_note", xrd::Json::string(result.weights_scheme_note));
  }
  root.set("n_observations", xrd::Json::integer(result.n_observations));
  root.set("n_independent_parameters",
           xrd::Json::integer(result.n_independent_parameters));
  // Спектр, по которому считалось уточнение: по нему видно, какой режим
  // излучения выбран (одночастотный или дублет).
  xrd::Json refine_spectrum = xrd::Json::array();
  for (const xrd::SpectrumComponent& component : engineSpectrum(profile, opts)) {
    xrd::Json entry = xrd::Json::object();
    entry.set("wavelength_A", xrd::Json::number(component.wavelength_A));
    entry.set("intensity_ratio", xrd::Json::number(component.intensity_ratio));
    entry.set("role", xrd::Json::string(component.role));
    entry.set("source", xrd::Json::string(component.source));
    refine_spectrum.push(entry);
  }
  root.set("spectrum", refine_spectrum);
  xrd::Json metrics = xrd::Json::object();
  metrics.set("Rp", xrd::Json::number(result.metrics.Rp));
  metrics.set("Rwp", xrd::Json::number(result.metrics.Rwp));
  metrics.set("SSE", xrd::Json::number(result.metrics.SSE));
  metrics.set("RMSE", xrd::Json::number(result.metrics.RMSE));
  metrics.set("weighted_SSE", xrd::Json::number(result.metrics.weighted_SSE));
  metrics.set("Rexp", result.metrics.has_Rexp ? xrd::Json::number(result.metrics.Rexp)
                                              : xrd::Json::null());
  metrics.set("GOF", result.metrics.has_GOF ? xrd::Json::number(result.metrics.GOF)
                                             : xrd::Json::null());
  metrics.set("chi2", result.metrics.has_chi2 ? xrd::Json::number(result.metrics.chi2)
                                               : xrd::Json::null());
  metrics.set("chi2_red",
              result.metrics.has_chi2_red ? xrd::Json::number(result.metrics.chi2_red)
                                          : xrd::Json::null());
  metrics.set("n_observations", xrd::Json::integer(result.metrics.n_observations));
  metrics.set("n_independent_parameters",
              xrd::Json::integer(result.metrics.n_independent_parameters));
  metrics.set("n_degrees_of_freedom",
              xrd::Json::integer(result.metrics.n_degrees_of_freedom));
  metrics.set("weights_scheme", xrd::Json::string(result.metrics.weights_scheme));
  metrics.set("weights_scheme_label",
              xrd::Json::string(result.metrics.weights_scheme_label));
  metrics.set("r_factor_scale", xrd::Json::string(result.metrics.r_factor_scale));
  metrics.set("weights_match_sigma",
              xrd::Json::boolean(result.metrics.weights_match_sigma));
  root.set("metrics", metrics);
  // Значение целевой функции уточнения и пояснения к схеме весов: они нужны
  // рядом с метриками, потому что при равных весах статистические величины
  // недоступны, а оптимизатор минимизирует другую сумму.
  xrd::Json objective = xrd::Json::object();
  objective.set("name", xrd::Json::string(result.metrics.objective_name));
  objective.set("value", xrd::Json::number(result.metrics.weighted_SSE));
  objective.set("weights_scheme", xrd::Json::string(result.metrics.weights_scheme));
  objective.set("note", xrd::Json::string(result.weights_scheme_note));
  root.set("objective", objective);
  // Оговорки об интерпретации неопределённостей: обработка профиля разрушает
  // пуассоновскую статистику счётов.
  xrd::Json uncertainty = xrd::Json::object();
  uncertainty.set("has_sigma", xrd::Json::boolean(has_sigma_column));
  uncertainty.set("sigma_reason",
                  has_sigma_column
                      ? xrd::Json::null()
                      : xrd::Json::string("файл не содержит σ"));
  uncertainty.set("note", xrd::Json::string(
      has_sigma_column
          ? "неопределённости взяты из столбца σ файла; веса уточнения 1/σᵢ², "
            "статистические величины χ², χ²red, Rexp и GOF согласованы между "
            "собой (GOF² = χ²red)"
          : "файл не содержит σ: подтверждённой модели неопределённостей нет, "
            "применены равные веса (wᵢ = 1), а статистические величины χ², "
            "χ²red, Rexp и GOF недоступны; применимость пуассоновской модели "
            "счётчиков требует явного выбора пользователя и исходных целых "
            "счётов (сглаживание, нормировка и вычитание оценённого фона её "
            "разрушают)"));
  root.set("uncertainty", uncertainty);
  xrd::Json reasons = xrd::Json::object();
  if (!result.metrics.has_Rexp) reasons.set("Rexp", xrd::Json::string(result.metrics.Rexp_reason));
  if (!result.metrics.has_GOF) reasons.set("GOF", xrd::Json::string(result.metrics.GOF_reason));
  if (!result.metrics.has_chi2) reasons.set("chi2", xrd::Json::string(result.metrics.chi2_reason));
  if (!result.metrics.has_chi2_red) {
    reasons.set("chi2_red", xrd::Json::string(result.metrics.chi2_red_reason));
  }
  if (!result.metrics.Rp_reason.empty()) {
    reasons.set("Rp", xrd::Json::string(result.metrics.Rp_reason));
  }
  if (!result.metrics.Rwp_reason.empty()) {
    reasons.set("Rwp", xrd::Json::string(result.metrics.Rwp_reason));
  }
  root.set("metrics_reasons", reasons);
  xrd::Json optimizer = xrd::Json::object();
  optimizer.set("status", xrd::Json::string(result.optimizer.status));
  optimizer.set("n_iterations", xrd::Json::integer(result.optimizer.n_iterations));
  optimizer.set("n_function_evals", xrd::Json::integer(result.optimizer.n_function_evals));
  optimizer.set("stop_reason", xrd::Json::string(result.optimizer.stop_reason));
  // Исходное сообщение движка и локализованная подпись показываются оба:
  // подпись не подменяет исходную причину, расхождение фиксируется отдельно.
  optimizer.set("message", xrd::Json::string(result.optimizer.message));
  optimizer.set("stop_reason_label", xrd::Json::string(result.optimizer.stop_reason_label));
  optimizer.set("label_matches_message",
                xrd::Json::boolean(result.optimizer.label_matches_message));
  if (!result.optimizer.label_discrepancy.empty()) {
    optimizer.set("label_discrepancy",
                  xrd::Json::string(result.optimizer.label_discrepancy));
  }
  // Фактическое условие остановки: что измерялось и с каким порогом.
  optimizer.set("stop_criterion", xrd::Json::string(result.optimizer.stop_criterion));
  optimizer.set("stop_value", xrd::Json::number(result.optimizer.stop_value));
  optimizer.set("stop_threshold", xrd::Json::number(result.optimizer.stop_threshold));
  xrd::Json tolerances = xrd::Json::object();
  tolerances.set("xtol", xrd::Json::number(result.optimizer.xtol));
  tolerances.set("ftol", xrd::Json::number(result.optimizer.ftol));
  tolerances.set("gtol", xrd::Json::number(result.optimizer.gtol));
  optimizer.set("tolerances", tolerances);
  xrd::Json at_bounds = xrd::Json::array();
  for (std::size_t i = 0; i < result.optimizer.parameters_at_bounds.size(); ++i) {
    at_bounds.push(xrd::Json::string(result.optimizer.parameters_at_bounds[i]));
  }
  optimizer.set("parameters_at_bounds", at_bounds);
  root.set("optimizer", optimizer);
  xrd::Json cells = xrd::Json::array();
  for (std::size_t i = 0; i < result.phases.size(); ++i) {
    const xrd::PhaseFit& fit = result.phases[i];
    xrd::Json item = xrd::Json::object();
    item.set("phase_id", xrd::Json::string(fit.phase_id));
    item.set("a", xrd::Json::number(fit.cell.a));
    item.set("b", xrd::Json::number(fit.cell.b));
    item.set("c", xrd::Json::number(fit.cell.c));
    item.set("alpha", xrd::Json::number(fit.cell.alpha));
    item.set("beta", xrd::Json::number(fit.cell.beta));
    item.set("gamma", xrd::Json::number(fit.cell.gamma));
    item.set("status", xrd::Json::string(fit.cell_status));
    // Число отражений фазы и число уточнённых параметров решётки — разные
    // величины, поэтому они показаны отдельными полями.
    item.set("n_reflections", xrd::Json::integer(fit.n_reflections));
    item.set("n_refined_parameters", xrd::Json::integer(fit.n_refined_parameters));
    // Прежнее поле сохранено для совместимости: это число отражений фазы.
    item.set("n_refined", xrd::Json::integer(fit.n_refined_lines));
    item.set("cell_parameter_details", cellParameterDetailsJson(fit.cell_parameters));
    item.set("cell_parameter_status", cellParameterStatusJson(fit));
    root.set("cells", cells);
    cells.push(item);
  }
  root.set("cells", cells);
  // Список отражений модели: hkl, d, положение 2θ и интенсивность.
  // Он нужен, чтобы проверить, какое именно отражение пересекает границу
  // измеряемого диапазона 2θ (число отражений меняется при смещении ячейки).
  xrd::Json reflections_json = xrd::Json::array();
  for (const xrd::Reflection& refl : result.reflections) {
    xrd::Json entry = xrd::Json::object();
    entry.set("phase_id", xrd::Json::string(refl.phase_id));
    entry.set("reflection_id", xrd::Json::string(refl.reflection_id));
    xrd::Json hkl = xrd::Json::array();
    hkl.push(xrd::Json::integer(refl.hkl.h));
    hkl.push(xrd::Json::integer(refl.hkl.k));
    hkl.push(xrd::Json::integer(refl.hkl.l));
    entry.set("hkl", hkl);
    entry.set("d_A", xrd::Json::number(refl.d_A));
    entry.set("two_theta_deg", xrd::Json::number(refl.two_theta_deg));
    entry.set("two_theta_no_shift_deg", xrd::Json::number(refl.two_theta_no_shift_deg));
    entry.set("fwhm_deg", xrd::Json::number(refl.fwhm_deg));
    entry.set("relative_intensity", xrd::Json::number(refl.relative_intensity));
    entry.set("intensity", xrd::Json::number(refl.intensity));
    entry.set("below_output_threshold", xrd::Json::boolean(refl.below_output_threshold));
    reflections_json.push(entry);
  }
  root.set("reflections", reflections_json);
  // Все параметры уточнения с найденными значениями (включая сдвиг нуля,
  // ширину линий и долю гауссовой составляющей): без них нельзя проверить,
  // насколько устойчиво уточнение при сдвиге начальной ячейки.
  xrd::Json parameters_json = xrd::Json::array();
  for (const auto& parameter : result.parameters) {
    xrd::Json entry = xrd::Json::object();
    entry.set("name", xrd::Json::string(parameter.first));
    entry.set("value", xrd::Json::number(parameter.second));
    parameters_json.push(entry);
  }
  root.set("parameters", parameters_json);
  // Количественный анализ по Хиллу–Хоуарду: массовые доли по
  // коэффициенту рассеяния (I/Ic) и масштабному коэффициенту фазы.
  const xrd::Quantification quant = xrd::quantifyPhases(phases, result.phases);
  xrd::Json phases_json = xrd::Json::array();
  for (std::size_t i = 0; i < phases.size(); ++i) {
    xrd::Json item = xrd::Json::object();
    item.set("phase_id", xrd::Json::string(phases[i].phase_id));
    item.set("rir", phases[i].has_rir ? xrd::Json::number(phases[i].rir) : xrd::Json::null());
    item.set("rir_source", phases[i].rir_source.empty()
                                ? xrd::Json::null()
                                : xrd::Json::string(phases[i].rir_source));
    const xrd::PhaseQuantity* quantity = nullptr;
    for (std::size_t k = 0; k < quant.phases.size(); ++k) {
      if (quant.phases[k].phase_id == phases[i].phase_id) quantity = &quant.phases[k];
    }
    if (quantity != nullptr && quantity->has_w_known_only) {
      // Доля среди фаз с известным коэффициентом рассеяния — это НЕ доля в
      // образце, поэтому она показывается отдельным полем.
      item.set("w_percent_known_only", xrd::Json::number(quantity->w_percent_known_only));
    } else {
      item.set("w_percent_known_only", xrd::Json::null());
    }
    if (quantity != nullptr && quantity->has_w) {
      item.set("w_percent", xrd::Json::number(quantity->w_percent));
      item.set("quant_method", xrd::Json::string(quant.mode));
      item.set("quant_status", xrd::Json::string(quantity->status));
      item.set("quant_reason", xrd::Json::null());
      item.set("scale", xrd::Json::number(quantity->scale));
    } else {
      item.set("w_percent", xrd::Json::null());
      item.set("quant_method", xrd::Json::string(quant.mode));
      item.set("quant_status", xrd::Json::string(
          quantity != nullptr ? quantity->status : "unavailable"));
      item.set("quant_reason", xrd::Json::string(
          quantity != nullptr && !quantity->reason.empty()
              ? quantity->reason
              : "коэффициент рассеяния фазы неизвестен — массовая доля "
                "не определена"));
      item.set("scale", xrd::Json::null());
    }
    phases_json.push(item);
  }
  root.set("phases", phases_json);
  xrd::Json quant_json = xrd::Json::object();
  quant_json.set("mode", xrd::Json::string(quant.mode));
  quant_json.set("measure", xrd::Json::string(quant.measure));
  quant_json.set("scale_fit", xrd::Json::string(quant.scale_fit));
  quant_json.set("denominator", xrd::Json::number(quant.denominator));
  quant_json.set("denominator_definition", xrd::Json::string(quant.denominator_definition));
  quant_json.set("basis", xrd::Json::string(quant.basis));
  quant_json.set("complete", xrd::Json::boolean(quant.complete));
  xrd::Json quant_sources = xrd::Json::array();
  for (std::size_t i = 0; i < quant.rir_sources.size(); ++i) {
    quant_sources.push(xrd::Json::string(quant.rir_sources[i]));
  }
  quant_json.set("rir_sources", quant_sources);
  xrd::Json quant_notes = xrd::Json::array();
  for (std::size_t i = 0; i < quant.notes.size(); ++i) {
    quant_notes.push(xrd::Json::string(quant.notes[i]));
  }
  quant_json.set("notes", quant_notes);
  root.set("quantification", quant_json);

  // Свойства активных фаз: уточняемые параметры решётки, объём, ограничения
  // симметрии, источник начальных значений и устойчивость параметров.
  // Считает ядро (core/src/ranking.cpp) — тот же расчёт, что и в окне.
  {
    xrd::FitInput fit_input;
    fit_input.sample_id = input;
    fit_input.x = profile.two_theta_deg;
    fit_input.y = profile.intensity;
    fit_input.background = background;
    fit_input.background_offset.assign(profile.intensity.size(), 0.0);
    fit_input.weights.assign(profile.intensity.size(), 1.0);
    fit_input.mask = mask;
    fit_input.spectrum = engineSpectrum(profile, opts);
    fit_input.config = cfg;
    fit_input.intensity_source = xrd::IntensitySource::Raw;
    fit_input.weights_scheme = cfg.weights_scheme;
    const xrd::PeakConfig peak_cfg = peakConfig(opts);
    // Пики — те же, что и в окне: общий порядок «фон → I_corr → I_smooth →
    // пики» и те же настройки сглаживания.
    const xrd::PreparedProfile prepared =
        prepareProfileForCli(profile, opts, bg_config, peak_cfg, !has(opts, "no-smooth"));
    if (!prepared.ok()) {
      reportError("не удалось подготовить профиль", prepared.error);
      return 1;
    }
    fit_input.peaks = prepared.peaks;
    // Свойства фаз считаются по тому же срезу, что и сама подгонка.
    const xrd::FitInput sliced_input = xrd::sliceFitInput(fit_input);
    std::vector<xrd::PhaseMassFraction> masses;
    for (const xrd::PhaseQuantity& quantity : quant.phases) {
      xrd::PhaseMassFraction mass;
      mass.phase_id = quantity.phase_id;
      mass.w_percent = quantity.w_percent;
      mass.has_w = quantity.has_w;
      mass.status = quantity.status;
      mass.reason = quantity.reason;
      masses.push_back(mass);
    }
    const std::vector<xrd::PhaseProperties> properties =
        xrd::ranking::phaseProperties(sliced_input, phases, result, masses);
    xrd::Json properties_json = xrd::Json::array();
    for (const xrd::PhaseProperties& props : properties) {
      xrd::Json entry = xrd::Json::object();
      entry.set("phase_id", xrd::Json::string(props.phase_id));
      entry.set("name", xrd::Json::string(props.name));
      entry.set("cell_volume_A3", xrd::Json::number(props.cell_volume_A3));
      entry.set("quantifiable", props.quantifiable >= 0.0
                                    ? xrd::Json::number(props.quantifiable)
                                    : xrd::Json::null());
      entry.set("n_matched", xrd::Json::integer(props.n_matched));
      entry.set("n_strong_lines", xrd::Json::integer(props.n_strong_lines));
      entry.set("contribution_percent", props.has_contribution
                                            ? xrd::Json::number(props.contribution_percent)
                                            : xrd::Json::null());
      xrd::Json cell_parameters = xrd::Json::array();
      for (const std::string& name : props.cell_parameters) {
        cell_parameters.push(xrd::Json::string(name));
      }
      entry.set("cell_parameters", cell_parameters);
      entry.set("cell_refined", xrd::Json::boolean(props.cell_refined));
      xrd::Json refined = xrd::Json::array();
      for (const std::string& name : props.refined_cell_parameters) {
        refined.push(xrd::Json::string(name));
      }
      entry.set("refined_cell_parameters", refined);
      // Группы статусов параметров решётки — по одной на каждую причину
      // фиксации (взаимно не пересекаются).
      const auto names_json = [](const std::vector<std::string>& list) {
        xrd::Json array = xrd::Json::array();
        for (const std::string& name : list) array.push(xrd::Json::string(name));
        return array;
      };
      entry.set("symmetry_fixed_cell_parameters",
                names_json(props.symmetry_fixed_cell_parameters));
      entry.set("user_fixed_cell_parameters",
                names_json(props.user_fixed_cell_parameters));
      entry.set("phase_spec_fixed_cell_parameters",
                names_json(props.phase_spec_fixed_cell_parameters));
      xrd::Json constraints = xrd::Json::array();
      for (const std::string& rule : props.symmetry_constraints) {
        constraints.push(xrd::Json::string(rule));
      }
      entry.set("symmetry_constraints", constraints);
      entry.set("initial_values_source", xrd::Json::string(props.initial_values_source));
      // Подробности по параметрам решётки: начало → конец, статус, причина.
      entry.set("cell_parameter_details",
                cellParameterDetailsJson(props.cell_parameter_details));
      // Число отражений фазы и число уточнённых параметров решётки — разные
      // величины, поэтому они показаны отдельными полями.
      entry.set("n_reflections", xrd::Json::integer(props.n_reflections));
      entry.set("n_refined_parameters", xrd::Json::integer(props.n_refined_parameters));
      xrd::Json unstable = xrd::Json::array();
      for (const std::string& name : props.unstable_parameters) {
        unstable.push(xrd::Json::string(name));
      }
      entry.set("unstable_parameters", unstable);
      entry.set("unstable_reason", props.unstable_reason.empty()
                                       ? xrd::Json::null()
                                       : xrd::Json::string(props.unstable_reason));
      entry.set("mass_percent", props.has_mass ? xrd::Json::number(props.mass_percent)
                                                : xrd::Json::null());
      entry.set("mass_status", xrd::Json::string(props.mass_status));
      entry.set("mass_reason", props.mass_reason.empty()
                                  ? xrd::Json::null()
                                  : xrd::Json::string(props.mass_reason));
      properties_json.push(entry);
    }
    root.set("phase_properties", properties_json);
  }
  root.set("two_theta_deg", numberArray(result.x));
  // Наблюдаемый профиль, расчёт и остаток — одним и тем же набором точек,
  // по которому посчитаны метрики: по этим массивам метрики можно пересчитать
  // и получить те же числа.
  root.set("observed_intensity", numberArray(result.observed));
  root.set("background_intensity", numberArray(result.background));
  root.set("calculated_intensity", numberArray(result.calculated));
  root.set("residual", numberArray(result.residual));

  // Блок профиля — тот же, что пишет отчёт окна: полная сетка образца,
  // исходный сигнал, фон, наблюдаемый сигнал в шкале расчёта, полный
  // расчёт и остаток. Точки вне маски помечаются null. По этому блоку
  // сравниваются ЧИСЛЕННЫЕ массивы окна и командной строки.
  {
    xrd::Json profile_json = xrd::Json::object();
    profile_json.set("two_theta_deg", numberArray(computation.x));
    profile_json.set("raw", numberArray(computation.raw));
    profile_json.set("background", numberArray(computation.background));
    profile_json.set("observed", numberArray(computation.observed));
    profile_json.set("calculated", numberArray(computation.calculated));
    profile_json.set("phase_sum", numberArray(computation.phase_sum));
    profile_json.set("residual", numberArray(computation.residual));
    xrd::Json mask_json = xrd::Json::array();
    for (const char flag : computation.mask) {
      mask_json.push(xrd::Json::boolean(flag != 0));
    }
    profile_json.set("mask", mask_json);
    profile_json.set("note", xrd::Json::string(
        "остаток = observed − calculated; точки вне маски помечены null; "
        "в шкале R-факторов наблюдаемый профиль равен observed + background_offset"));
    root.set("profile", profile_json);
  }

  // Тождество остатка проверяется самим ядром: расхождение с допуском
  // 1e-9 означало бы, что фон и фазовые вклады собраны не из одного
  // результата расчёта.
  {
    std::string identity_reason;
    if (!xrd::checkResidualIdentity(computation, identity_reason)) {
      reportError("тождество остатка нарушено", identity_reason);
      return 1;
    }
    root.set("residual_identity", xrd::Json::boolean(true));
  }

  if (!emitJson(opts, root)) return 1;

  const std::string csvPath = optString(opts, "csv", "");
  if (!csvPath.empty()) {
    std::vector<std::string> header;
    header.push_back("two_theta_deg");
    header.push_back("observed");
    header.push_back("calculated");
    header.push_back("background");
    header.push_back("residual");
    std::vector<std::vector<std::string>> rows;
    for (std::size_t i = 0; i < result.x.size(); ++i) {
      std::vector<std::string> row;
      row.push_back(num(result.x[i]));
      row.push_back(i < result.observed.size() ? num(result.observed[i]) : std::string(""));
      row.push_back(i < result.calculated.size() ? num(result.calculated[i]) : std::string(""));
      row.push_back(i < result.background.size() ? num(result.background[i]) : std::string(""));
      row.push_back(i < result.residual.size() ? num(result.residual[i]) : std::string(""));
      rows.push_back(row);
    }
    try {
      xrd::writeCsvFile(csvPath, header, rows);
    } catch (const std::exception& e) {
      reportError("не удалось записать CSV", e.what());
      return 1;
    }
  }
  return 0;
}

/// Команда rank: оценка кандидатов по пробной подгонке.
int commandRank(const Options& opts) {
  const std::string input =
      optString(opts, "input", opts.positional.empty() ? "" : opts.positional[0]);
  const std::string candidatesPath = optString(opts, "candidates", "");
  const std::string activePath = optString(opts, "active", "");
  if (input.empty() || candidatesPath.empty()) {
    printCommandUsage("rank");
    return 2;
  }
  const xrd::ProfileRead read = xrd::readProfileFile(input);
  if (!read.error.empty()) {
    reportError("не удалось прочитать профиль", read.error);
    return 1;
  }
  std::vector<xrd::ReferencePhase> candidates;
  std::vector<xrd::ReferencePhase> active;
  std::string error;
  if (!loadPhases(candidatesPath, candidates, error)) {
    reportError("не удалось прочитать кандидатов", error);
    return 1;
  }
  if (!activePath.empty() && !loadPhases(activePath, active, error)) {
    reportError("не удалось прочитать активные фазы", error);
    return 1;
  }

  const xrd::Profile& profile = read.profile;
  const xrd::RefineConfig cfg = refineConfig(opts);

  // Фон вычитается до пробной подгонки — так Rwp кандидатов измеряется в той
  // же шкале, что и Rwp команды refine (иначе под фоном модель «проваливалась
  // бы» на сотни процентов и улучшение между кандидатами было бы нечитаемым).
  xrd::BackgroundConfig bg_config;
  bg_config.method = optString(opts, "background-method", "polynomial");
  bg_config.degree = optInt(opts, "background-degree", bg_config.degree);
  std::vector<xrd::BackgroundAnchor> anchors;
  if (has(opts, "anchors")) parseAnchors(optString(opts, "anchors", ""), anchors);
  std::vector<double> weights;
  const std::vector<double> background =
      xrd::computeBackground(profile.two_theta_deg, profile.intensity, weights,
                            bg_config, anchors);
  std::vector<double> corrected(profile.intensity.size(), 0.0);
  for (std::size_t i = 0; i < corrected.size(); ++i) {
    corrected[i] = profile.intensity[i] -
                   (i < background.size() ? background[i] : 0.0);
  }

  std::vector<std::vector<xrd::UnmatchedRef>> unmatched_ref;
  std::vector<std::vector<xrd::UnmatchedObs>> unmatched_obs;

  // Режим фона при пробной подгонке.
  //
  //   subtract (по умолчанию) — фон вычитается из сигнала, подгонка идёт
  //     по сигналу без фона;
  //   model — фон остаётся в модели подгонки, а на вход подаётся исходный
  //     сигнал: это ровно тот путь, который использует окно, поэтому при
  //     одинаковых настройках Rwp и решение совпадают.
  //
  // Значения по умолчанию не меняются: контрольные числа прежние.
  const std::string background_mode = optString(opts, "background-mode", "subtract");
  const std::vector<double>* observed = &corrected;
  xrd::TrialOptions trial_options;
  // Фон для модели приводится к длине сигнала: фон по полиному может быть
  // короче сигнала, а подгонка обращается к нему по индексам сигнала.
  // Найденные пики живут до конца вызова: указатель на них передаётся в
  // ядро, и локальный вектор внутри блока дал бы висячий указатель.
  std::vector<xrd::Peak> detected;
  std::vector<double> background_model(profile.intensity.size(), 0.0);
  for (std::size_t i = 0; i < background_model.size() && i < background.size(); ++i) {
    background_model[i] = background[i];
  }
  if (background_mode == "model") {
    observed = &profile.intensity;
    trial_options.background = &background_model;
    // Найденные пики — те же, что и в окне: без них совпадения линий
    // считаются иначе, и решение о расхождении расходится с окном.
    // Порядок общий: фон → I_corr → I_smooth (по сегментам) → пики.
    const xrd::PeakConfig peak_cfg = peakConfig(opts);
    const xrd::PreparedProfile prepared =
        prepareProfileForCli(profile, opts, bg_config, peak_cfg, !has(opts, "no-smooth"));
    if (!prepared.ok()) {
      reportError("не удалось подготовить профиль", prepared.error);
      return 1;
    }
    detected = prepared.peaks;
    if (!detected.empty()) {
      trial_options.observed_peaks = &detected;
    }
  } else if (background_mode != "subtract") {
    reportError("неизвестный режим фона", background_mode);
    return 2;
  }

  // Маска диапазона 2θ — как в окне: точки вне диапазона не участвуют
  // ни в подгонке, ни в оценке совпадений.
  std::vector<double> rank_x = profile.two_theta_deg;
  std::vector<double> rank_y = *observed;
  std::vector<double> rank_background = background_model;
  if (has(opts, "mask-from") || has(opts, "mask-to")) {
    const double mask_from = optDouble(opts, "mask-from", -1e30);
    const double mask_to = optDouble(opts, "mask-to", 1e30);
    std::vector<double> mx;
    std::vector<double> my;
    std::vector<double> mb;
    for (std::size_t i = 0; i < rank_x.size(); ++i) {
      if (rank_x[i] < mask_from || rank_x[i] > mask_to) continue;
      mx.push_back(rank_x[i]);
      my.push_back(rank_y[i]);
      if (i < rank_background.size()) mb.push_back(rank_background[i]);
    }
    rank_x = mx;
    rank_y = my;
    rank_background = mb;
    rank_background.resize(rank_y.size(), 0.0);
  }
  // Фон в модели — тот же, что и в отмаскированном сигнале.
  if (background_mode == "model") {
    trial_options.background = &rank_background;
  }

  // Столбец σ из файла передаётся ядру: по нему ядро само разрешает
  // схему весов (явные веса → σ → счётчики → равные) и считает в одной
  // шкале Rwp фоновой, активной и совместной моделей.
  const std::vector<double>* rank_sigma =
      (profile.has_sigma && profile.sigma.size() == profile.intensity.size())
          ? &profile.sigma
          : nullptr;
  const std::vector<xrd::CandidateEvaluation> evaluations = xrd::rankCandidates(
      rank_x, rank_y, active, candidates,
      engineSpectrum(profile, opts), cfg, rank_sigma,
      optDouble(opts, "min-delta-rwp", 1.0), optInt(opts, "min-exclusive", 2),
      &unmatched_ref, &unmatched_obs, trial_options);

  xrd::Json root = envelope("candidates");
  xrd::Json array = xrd::Json::array();
  for (std::size_t i = 0; i < evaluations.size(); ++i) {
    const xrd::CandidateEvaluation& ev = evaluations[i];
    xrd::Json item = xrd::Json::object();
    item.set("phase_id", xrd::Json::string(ev.phase_id));
    item.set("name", xrd::Json::string(ev.name));
    item.set("source", ev.source.empty() ? xrd::Json::null()
                                         : xrd::Json::string(ev.source));
    item.set("decision", xrd::Json::string(ev.decision));
    item.set("decision_reason", xrd::Json::string(ev.decision_reason));
    item.set("status", xrd::Json::string(ev.status));
    item.set("ambiguous_with", ev.ambiguous_with.empty()
                                   ? xrd::Json::null()
                                   : xrd::Json::string(ev.ambiguous_with));
    item.set("exclusion_reason", ev.exclusion_reason.empty()
                                      ? xrd::Json::null()
                                      : xrd::Json::string(ev.exclusion_reason));
    xrd::Json trial = xrd::Json::object();
    trial.set("rwp_before", xrd::Json::number(ev.rwp_before));
    trial.set("rwp_after", xrd::Json::number(ev.rwp_after));
    trial.set("delta_rwp", xrd::Json::number(ev.delta_rwp));
    trial.set("delta_rwp_percent_points", xrd::Json::number(ev.delta_rwp_percent_points));
    trial.set("n_newly_explained", xrd::Json::integer(ev.n_newly_explained));
    trial.set("n_matched", xrd::Json::integer(ev.n_matched));
    trial.set("n_matched_reflections", xrd::Json::integer(ev.n_matched_reflections));
    trial.set("n_matched_peaks", xrd::Json::integer(ev.n_matched_peaks));
    trial.set("n_exclusive", xrd::Json::integer(ev.n_exclusive));
    // Счётчики карточки кандидата — РАЗНЫЕ по смыслу:
    //   ожидаемые линии эталона в диапазоне (все / сильные),
    //   совпавшие теоретические отражения (n_matched_reflections),
    //   РАЗНЫЕ пики образца, с которыми они сопоставлены (n_matched_peaks),
    //   РАЗНЫЕ пики, впервые объяснённые кандидатом (n_newly_explained —
    //   это и есть число независимых свидетельств, по которому принимается
    //   решение; n_exclusive — то же число под историческим именем),
    //   сильные линии эталона без пика,
    //   пики образца, которые никто не объяснил.
    trial.set("n_expected_lines", xrd::Json::integer(ev.n_expected_lines));
    trial.set("n_expected_strong_lines", xrd::Json::integer(ev.n_expected_strong_lines));
    trial.set("n_unmatched_ref", xrd::Json::integer(ev.n_unmatched_ref));
    trial.set("n_unmatched_obs", xrd::Json::integer(ev.n_unmatched_obs));
    item.set("trial", trial);
    // --- Независимые свидетельства: наблюдаемые группы -------------------
    // Единица свидетельства — НАБЛЮДАЕМАЯ ГРУППА (измеренный максимум).
    // Разложение одного максимума (Kα1/Kα2, перекрытие отражений) не
    // создаёт дополнительных голосов в пользу фазы.
    {
      const xrd::EvidenceCounters counters =
          xrd::ranking::evidenceCounters(ev.matched_ref);
      xrd::Json evidence = xrd::Json::object();
      evidence.set("n_matched_hkl", xrd::Json::integer(counters.n_matched_hkl));
      evidence.set("n_observed_groups",
                   xrd::Json::integer(counters.n_observed_groups));
      evidence.set("n_new_evidence", xrd::Json::integer(counters.n_new_evidence));
      evidence.set("n_spectral_duplicates",
                   xrd::Json::integer(counters.n_spectral_duplicates));
      evidence.set("n_shared_groups", xrd::Json::integer(counters.n_shared_groups));
      evidence.set("evidence_score", xrd::Json::number(counters.evidence_score));
      xrd::Json groups = xrd::Json::array();
      for (const xrd::ObservedGroupEvidence& group : counters.groups) {
        xrd::Json entry = xrd::Json::object();
        entry.set("index", xrd::Json::integer(static_cast<long long>(group.index)));
        entry.set("origin", xrd::Json::string(group.origin));
        entry.set("origin_reason", xrd::Json::string(group.origin_reason));
        entry.set("status", xrd::Json::string(group.status));
        entry.set("is_new", xrd::Json::boolean(group.is_new));
        entry.set("is_shared", xrd::Json::boolean(group.is_shared));
        entry.set("n_claimants", xrd::Json::integer(group.n_claimants));
        entry.set("vote", xrd::Json::number(group.vote));
        entry.set("n_reflections", xrd::Json::integer(group.n_reflections));
        entry.set("n_components", xrd::Json::integer(group.n_components));
        entry.set("n_removed_votes", xrd::Json::integer(group.n_removed_votes));
        entry.set("two_theta_deg", xrd::Json::number(group.two_theta_deg));
        entry.set("span_deg", xrd::Json::number(group.span_deg));
        xrd::Json peaks = xrd::Json::array();
        for (int peak : group.observed_peak_indices) {
          peaks.push(xrd::Json::integer(peak));
        }
        entry.set("observed_peak_indices", peaks);
        xrd::Json reflections = xrd::Json::array();
        for (const std::string& reflection : group.reflection_ids) {
          reflections.push(xrd::Json::string(reflection));
        }
        entry.set("reflection_ids", reflections);
        groups.push(entry);
      }
      evidence.set("groups", groups);
      item.set("evidence", evidence);
    }
    xrd::Json matched = xrd::Json::array();
    for (const xrd::MatchedRef& line : ev.matched_ref) {
      xrd::Json entry = xrd::Json::object();
      xrd::Json hkl = xrd::Json::array();
      hkl.push(xrd::Json::integer(line.hkl.h));
      hkl.push(xrd::Json::integer(line.hkl.k));
      hkl.push(xrd::Json::integer(line.hkl.l));
      entry.set("hkl", hkl);
      entry.set("two_theta_deg", xrd::Json::number(line.two_theta_deg));
      entry.set("observed_two_theta_deg", xrd::Json::number(line.observed_two_theta_deg));
      entry.set("deviation_deg", xrd::Json::number(line.deviation_deg));
      entry.set("intensity", xrd::Json::number(line.intensity));
      entry.set("phase_id", xrd::Json::string(line.phase_id));
      entry.set("reflection_id", xrd::Json::string(line.reflection_id));
      entry.set("group_id", xrd::Json::string(line.group_id));
      entry.set("observed_peak_index", xrd::Json::integer(line.observed_peak_index));
      entry.set("exclusive", xrd::Json::boolean(line.exclusive));
      entry.set("overlap", xrd::Json::boolean(line.overlap));
      entry.set("redistributed", xrd::Json::boolean(line.redistributed));
      matched.push(entry);
    }
    item.set("matched_ref", matched);
    xrd::Json refs = xrd::Json::array();
    if (i < unmatched_ref.size()) {
      for (std::size_t k = 0; k < unmatched_ref[i].size(); ++k) {
        xrd::Json entry = xrd::Json::object();
        xrd::Json hkl = xrd::Json::array();
        hkl.push(xrd::Json::integer(unmatched_ref[i][k].hkl.h));
        hkl.push(xrd::Json::integer(unmatched_ref[i][k].hkl.k));
        hkl.push(xrd::Json::integer(unmatched_ref[i][k].hkl.l));
        entry.set("hkl", hkl);
        entry.set("two_theta_deg", xrd::Json::number(unmatched_ref[i][k].two_theta_deg));
        entry.set("intensity", xrd::Json::number(unmatched_ref[i][k].intensity));
        entry.set("deviation_deg", unmatched_ref[i][k].deviation_deg < 0.0
                                      ? xrd::Json::null()
                                      : xrd::Json::number(unmatched_ref[i][k].deviation_deg));
        refs.push(entry);
      }
    }
    item.set("unmatched_ref", refs);
    xrd::Json obs = xrd::Json::array();
    if (i < unmatched_obs.size()) {
      for (std::size_t k = 0; k < unmatched_obs[i].size(); ++k) {
        xrd::Json entry = xrd::Json::object();
        entry.set("two_theta_deg", xrd::Json::number(unmatched_obs[i][k].two_theta_deg));
        entry.set("intensity", xrd::Json::number(unmatched_obs[i][k].intensity));
        obs.push(entry);
      }
    }
    item.set("unmatched_obs", obs);
    array.push(item);
  }
  root.set("candidates", array);
  // Правило остановки и его основание: по ним видно, можно ли продолжать
  // подбор и почему он остановился.
  xrd::RankingPolicy policy;
  policy.min_delta_rwp_percent_points = optDouble(opts, "min-delta-rwp", 1.0);
  policy.min_exclusive_matches = optInt(opts, "min-exclusive", 2);
  const xrd::ranking::StopRule rule = xrd::ranking::stopRule(evaluations, policy);
  xrd::Json stop = xrd::Json::object();
  stop.set("text", xrd::Json::string(rule.text));
  stop.set("has_recommended", xrd::Json::boolean(rule.has_recommended));
  stop.set("reason", rule.reason.empty() ? xrd::Json::null()
                                          : xrd::Json::string(rule.reason));
  root.set("stop_rule", stop);
  // Спектр, по которому считались оценки: тот же идёт в уточнение.
  xrd::Json spectrum = xrd::Json::array();
  for (const xrd::SpectrumComponent& component : engineSpectrum(profile, opts)) {
    xrd::Json entry = xrd::Json::object();
    entry.set("wavelength_A", xrd::Json::number(component.wavelength_A));
    entry.set("intensity_ratio", xrd::Json::number(component.intensity_ratio));
    entry.set("role", xrd::Json::string(component.role));
    entry.set("source", xrd::Json::string(component.source));
    spectrum.push(entry);
  }
  root.set("spectrum", spectrum);
  if (!emitJson(opts, root)) return 1;
  return 0;
}

/// Команда curve: полная кривая по измерению.
///
/// Считает цепочку «фон → I_corr → I_smooth → пики → I_fit» и выводит все
/// массивы (в том числе машинночитаемые I_raw, B, I_corr, I_smooth, I_fit,
/// ΔI_smooth, ΔI_raw) вместе с оценкой качества по всему диапазону.
int commandCurve(const Options& opts) {
  const std::string input =
      optString(opts, "input", opts.positional.empty() ? "" : opts.positional[0]);
  if (input.empty()) {
    printCommandUsage("curve");
    return 2;
  }
  const xrd::ProfileRead read = xrd::readProfileFile(input);
  if (!read.error.empty()) {
    reportError("не удалось прочитать профиль", read.error);
    return 1;
  }
  const xrd::Profile& profile = read.profile;
  const std::size_t n = profile.two_theta_deg.size();

  // Режим модели: разложение на компоненты или фазовая модель. Режим
  // указывается явно: хороший профильный фит сам по себе не устанавливает
  // фазовый состав.
  const std::string mode_name = optString(opts, "mode", "empirical");
  xrd::CurveMode mode = xrd::CurveMode::Empirical;
  std::vector<xrd::ReferencePhase> phases;
  if (mode_name == "phase") {
    mode = xrd::CurveMode::Phase;
    const std::string phases_path = optString(opts, "phases", "");
    if (phases_path.empty()) {
      reportError("режим phase требует список фаз", "--phases ФАЙЛ");
      return 2;
    }
    std::string error;
    if (!loadPhases(phases_path, phases, error)) {
      reportError("не удалось прочитать эталоны", error);
      return 1;
    }
  } else if (mode_name != "empirical") {
    reportError("неизвестный режим", mode_name + " (допустимо: empirical, phase)");
    return 2;
  }

  // Фон и пики — теми же настройками, что и в командах peaks и refine.
  xrd::BackgroundConfig bg = backgroundConfig(opts);
  bg.method = optString(opts, "background-method", bg.method);
  bg.degree = optInt(opts, "background-degree", bg.degree);
  std::vector<xrd::BackgroundAnchor> anchors;
  if (has(opts, "anchors")) {
    parseAnchors(optString(opts, "anchors", ""), anchors);
  }
  xrd::PeakConfig peak_cfg = peakConfig(opts);
  if (has(opts, "smooth-window-deg")) {
    const double width_deg = optDouble(opts, "smooth-window-deg", 0.0);
    const double step = profile.step_mean();
    if (!(width_deg > 0.0) || !(step > 0.0)) {
      reportError("не удалось пересчитать окно сглаживания в градусах",
                  "окно: " + std::to_string(width_deg) + "°, шаг сетки: " +
                      std::to_string(step) + "°");
      return 1;
    }
  }
  const bool smooth_enabled = !has(opts, "no-smooth");

  // Маска диапазона 2θ — тот же набор точек, что и в окне и в refine.
  std::vector<char> mask(n, 1);
  if (has(opts, "mask-from") || has(opts, "mask-to")) {
    const double mask_from = optDouble(opts, "mask-from", -1e30);
    const double mask_to = optDouble(opts, "mask-to", 1e30);
    for (std::size_t i = 0; i < n; ++i) {
      if (profile.two_theta_deg[i] < mask_from || profile.two_theta_deg[i] > mask_to) {
        mask[i] = 0;
      }
    }
  }

  xrd::CurveRequest request;
  request.sample_id = input;
  request.profile_id = input;
  request.source_path = input;
  request.x = profile.two_theta_deg;
  request.raw = profile.intensity;
  request.background_config = bg;
  request.background_anchors = anchors;
  request.mask = mask;
  request.has_sigma = profile.has_sigma && profile.sigma.size() == n;
  if (request.has_sigma) request.sigma = profile.sigma;
  request.weights_scheme = optString(opts, "weights", "unit");
  request.smooth.enabled = smooth_enabled;
  request.smooth.window_deg = optDouble(opts, "smooth-window-deg", 0.0);
  request.smooth.window_points = peak_cfg.smoothing_window_points;
  request.smooth.poly_order = peak_cfg.smoothing_polyorder;
  request.peaks = peak_cfg;
  request.fit.local_window_deg = optDouble(opts, "local-window-deg", 1.0);
  request.fit.n_worst = optInt(opts, "worst-intervals", 5);

  // Разбор перекрывающихся профилей: пороги правила принятия и режимы.
  // Все пороги — абсолютные величины, без привязки к образцу или углу.
  request.groups.min_snr = optDouble(opts, "model-min-snr", request.groups.min_snr);
  request.groups.min_separation_deg =
      optDouble(opts, "model-separation", request.groups.min_separation_deg);
  request.groups.sse_improvement_threshold =
      optDouble(opts, "model-sse-threshold", request.groups.sse_improvement_threshold);
  request.groups.parameter_penalty_k =
      optDouble(opts, "model-penalty-k", request.groups.parameter_penalty_k);
  request.groups.stability_area_rel =
      optDouble(opts, "model-stability", request.groups.stability_area_rel);
  const int model_starts = optInt(opts, "model-starts", request.groups.n_starts);
  if (model_starts > 0) request.groups.n_starts = model_starts;
  // Экспериментальный режим: расширенная модель выбирается принудительно.
  request.groups.force_extended = has(opts, "extended");
  request.spectral_pair = has(opts, "spectral-pair");
  request.analyze_groups = !has(opts, "no-groups");
  request.wavelength_A = primaryWavelength(profile, opts);
  request.mode = mode;
  request.spectrum = engineSpectrum(profile, opts);
  request.refinement.config = refineConfig(opts);
  for (const xrd::ReferencePhase& phase : phases) {
    xrd::PhaseModel model;
    model.phase = phase;
    model.label = phase.name.empty() ? phase.phase_id : phase.name;
    request.phases.push_back(model);
  }

  const xrd::AnalysisService service;
  const xrd::ProfileComputation computation = service.compute_curve(request);
  if (!computation.ok()) {
    reportError("полная кривая не рассчитана", computation.error);
    return 1;
  }

  // Блок качества: показатели по всему диапазону и локальный RMSE.
  const auto qualityJson = [](const xrd::CurveQuality& quality) {
    xrd::Json json = xrd::Json::object();
    json.set("Rp", xrd::Json::number(quality.Rp));
    json.set("RMSE", xrd::Json::number(quality.RMSE));
    json.set("mean_bias", xrd::Json::number(quality.mean_bias));
    json.set("SSE", xrd::Json::number(quality.SSE));
    json.set("n_points", xrd::Json::integer(quality.n_points));
    json.set("weights_scheme", xrd::Json::string(quality.weights_scheme));
    json.set("weights_scheme_label", xrd::Json::string(quality.weights_scheme_label));
    if (quality.has_chi2) {
      json.set("chi2", xrd::Json::number(quality.chi2));
      json.set("chi2_reason", xrd::Json::null());
    } else {
      json.set("chi2", xrd::Json::null());
      json.set("chi2_reason", xrd::Json::string(quality.chi2_reason));
    }
    json.set("residual_kind", xrd::Json::string(quality.residual_kind));
    json.set("residual_note", xrd::Json::string(quality.residual_note));
    json.set("local_window_deg", xrd::Json::number(quality.local_window_deg));
    const auto intervalJson = [](const xrd::CurveInterval& interval) {
      xrd::Json item = xrd::Json::object();
      item.set("from_deg", xrd::Json::number(interval.from_deg));
      item.set("to_deg", xrd::Json::number(interval.to_deg));
      item.set("n_points", xrd::Json::integer(interval.n_points));
      item.set("rmse", xrd::Json::number(interval.rmse));
      item.set("sse", xrd::Json::number(interval.sse));
      item.set("max_abs_delta", xrd::Json::number(interval.max_abs_delta));
      item.set("max_abs_delta_at_deg", xrd::Json::number(interval.max_abs_delta_at_deg));
      item.set("share_of_sse", xrd::Json::number(interval.share_of_sse));
      return item;
    };
    xrd::Json local = xrd::Json::array();
    for (const xrd::CurveInterval& interval : quality.local_windows) {
      local.push(intervalJson(interval));
    }
    json.set("local_windows", local);
    xrd::Json worst = xrd::Json::array();
    for (const xrd::CurveInterval& interval : quality.worst) {
      worst.push(intervalJson(interval));
    }
    json.set("worst_intervals", worst);
    json.set("worst_note", xrd::Json::string(
        "интервалы с наибольшим остатком — только диагностика; из подгонки "
        "они автоматически не исключаются"));
    return json;
  };

  xrd::Json root = envelope("curve");
  root.set("mode", xrd::Json::string(computation.curve_mode));
  root.set("mode_note", xrd::Json::string(
      "режим указан явно: эмпирическое разложение описывает форму кривой, "
      "фазовая модель — её состав; хороший профильный фит сам по себе "
      "не устанавливает фазовый состав"));
  root.set("n_points", xrd::Json::integer(static_cast<long long>(n)));
  root.set("n_selected", xrd::Json::integer(
      static_cast<long long>(computation.n_selected())));
  root.set("two_theta_deg", numberArray(computation.x));
  root.set("raw", numberArray(computation.raw));
  root.set("background", numberArray(computation.background));
  root.set("corrected", numberArray(computation.corrected));
  root.set("smoothed", numberArray(computation.smoothed));
  root.set("fit", numberArray(computation.fit_curve));
  root.set("residual_smooth", numberArray(computation.residual_smooth));
  root.set("residual_raw", numberArray(computation.residual_raw));
  xrd::Json mask_json = xrd::Json::array();
  for (const char flag : computation.mask) {
    mask_json.push(xrd::Json::boolean(flag != 0));
  }
  root.set("mask", mask_json);
  xrd::Json segments_json = xrd::Json::array();
  for (const xrd::CurveSegment& segment : computation.segments) {
    xrd::Json item = xrd::Json::object();
    item.set("begin", xrd::Json::integer(static_cast<long long>(segment.begin)));
    item.set("end", xrd::Json::integer(static_cast<long long>(segment.end)));
    item.set("n_points", xrd::Json::integer(static_cast<long long>(segment.size())));
    segments_json.push(item);
  }
  root.set("segments", segments_json);

  xrd::Json smooth_json = xrd::Json::object();
  smooth_json.set("enabled", xrd::Json::boolean(computation.smooth_settings.enabled));
  smooth_json.set("applied", xrd::Json::boolean(computation.smooth_settings.applied));
  smooth_json.set("method", xrd::Json::string(computation.smooth_settings.method));
  smooth_json.set("window_points", xrd::Json::integer(computation.smooth_settings.window_points));
  smooth_json.set("window_points_used",
                  xrd::Json::integer(computation.smooth_settings.window_points_used));
  smooth_json.set("window_deg", xrd::Json::number(computation.smooth_settings.window_deg));
  smooth_json.set("poly_order", xrd::Json::integer(computation.smooth_settings.poly_order));
  smooth_json.set("note", xrd::Json::string(computation.smooth_settings.note));
  root.set("smooth", smooth_json);

  // Найденные пики: центр, высота, ширина, площадь и источник параметров.
  xrd::Json peaks_json = xrd::Json::array();
  for (const xrd::Peak& peak : computation.peaks) {
    xrd::Json item = xrd::Json::object();
    item.set("two_theta_deg", xrd::Json::number(peak.two_theta_deg));
    item.set("height", xrd::Json::number(peak.intensity));
    item.set("fwhm_deg", xrd::Json::number(peak.fwhm_deg));
    item.set("area", xrd::Json::number(peakArea(
        computation.x, computation.corrected, peak.left_base_two_theta_deg,
        peak.right_base_two_theta_deg)));
    item.set("source", xrd::Json::string("detected"));
    item.set("prominence", xrd::Json::number(peak.prominence));
    peaks_json.push(item);
  }
  root.set("peaks", peaks_json);

  // Компоненты разложения: параметры и их неопределённость.
  xrd::Json components_json = xrd::Json::array();
  for (const xrd::CurveComponent& component : computation.components) {
    xrd::Json item = xrd::Json::object();
    item.set("two_theta_deg", xrd::Json::number(component.two_theta_deg));
    item.set("height", xrd::Json::number(component.height));
    item.set("fwhm_deg", xrd::Json::number(component.fwhm_deg));
    item.set("area", xrd::Json::number(component.area));
    item.set("mixing", xrd::Json::number(component.mixing));
    item.set("parameter_source", xrd::Json::string(component.parameter_source));
    item.set("ambiguous", xrd::Json::boolean(component.ambiguous));
    item.set("ambiguity_reason", component.ambiguity_reason.empty()
                                     ? xrd::Json::null()
                                     : xrd::Json::string(component.ambiguity_reason));
    item.set("center_sigma", xrd::Json::number(component.center_sigma));
    item.set("area_sigma", xrd::Json::number(component.area_sigma));
    item.set("fwhm_sigma", xrd::Json::number(component.fwhm_sigma));
    components_json.push(item);
  }
  root.set("components", components_json);

  // Наблюдаемые группы и решение по моделям: аддитивный блок отчёта.
  xrd::Json groups_json = xrd::Json::array();
  for (const xrd::ObservedGroup& group : computation.observed_groups) {
    xrd::Json item = xrd::Json::object();
    item.set("index", xrd::Json::integer(static_cast<long long>(group.index)));
    item.set("two_theta_deg", xrd::Json::number(group.two_theta_deg));
    item.set("intensity", xrd::Json::number(group.intensity));
    item.set("fwhm_deg", xrd::Json::number(group.fwhm_deg));
    item.set("first_point",
             xrd::Json::integer(static_cast<long long>(group.first_point)));
    item.set("last_point",
             xrd::Json::integer(static_cast<long long>(group.last_point)));
    item.set("n_points",
             xrd::Json::integer(static_cast<long long>(group.points.size())));
    item.set("chosen_model", xrd::Json::string(group.chosen_model));
    item.set("alternative_model", group.alternative_model.empty()
                                     ? xrd::Json::null()
                                     : xrd::Json::string(group.alternative_model));
    item.set("decision_reason", xrd::Json::string(group.decision_reason));
    item.set("ambiguous", xrd::Json::boolean(group.ambiguous));
    item.set("ambiguity_reason", group.ambiguity_reason.empty()
                                     ? xrd::Json::null()
                                     : xrd::Json::string(group.ambiguity_reason));
    item.set("total_area", xrd::Json::number(group.total_area));
    item.set("total_area_uncertainty",
             xrd::Json::number(group.total_area_uncertainty));
    xrd::Json group_components_json = xrd::Json::array();
    for (const xrd::GroupComponent& component : group.components) {
      xrd::Json component_item = xrd::Json::object();
      component_item.set("id", xrd::Json::string(component.id));
      component_item.set("two_theta_deg", xrd::Json::number(component.two_theta_deg));
      component_item.set("height", xrd::Json::number(component.height));
      component_item.set("fwhm_deg", xrd::Json::number(component.fwhm_deg));
      component_item.set("area", xrd::Json::number(component.area));
      component_item.set("parameter_source",
                         xrd::Json::string(component.parameter_source));
      component_item.set("reliable", xrd::Json::boolean(component.reliable));
      component_item.set("reliability_reason", component.reliability_reason.empty()
                                                  ? xrd::Json::null()
                                                  : xrd::Json::string(component.reliability_reason));
      component_item.set("reflection_id", component.reflection_id.empty()
                                              ? xrd::Json::null()
                                              : xrd::Json::string(component.reflection_id));
      component_item.set("spectral_component",
                         component.spectral_component.empty()
                             ? xrd::Json::null()
                             : xrd::Json::string(component.spectral_component));
      component_item.set("spectral_ratio", xrd::Json::number(component.spectral_ratio));
      component_item.set("phase_id", component.phase_id.empty()
                                        ? xrd::Json::null()
                                        : xrd::Json::string(component.phase_id));
      component_item.set("hkl", xrd::Json::array());
      group_components_json.push(component_item);
    }
    item.set("components", group_components_json);
    groups_json.push(item);
  }
  root.set("groups", groups_json);

  // Сводка решения по группам.
  xrd::Json group_summary = xrd::Json::object();
  group_summary.set("chosen_model", computation.chosen_model.empty()
                                      ? xrd::Json::null()
                                      : xrd::Json::string(computation.chosen_model));
  group_summary.set("alternative_model", computation.alternative_model.empty()
                                              ? xrd::Json::null()
                                              : xrd::Json::string(computation.alternative_model));
  group_summary.set("decision_reason", computation.decision_reason.empty()
                                           ? xrd::Json::null()
                                           : xrd::Json::string(computation.decision_reason));
  group_summary.set("total_area", xrd::Json::number(computation.total_area));
  group_summary.set("ambiguous", xrd::Json::boolean(computation.ambiguous));
  group_summary.set("ambiguity_reason", computation.ambiguity_reason.empty()
                                            ? xrd::Json::null()
                                            : xrd::Json::string(computation.ambiguity_reason));
  root.set("group_summary", group_summary);

  // Диагностика разбора: время, число стартов и итераций, число
  // отклонённых расширенных моделей.
  xrd::Json group_selection = xrd::Json::object();
  group_selection.set("n_groups",
                      xrd::Json::integer(static_cast<long long>(
                          computation.model_selection.n_groups)));
  group_selection.set("n_extended_accepted",
                      xrd::Json::integer(static_cast<long long>(
                          computation.model_selection.n_extended_accepted)));
  group_selection.set("n_extended_rejected",
                      xrd::Json::integer(static_cast<long long>(
                          computation.model_selection.n_extended_rejected)));
  group_selection.set("n_starts",
                      xrd::Json::integer(static_cast<long long>(
                          computation.model_selection.n_starts)));
  group_selection.set("n_iterations",
                      xrd::Json::integer(static_cast<long long>(
                          computation.model_selection.n_iterations)));
  group_selection.set("elapsed_ms", xrd::Json::number(computation.model_selection.elapsed_ms));
  group_selection.set("mode", xrd::Json::string(computation.model_selection.mode));
  group_selection.set("note", xrd::Json::string(computation.model_selection.note));
  root.set("group_selection", group_selection);

  // Подробный отчёт по группам — по запросу.
  if (has(opts, "group-details")) {
    xrd::Json details = xrd::Json::array();
    for (const xrd::ObservedGroup& group : computation.observed_groups) {
      std::string text = "группа " + std::to_string(group.index) + ": 2θ = " +
                         num(group.two_theta_deg) + "°, ширина = " +
                         num(group.fwhm_deg) + "°, модель = " + group.chosen_model +
                         ", площадь = " + num(group.total_area) +
                         (group.ambiguous ? ", индивидуальные параметры неоднозначны"
                                           : "") +
                         "; " + group.decision_reason;
      details.push(xrd::Json::string(text));
    }
    root.set("group_details", details);
  }
  root.set("quality_raw", qualityJson(computation.quality));
  root.set("quality_smooth", qualityJson(computation.quality_smooth));

  if (!emitJson(opts, root)) return 1;

  const std::string csvPath = optString(opts, "csv", "");
  if (!csvPath.empty()) {
    std::vector<std::string> header;
    header.push_back("two_theta_deg");
    header.push_back("raw");
    header.push_back("background");
    header.push_back("corrected");
    header.push_back("smoothed");
    header.push_back("fit");
    header.push_back("residual_smooth");
    header.push_back("residual_raw");
    header.push_back("mask");
    std::vector<std::vector<std::string>> rows;
    for (std::size_t i = 0; i < computation.x.size(); ++i) {
      const auto value = [&](const std::vector<double>& array) {
        return (i < array.size()) ? num(array[i]) : std::string("");
      };
      std::vector<std::string> row;
      row.push_back(value(computation.x));
      row.push_back(value(computation.raw));
      row.push_back(value(computation.background));
      row.push_back(value(computation.corrected));
      row.push_back(value(computation.smoothed));
      row.push_back(value(computation.fit_curve));
      row.push_back(value(computation.residual_smooth));
      row.push_back(value(computation.residual_raw));
      row.push_back(i < computation.mask.size() ? std::string(computation.mask[i] ? "1" : "0")
                                                : std::string(""));
      rows.push_back(row);
    }
    try {
      xrd::writeCsvFile(csvPath, header, rows);
    } catch (const std::exception& e) {
      reportError("не удалось записать CSV", e.what());
      return 1;
    }
  }
  return 0;
}

#endif  // XRD_WITH_ENGINE

}  // namespace

namespace xrd {

int runCli(int argc, char** argv) {
  if (argc < 2) {
    printCliUsage();
    return 2;
  }
  const std::string command = argv[1];
  if (command == "help" || command == "--help" || command == "-h") {
    printCliUsage();
    return 0;
  }
  const Options opts = parseOptions(argc, argv, 2);
  if (command == "profile") return commandProfile(opts);
  if (command == "background") return commandBackground(opts);
  if (command == "peaks") return commandPeaks(opts);
  if (command == "metrics") return commandMetrics(opts);
  if (command == "cif") return commandCif(opts);
#ifdef XRD_WITH_ENGINE
  if (command == "refine") return commandRefine(opts);
  if (command == "rank") return commandRank(opts);
  if (command == "curve") return commandCurve(opts);
#endif
  std::cerr << "Неизвестная команда: " << command << "\n";
  printCliUsage();
  return 2;
}

}  // namespace xrd

