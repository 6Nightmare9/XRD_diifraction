#pragma once

// ---------------------------------------------------------------------------
// Типы прикладных операций xrdtoolkit 2.0.
//
// Этот заголовок — публичный контракт прикладного слоя (xrd::AnalysisService,
// см. xrd/analysis_service.hpp). Здесь описаны только ТИПЫ; научные формулы
// здесь не дублируются: все расчётные величины берутся из типов ядра
// (xrd::Profile, xrd::RefineConfig, xrd::RefineResult, xrd::CandidateEvaluation,
// xrd::Quantification, xrd::ReferencePhase), а прикладной слой только
// координирует их вызов.
//
// Правило: если тип уже есть в ядре — оборачиваем его, а не заводим вторую
// копию. Единственное исключение — xrd::PhaseModel: в ядре нет типа с
// подписью для интерфейса, поэтому это тонкая обёртка над xrd::ReferencePhase.
// ---------------------------------------------------------------------------

#include <cstddef>
#include <string>
#include <vector>

#include "xrd/background.hpp"
#include "xrd/engine.hpp"
#include "xrd/metrics.hpp"
#include "xrd/peaks.hpp"
#include "xrd/profile.hpp"
#include "xrd/quantify.hpp"
#include "xrd/spectrum.hpp"
#include "xrd/theory.hpp"

namespace xrd {

// --- Фаза -------------------------------------------------------------------

/// Модель фазы для прикладных операций.
///
/// Тонкая обёртка над эталонной фазой ядра (xrd::ReferencePhase): ячейка,
/// кристаллическая система, отражения, эталонные интенсивности и коэффициент
/// рассеяния остаются в ядре и здесь не дублируются. Обёртка добавляет только
/// подпись для интерфейса и отчёта.
struct PhaseModel {
    ReferencePhase phase;  ///< эталонная фаза ядра
    std::string label;     ///< подпись для интерфейса и отчёта

    /// Ссылка на эталонную фазу ядра.
    const ReferencePhase& reference() const noexcept { return phase; }
    /// Ссылка на эталонную фазу ядра (для правок).
    ReferencePhase& reference() noexcept { return phase; }
    /// Идентификатор фазы (из ядра).
    const std::string& phase_id() const noexcept { return phase.phase_id; }
};

// --- Измерение --------------------------------------------------------------

/// Измерение: профиль, прочитанный из файла, и результат чтения.
///
/// Ошибка чтения не бросается наружу: она лежит в error, а профиль в этом
/// случае пуст. Так ошибка файла не роняет приложение.
struct Measurement {
    Profile profile;                    ///< профиль ядра (xrd::Profile)
    std::vector<std::string> warnings;  ///< предупреждения чтения
    std::string error;                  ///< непусто — файл не прочитан
    /// Чтение удалось.
    bool ok() const noexcept { return error.empty(); }
    /// Число точек профиля.
    std::size_t size() const noexcept { return profile.size(); }
};

// --- Ручные правки ----------------------------------------------------------

/// Ручной пик, заданный пользователем.
struct ManualPeakEdit {
    double two_theta_deg = 0.0;  ///< положение, ° 2θ
    double intensity = 0.0;      ///< интенсивность
    double fwhm_deg = 0.0;       ///< ширина на половине высоты, ° 2θ
};

/// Ручная правка ширины пика (FWHM), привязанная к позиции 2θ.
struct PeakWidthEdit {
    double two_theta_deg = 0.0;  ///< положение, ° 2θ
    double fwhm_deg = 0.0;       ///< ширина на половине высоты, ° 2θ
};

/// Ручные правки, наложенные пользователем поверх измерения.
///
/// Правки не меняют физику ядра: они описывают то, что наложено поверх
/// результата расчёта (опорные точки фона, заданные вручную пики и ширины).
struct ManualEdits {
    std::vector<BackgroundAnchor> background_anchors;  ///< опорные точки ручного фона
    std::vector<ManualPeakEdit> peaks;                 ///< ручные пики
    std::vector<PeakWidthEdit> peak_widths;            ///< ручные ширины пиков
    /// Правок нет.
    bool empty() const noexcept {
        return background_anchors.empty() && peaks.empty() && peak_widths.empty();
    }
};

// --- Подгонка ---------------------------------------------------------------

/// Вход подгонки: всё, что нужно движку уточнения, и ничего лишнего.
///
/// Один и тот же вход используется и для итогового уточнения (refine), и для
/// пробной подгонки кандидатов (rank_candidates). Поэтому маска, применённый
/// фон, спектр и схема весов в обоих случаях одни и те же, а Rwp кандидатов
/// измеряется в той же шкале, что и Rwp уточнения.
///
/// Маска задана для ПОЛНОЙ сетки профиля (пустой вектор — все точки входят);
/// срез по маске делает прикладной слой, одинаково для обеих операций.
/// Источник интенсивностей, которые поступают в подгонку.
enum class IntensitySource {
    Raw,                  ///< исходный сигнал измерения
    BackgroundSubtracted, ///< сигнал за вычетом фона
};

struct FitInput {
    /// Идентификатор образца: результат фоновой задачи привязан к нему.
    std::string sample_id;
    /// Идентификатор профиля (имя образца) — для отчётов.
    std::string profile_id;
    /// Путь к исходному файлу измерения.
    std::string source_path;
    /// Ревизия настроек (маска, фон, пики, спектр, веса, набор фаз).
    unsigned long long settings_revision = 0;

    /// Ось 2θ среза (°).
    std::vector<double> x;
    /// Интенсивности среза; источник задан полем intensity_source.
    std::vector<double> y;
    /// Фон, входящий в модель (пусто — нулевой фон).
    std::vector<double> background;
    /// Фон, вычтенный на этапе предобработки (для шкалы R-факторов).
    std::vector<double> background_offset;
    /// Неопределённости интенсивностей (пусто — столбца σ нет).
    std::vector<double> sigma;
    bool has_sigma = false;
    /// Веса точек (пусто — равные).
    std::vector<double> weights;
    /// Маска полной сетки: 1 — точка входит в анализ (пусто — все точки).
    std::vector<char> mask;
    /// Индекс каждой точки среза в полной сетке профиля.
    std::vector<std::size_t> source_index;
    /// Наблюдаемые пики (найденные и ручные). Пусто — пики ищутся по сигналу.
    std::vector<Peak> peaks;
    /// Спектр излучения — единый для пробной и итоговой подгонки.
    std::vector<SpectrumComponent> spectrum;
    /// Конфигурация уточнения — единая для пробной и итоговой подгонки.
    RefineConfig config;
    /// Откуда взяты интенсивности среза.
    IntensitySource intensity_source = IntensitySource::Raw;
    /// Схема весов (для отчёта и состояния).
    std::string weights_scheme = kWeightsUnit;

    /// Число точек среза.
    std::size_t n_points() const noexcept { return x.size(); }
    /// Число точек, прошедших маску.
    std::size_t n_selected() const noexcept;
    /// Проверка согласованности массивов; при несоответствии — причина.
    bool check(std::string& reason) const;
};

/// Параметры уточнения.
struct RefinementOptions {
    RefineConfig config;   ///< конфигурация движка (xrd::RefineConfig)
    bool quantify = true;  ///< считать количественный анализ по Хиллу–Хоуарду
};

/// Результат уточнения.
struct RefinementResult {
    RefineResult refinement;        ///< результат движка (xrd::RefineResult)
    Quantification quantification;  ///< количественный анализ (xrd::Quantification)
    bool has_quantification = false;  ///< выполнен ли количественный анализ
    std::string error;               ///< непусто — уточнение не выполнено
    /// Уточнение выполнено.
    bool ok() const noexcept { return error.empty(); }
};

/// Параметры ранжирования кандидатов.
struct RankingOptions {
    double min_delta_rwp_percent_points = 1.0;  ///< порог улучшения Rwp, п.п.
    int min_exclusive_matches = 2;              ///< минимум уникальных совпадений
    std::size_t limit = 0;  ///< ограничение числа кандидатов (0 — без ограничения)
};

/// Результат ранжирования кандидатов.
struct RankingResult {
    std::vector<CandidateEvaluation> candidates;   ///< оценки кандидатов
    std::vector<std::vector<UnmatchedRef>> unmatched_ref;  ///< линии без наблюдения
    std::vector<std::vector<UnmatchedObs>> unmatched_obs;  ///< пики без объяснения
    double rwp_before = 0.0;  ///< Rwp активного набора (та же подгонка, что и refine)
    std::string weights_scheme;  ///< схема весов, заданная входом подгонки
    std::string error;           ///< непусто — ранжирование не выполнено
    /// Ранжирование выполнено.
    bool ok() const noexcept { return error.empty(); }
};

// --- Подготовка -------------------------------------------------------------

/// Параметры подготовки профиля: фон, поиск пиков, спектр и маска.
struct PreparationOptions {
    BackgroundConfig background;  ///< расчёт фона
    PeakConfig peaks;             ///< поиск пиков
    std::vector<SpectrumComponent> spectrum;  ///< спектр излучения (пусто — из профиля)
    bool use_manual_background = true;  ///< опорные точки имеют приоритет над методом
    bool smooth = true;                 ///< сглаживать сигнал детекции
    bool use_mask_range = false;        ///< ограничить анализ диапазоном 2θ
    double mask_from_deg = 0.0;         ///< начало диапазона, ° 2θ
    double mask_to_deg = 0.0;           ///< конец диапазона, ° 2θ
};

/// Подготовленный профиль: фон, сигнал за вычетом фона, пики и маска.
///
/// Это результат подготовки (xrd::AnalysisService::prepare_profile) и, с
/// другой стороны, источник входа подгонки (FitInput).
struct PreparedProfile {
    std::vector<double> x;             ///< сетка 2θ (°)
    std::vector<double> raw;            ///< исходный сигнал
    std::vector<double> background;     ///< рассчитанный фон
    std::vector<double> corrected;      ///< сигнал за вычетом фона
    std::vector<double> smoothed;       ///< сглаженный сигнал детекции
    std::vector<Peak> peaks;            ///< пики (с учётом ручных правок)
    std::vector<char> mask;             ///< маска точек: 1 — точка входит в анализ
    std::vector<SpectrumComponent> spectrum;  ///< спектр излучения анализа
    std::vector<double> sigma;          ///< неопределённости из файла
    bool has_sigma = false;             ///< задана ли модель неопределённостей
    std::string sigma_reason;           ///< почему неопределённостей нет
    std::string background_method;      ///< применённый метод фона
    double noise_gain = 1.0;            ///< во сколько раз сглаживание подавило шум
    std::vector<std::string> warnings;  ///< предупреждения подготовки
    std::string error;                  ///< непусто — подготовка не выполнена
    /// Подготовка выполнена.
    bool ok() const noexcept { return error.empty(); }
    /// Число точек профиля.
    std::size_t size() const noexcept { return x.size(); }
    /// Схема весов по умолчанию: по σ, если столбец есть, иначе единичная.
    std::string default_weights_scheme() const;
    /// Собирает вход подгонки по подготовленному профилю.
    ///
    /// @param profile_id    идентификатор профиля
    /// @param source_path   путь к исходному файлу
    /// @param weights_scheme схема весов (пусто — по умолчанию для профиля)
    [[nodiscard]] FitInput make_fit_input(const std::string& profile_id,
                                          const std::string& source_path,
                                          const std::string& weights_scheme = "") const;
};

// --- Единый результат профильного расчёта -----------------------------------

/// Результат одного профильного расчёта.
///
/// Это единственный источник чисел для графика, для метрик, для оценки
/// кандидатов и для экспорта: и окно, и командная строка получают его из
/// одного и того же вызова xrd::AnalysisService::compute_profile(), поэтому
/// расхождение между двумя точками входа невозможно по построению.
///
/// Единицы и смысл массивов (углы — в градусах 2θ, интенсивности — в counts
/// детектора):
///
///   * x          — угловая сетка образца, полная (без учёта маски);
///   * raw        — исходный сигнал измерения: без сглаживания и без
///                   вычитания фона;
///   * background — фон, посчитанный программой или заданный вручную;
///   * mask       — маска точек: 1 — точка входит в анализ;
///   * observed   — наблюдаемый сигнал в шкале расчёта: raw, если фон не
///                   вычтен, и raw − background, если вычтен;
///   * calculated — полный расчёт: background + сумма фазовых вкладов
///                   (в режиме «фон вычтен» — только сумма фазовых вкладов);
///   * phase_sum  — сумма фазовых вкладов в шкале calculated;
///   * residual   — ΔI = observed − calculated (точки вне маски — NaN).
///
/// Тождество, которое обязано выполняться поточечно (проверяется
/// xrd::checkResidualIdentity):
///
///     ΔI = Iисходное − (Iфон + сумма фазовых вкладов)
///        = (Iисходное − Iфон) − сумма фазовых вкладов.
///
/// Оно выполняется в обоих режимах фона: режим меняет лишь то, в какой
/// шкале записан observed, но не величину остатка.
struct ProfileComputation {
    /// Идентификатор образца: к нему привязывается результат фоновой задачи.
    std::string sample_id;
    /// Идентификатор профиля (имя образца) — для отчёта.
    std::string profile_id;
    /// Путь к исходному файлу измерения.
    std::string source_path;
    /// Ревизия настроек, для которых посчитан результат.
    unsigned long long settings_revision = 0;

    std::vector<double> x;           ///< сетка 2θ (°), полная
    std::vector<double> raw;         ///< исходный сигнал (counts)
    std::vector<double> background;  ///< фон (counts)
    std::vector<char> mask;          ///< маска точек: 1 — точка входит
    std::vector<double> observed;    ///< наблюдаемый сигнал в шкале расчёта
    std::vector<double> calculated;  ///< полный расчёт (counts)
    std::vector<double> phase_sum;   ///< сумма фазовых вкладов (counts)
    std::vector<double> residual;    ///< ΔI = observed − calculated (counts)

    /// Фазы в порядке расчёта: этот порядок сохраняется при сохранении
    /// проекта, и по нему же печатаются фазовые вклады.
    std::vector<std::string> phase_ids;
    /// Метрики по набору точек, попавших в анализ.
    Metrics metrics;
    /// Метрики посчитаны.
    bool has_metrics = false;
    /// Результат движка (метрики, отражения, свойства фаз, оптимизатор).
    RefineResult refinement;
    /// Непусто — расчёт не выполнен.
    std::string error;
    /// Расчёт выполнен.
    bool ok() const noexcept { return error.empty(); }
    /// Число точек полной сетки.
    std::size_t size() const noexcept { return x.size(); }
    /// Число точек, попавших в анализ.
    std::size_t n_selected() const noexcept;
};

/// Проверяет тождество остатка поточечно.
///
/// Проверяется, что для каждой точки, вошедшей в анализ,
///     ΔI = Iисходное − (Iфон + сумма фазовых вкладов)
/// и что та же величина получается в форме
///     ΔI = (Iисходное − Iфон) − сумма фазовых вкладов.
///
/// @param computation результат расчёта
/// @param reason      если тождество нарушено — конкретная причина
/// @param tolerance   допуск сравнения (по умолчанию 1e-9 от масштаба)
/// @return true — тождество выполняется поточечно.
bool checkResidualIdentity(const ProfileComputation& computation, std::string& reason,
                            double tolerance = 1e-9);

}  // namespace xrd
