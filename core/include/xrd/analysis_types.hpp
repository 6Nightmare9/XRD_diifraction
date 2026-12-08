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
#include "xrd/full_curve.hpp"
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
    /// Сигнал за вычетом фона I_corr = I_raw − B (полная сетка).
    std::vector<double> corrected;
    /// Сглаженный сигнал детекции I_smooth (полная сетка).
    std::vector<double> smoothed;
    /// Настройки сглаживания, по которым получен I_smooth.
    SmoothSettings smooth_settings;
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
    /// Ширина окна сглаживания в градусах 2θ (0 — окно задано в точках).
    ///
    /// Окно в градусах не зависит от шага сетки: при смене файла или шага
    /// число точек окна пересчитывается, угловой охват фильтра остаётся
    /// заданным.
    double smooth_window_deg = 0.0;
    /// Метод сглаживания («savgol»).
    std::string smooth_method = "savgol";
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
    /// Настройки сглаживания, по которым построен smoothed.
    SmoothSettings smooth_settings;
    /// Сегменты сигнала: непрерывные участки, не разорванные пропуском
    /// измерения и не содержащие точек вне маски.
    ///
    /// Фильтр сглаживания применяется к сегментам отдельно, поэтому
    /// интенсивность не переносится через разрыв.
    std::vector<CurveSegment> segments;
    /// I_fit — сумма вкладов компонент над фоном (эмпирическое
    /// разложение по всему выбранному диапазону).
    std::vector<double> fit_curve;
    /// Параметры компонент разложения.
    std::vector<CurveComponent> components;
    /// Качество полной кривой по остатку ΔI_raw.
    CurveQuality quality;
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

// --- Наблюдаемые группы и компоненты ----------------------------------------

/// Компонента модели внутри группы.
///
/// Компонент — НЕ измерение: это предложение, как описать наблюдаемую
/// группу. Поэтому у компоненты есть признак надёжности (reliable) и
/// причина, по которой индивидуальные параметры нельзя считать
/// определёнными.
///
/// Тип описан раньше группы: группа содержит список компонент.
struct GroupComponent {
    std::string id;                 ///< устойчивый идентификатор компоненты
    double two_theta_deg = 0.0;
    double height = 0.0;
    double fwhm_deg = 0.0;
    double area = 0.0;
    std::string parameter_source;   ///< "detected" | "initial" | "manual" | "spectral"
    bool reliable = true;            ///< индивидуальные параметры определены надёжно
    std::string reliability_reason;  ///< почему ненадёжно (пусто — надёжно)
    std::string reflection_id;       ///< общее для спектральных компонент одного hkl
    std::string spectral_component;  ///< "Kalpha1" | "Kalpha2" | "" (не спектральная)
    double spectral_ratio = 0.0;     ///< I(λ2)/I(λ1) для спектральных компонент
    std::string phase_id;            ///< фаза-кандидат (если компонента отнесена к фазе)
    std::vector<int> hkl;            ///< кристаллографическое отражение
};

/// Наблюдаемая группа на экспериментальной сетке.
///
/// Группа — единственная единица, за которую отвечает исследователь: «вот
/// что измерено». Внутри группы может быть одна компонента (простая модель)
/// или две перекрывающиеся (расширенная модель); какая модель принята и
/// почему — в chosen_model и decision_reason. Суммарная площадь группы
/// (total_area) устойчива там, где индивидуальные площади расходятся между
/// стартами: индивидуальные оценки при этом не выбрасываются, а помечаются
/// признаком reliable.
struct ObservedGroup {
    std::size_t index = 0;              ///< номер группы в порядке 2θ
    double two_theta_deg = 0.0;         ///< центр наблюдаемого максимума
    double intensity = 0.0;             ///< высота наблюдаемого максимума, counts
    double fwhm_deg = 0.0;              ///< наблюдаемая ширина, ° 2θ
    std::size_t first_point = 0;        ///< индекс первой точки группы
    std::size_t last_point = 0;         ///< индекс последней точки группы
    std::vector<std::size_t> points;    ///< точки группы на полной сетке
    std::vector<GroupComponent> components;  ///< предложенные компоненты модели
    std::string chosen_model;           ///< "single" | "extended"
    std::string alternative_model;      ///< альтернатива, если рассматривалась
    std::string decision_reason;        ///< почему принята именно эта модель
    bool ambiguous = false;             ///< индивидуальные параметры неоднозначны
    std::string ambiguity_reason;
    double total_area = 0.0;            ///< суммарная площадь группы (устойчивая)
    double total_area_uncertainty = 0.0;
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
/// Полная кривая (те же точки, та же маска) описывается дополнительными
/// массивами:
///
///   * corrected       — I_corr = I_raw − B;
///   * smoothed        — I_smooth = Smooth(I_corr) (по сегментам);
///   * fit_curve       — I_fit: сумма вкладов над фоном;
///   * residual_smooth — ΔI_smooth = I_smooth − I_fit;
///   * residual_raw    — ΔI_raw = I_raw − (B + I_fit).
///
/// Основное сравнение вариантов обработки идёт по ΔI_raw: именно он
/// сравнивает модель с ИЗМЕРЕНИЕМ, а не с его обработанной версией.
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

    // --- полная кривая: фон → I_corr → I_smooth → пики → I_fit ---------
    //
    // Эти массивы описывают ВСЮ экспериментальную кривую, а не только
    // фазовую модель. Они заполняются и в фазовом режиме, и в эмпирическом
    // (разложение на компоненты), поэтому график, метрики, экспорт и
    // отчёт всегда читают одни и те же числа.
    std::vector<double> corrected;      ///< I_corr = I_raw − B (counts)
    std::vector<double> smoothed;       ///< I_smooth = Smooth(I_corr) (counts)
    std::vector<double> fit_curve;      ///< I_fit: сумма вкладов над фоном (counts)
    std::vector<double> residual_smooth;///< ΔI_smooth = I_smooth − I_fit (counts)
    std::vector<double> residual_raw;   ///< ΔI_raw = I_raw − (B + I_fit) (counts)
    /// Режим модели: «phase» — фазовая модель, «empirical» — разложение
    /// на компоненты. Хороший профильный фит сам по себе не устанавливает
    /// фазовый состав, поэтому режим указывается явно.
    std::string curve_mode = "phase";
    /// Настройки сглаживания, по которым получен I_smooth.
    SmoothSettings smooth_settings;
    /// Сегменты сигнала (для отчёта и диагностики).
    std::vector<CurveSegment> segments;
    /// Параметры компонент разложения (эмпирический режим).
    std::vector<CurveComponent> components;
    /// Пики, найденные по I_smooth (начальные оценки компонент).
    std::vector<Peak> peaks;
    /// Качество полной кривой по остатку ΔI_raw.
    CurveQuality quality;
    /// Качество обработанной кривой по остатку ΔI_smooth.
    CurveQuality quality_smooth;

    // --- наблюдаемые группы и выбор модели --------------------------------
    //
    // Разбор перекрывающихся профилей: наблюдаемая группа — это максимум
    // экспериментальной кривой, а внутри группы выбрана модель (простая —
    // одна псевдо-Войга, расширенная — две перекрывающиеся компоненты).
    // Суммарная площадь группы (total_area) устойчива, индивидуальные
    // оценки компонент помечаются признаком надёжности и причиной.
    //
    // Поля аддитивные: старые результаты читаются без изменений.
    std::vector<ObservedGroup> observed_groups;    ///< наблюдаемые группы
    std::vector<GroupComponent> group_components;  ///< компоненты всех групп
    /// Принятая модель по сводке: "single" | "extended" | "mixed" | "".
    std::string chosen_model;
    /// Альтернативная модель, если она рассматривалась.
    std::string alternative_model;
    /// Сводка решения по группам (почему приняты именно эти модели).
    std::string decision_reason;
    /// Суммарная площадь всех групп.
    double total_area = 0.0;
    /// Индивидуальные параметры хотя бы одной группы неоднозначны.
    bool ambiguous = false;
    /// Почему параметры неоднозначны.
    std::string ambiguity_reason;
    /// Диагностика разбора групп: время, число стартов и итераций, число
    /// отклонённых расширенных моделей.
    CurveModelSelection model_selection;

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
