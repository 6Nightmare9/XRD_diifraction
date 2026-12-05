#pragma once

// Мост к вычислительному ядру C++ для нативного окна на Qt5.
//
// Окно не содержит собственной физики: чтение профиля, фон, поиск пиков,
// полнопрофильное уточнение и оценка кандидатов выполняет ядро
// (core/), окно лишь показывает результаты и передаёт параметры.
//
// Единственный источник данных — структура Sample: исходная сетка, маска,
// фон, скорректированный сигнал, ручные пики и ширины, спектр, веса и
// активные фазы. И пробная оценка кандидатов, и итоговое уточнение берут
// одно и то же состояние (Bridge::analysisInput и Bridge::makeRefineConfig),
// поэтому любая правка — фон, опорные точки, пики, ширины, излучение,
// маска, веса — одинаково влияет на оба расчёта. После правки зависимые
// результаты помечаются устаревшими (Bridge::markStale) и это видно в
// окне и в отчёте.

#include <cstddef>
#include <string>
#include <vector>

#include "xrd/background.hpp"
#include "xrd/denoise.hpp"
#include "xrd/engine.hpp"
#include "xrd/peaks.hpp"
#include "xrd/profile.hpp"
#include "xrd/quantify.hpp"
#include "xrd/radiation.hpp"
#include "xrd/ranking.hpp"

namespace xrdqt {

/// Спектр излучения — модель ядра (core/src/radiation.hpp).
///
/// * FromHeader — длина волны из заголовка файла (например, «Anode: cu
///   1.54184» в .mdi; для SrW N5 это λ = 1,54184 Å). Это ЭФФЕКТИВНАЯ длина
///   волны прибора: сама по себе она не подтверждает выделение Kα1;
/// * Single — одночастотный режим с заданной вручную длиной волны;
/// * CuKa1 — монохроматический пресет Cu Kα1;
/// * CuDoublet — дублет Cu Kα1/Kα2: два положения одного отражения при общей
///   площади отражения; линии выводятся из эффективной λ заголовка, чтобы
///   взвешенное среднее линий совпало с измеренным;
/// * Custom — пользовательские параметры: две длины волн и отношение
///   I(λ₂)/I(λ₁).
///
/// Модель живёт в ядре: окно и командная строка выбирают источник излучения
/// одним и тем же кодом, поэтому расхождение между ними невозможно.
using Radiation = xrd::RadiationSpec;

/// Опорная точка ручного фона.
struct Anchor {
    double two_theta_deg = 0.0;
    double intensity = 0.0;
};

/// Ручной пик (заданный пользователем).
struct ManualPeak {
    double two_theta_deg = 0.0;
    double intensity = 0.0;
    double fwhm_deg = 0.0;
};

/// Ручная правка ширины пика (FWHM), привязанная к позиции 2θ.
struct PeakWidth {
    double two_theta_deg = 0.0;
    double fwhm_deg = 0.0;
};

/// Эталонная фаза для уточнения и для оценки кандидатов.
struct PhaseModel {
    xrd::ReferencePhase phase;
    std::string label;
};

/// Эталонная линия фазы: одно отражение и его положения по 2θ.
/// Для дублета в two_theta два значения — два положения одной линии.
struct PhaseLineView {
    xrd::Hkl hkl;
    std::vector<double> two_theta;
    double relative_intensity = 1.0;
};

/// Диагностика фазы (активной или кандидата) по актуальному списку пиков.
struct PhaseDiagnostics {
    std::string phase_id;
    int n_matched = 0;             ///< линии фазы, совпавшие с пиками образца
    int n_exclusive = 0;           ///< совпадения, не объяснённые активными фазами
    int n_newly_explained = 0;     ///< пики, впервые объяснённые этой фазой
    int n_unmatched_ref = 0;       ///< сильные эталонные линии без наблюдаемого пика
    int n_unmatched_obs = 0;       ///< наблюдаемые пики без объяснения
    std::vector<double> matched_two_theta;      ///< совпавшие линии, ° 2θ
    std::vector<std::string> matched_lines;     ///< «hkl @ 2θ»
    std::vector<double> unmatched_ref_two_theta;///< сильные линии без пика, ° 2θ
    std::vector<double> unmatched_obs_two_theta;///< необъяснённые пики, ° 2θ
    double quantifiable = -1.0;     ///< доля сильных линий, подтверждённых пиками (<0 — неизвестно)
};

/// Профиль образца со всем, что вычислено по нему.
/// Состояние ручных правок, сохранённое для отмены.
struct UndoState {
    std::vector<Anchor> anchors;
    std::vector<ManualPeak> manual_peaks;
    std::vector<PeakWidth> peak_widths;
};

struct Sample {
    bool loaded = false;
    std::string path;
    std::string label;
    /// Идентификатор образца: к нему привязывается результат фоновой задачи.
    std::string sample_id;
    /// Ревизия настроек: растёт при каждой правке состояния. Результат
    /// фоновой задачи, посчитанный для другой ревизии, не применяется.
    unsigned long long settings_revision = 0;
    std::vector<double> x;            ///< ось 2θ (исходная сетка)
    std::vector<double> raw;          ///< исходные интенсивности измерения
    std::vector<double> y;            ///< рабочий сигнал (raw или raw − фон)
    std::vector<double> sigma;        ///< неопределённости из файла (пусто — столбца σ нет)
    bool has_sigma = false;
    std::string sigma_reason;         ///< причина отсутствия σ
    std::vector<char> mask;           ///< маска точек: 1 — точка входит в анализ
    std::vector<double> weights;      ///< веса точек по выбранной схеме
    std::string weights_scheme = "unit";  ///< unit | poisson_from_sigma
    /// Уточнять ли параметры решётки (ячейки) активных фаз.
    bool refine_cell = true;
    std::vector<double> smoothed;     ///< сглаженный сигнал детекции
    std::vector<double> background;   ///< вычтенный фон (всегда считается от raw)
    std::vector<double> corrected;    ///< сигнал за вычетом фона (raw − фон)
    bool subtract_background = false; ///< режим «Вычесть фон»
    std::vector<xrd::Peak> peaks;     ///< найденные пики
    std::vector<Anchor> anchors;      ///< ручные опорные точки фона
    std::vector<ManualPeak> manual_peaks;   ///< ручные пики
    std::vector<PeakWidth> peak_widths;     ///< ручные значения FWHM
    std::vector<PhaseModel> active;   ///< принятые фазы
    std::vector<PhaseModel> candidates_pool;   ///< кандидаты (база эталонов)
    std::vector<std::size_t> preselected;      ///< отобранные для оценки индексы пула
    std::vector<xrd::CandidateEvaluation> candidates;   ///< оценка кандидатов
    std::vector<PhaseDiagnostics> diagnostics;   ///< диагностика по каждому кандидату
    std::vector<std::vector<xrd::UnmatchedRef>> unmatched_ref;
    std::vector<std::vector<xrd::UnmatchedObs>> unmatched_obs;
    bool has_refinement = false;
    xrd::RefineResult refinement;
    /// Свойства активных фаз (ячейка, объём, определимость, вклад, доля).
    std::vector<xrd::PhaseProperties> properties;
    bool has_quantification = false;         ///< выполнен ли количественный анализ
    xrd::Quantification quantification;      ///< массовые доли по Хиллу–Хоуарду
    Radiation radiation;          ///< выбранный спектр излучения
    std::vector<xrd::SpectrumComponent> spectrum;   ///< единый спектр анализа
    bool background_manual = false;
    std::string background_method = "polynomial";
    int background_degree = 8;
    std::string interpolation = "pchip";
    std::string boundary = "clamp";
    double min_delta_rwp_percent_points = 1.0;  ///< порог улучшения Rwp для рекомендации, п.п.
    int min_exclusive_matches = 2;              ///< минимум уникальных совпадений для рекомендации
    // --- устаревание результатов ---
    bool refinement_stale = false;   ///< уточнение не соответствует текущему состоянию
    bool candidates_stale = false;   ///< оценка кандидатов не соответствует состоянию
    std::vector<std::string> stale_reasons;   ///< почему результаты устарели
};

/// Разностная кривая для показа: вертикальный масштаб и смещение.
///
/// Масштаб и смещение применяются ТОЛЬКО к отрисовке: экспортируемые остатки
/// (sample.refinement.residual) и все метрики, посчитанные по ним, от этих
/// преобразований не зависят. Проверяется отдельной проверкой.
std::vector<double> differenceCurveForDisplay(const std::vector<double>& residual,
                                              double scale, double offset);

/// Обёртка над ядром: состояние образца и операции над ним.
class Bridge {
public:
    /// Читает профиль (.mdi или текстовый формат).
    bool loadProfile(const std::string& path, std::string& error);
    /// Считает фон выбранным методом (ручной — по опорным точкам).
    /// Фон всегда считается от исходных интенсивностей (sample.raw), а не
    /// от уже скорректированного сигнала, поэтому повторное применение фона
    /// даёт тот же результат.
    bool computeBackground(std::string& error);
    /// Настройки шумоподавления, по которым ищутся пики.
    ///
    /// Сглаженный сигнал нужен только для детекции пиков; уточнение всегда
    /// идёт по исходным наблюдениям.
    void setDenoiseOptions(const xrd::DenoiseOptions& options);
    /// Настройки шумоподавления, действующие в образце.
    const xrd::DenoiseOptions& denoiseOptions() const { return denoise_options_; }

    /// Запомнить текущее состояние ручных правок (опорные точки, пики, ширины).
    ///
    /// Вызывается перед каждой ручной правкой — кнопка «Отменить правку»
    /// возвращает предыдущее состояние.
    void pushUndoState();
    /// Отменить последнюю ручную правку.
    bool undoLastEdit(std::string& error);
    /// Есть ли что отменять.
    bool canUndo() const { return !undo_states_.empty(); }

    /// Ищет пики над фоном.
    bool detectPeaks(std::string& error);
    /// Пересчитывает фон и пики по текущим настройкам.
    bool recompute(std::string& error);
    /// Выполняет полнопрофильное уточнение по набору активных фаз.
    bool refine(const std::vector<xrd::SpectrumComponent>& spectrum,
                std::string& error);
    /// Выполняет полнопрофильное уточнение при едином спектре образца.
    bool refine(std::string& error);
    /// Уточнение с проверкой актуальности состояния: если образец или
    /// настройки изменились после запуска фоновой задачи, результат не
    /// применяется.
    bool refine(const std::string& sample_id, unsigned long long revision,
                std::string& error);
    /// Оценивает кандидатов по пробной подгонке (единый спектр и настройки).
    bool rank(const std::vector<xrd::SpectrumComponent>& spectrum,
              std::string& error);
    /// Оценивает отобранных кандидатов по пробной подгонке.
    bool rank(std::string& error);
    /// Оценивает всех кандидатов пула.
    bool rankAll(std::string& error);
    /// Оценивает одного кандидата по идентификатору фазы.
    bool rankOne(const std::string& phase_id, std::string& error);
    /// Добавляет фазу в активный набор: совместно уточняет активные фазы и
    /// заново оценивает оставшихся кандидатов под новым набором.
    ///
    /// @param phase_id идентификатор фазы-кандидата
    /// @param error    сообщение об ошибке
    bool addPhaseAndRerank(const std::string& phase_id, std::string& error);
    /// Снимает фазу из активного набора: оставшиеся фазы уточняются
    /// совместно, кандидаты оцениваются заново, список пересчитывается.
    ///
    /// @param phase_id идентификатор снимаемой фазы
    /// @param error    сообщение об ошибке
    bool removePhase(const std::string& phase_id, std::string& error);
    /// Состояние измерения для подгонки: одно и то же для пробной оценки
    /// кандидатов и для итогового уточнения.
    xrd::FitInput fitInput() const;
    /// Пороги решения при ранжировании (из состояния образца).
    xrd::RankingPolicy rankingPolicy() const;
    /// Актуально ли состояние образца (идентификатор и ревизия настроек).
    bool isCurrent(const std::string& sample_id, unsigned long long revision) const;
    /// Увеличивает ревизию настроек: состояние изменилось.
    void bumpRevision();
    /// Свойства активных фаз: ячейка, объём, определимость, вклад, доля.
    std::vector<xrd::PhaseProperties> phaseProperties() const;
    /// Читает модель фаз из JSON (контракт §4).
    static bool loadPhaseModel(const std::string& path,
                               std::vector<PhaseModel>& out, std::string& error,
                               std::vector<std::string>* warnings = nullptr);
    /// Читает базу эталонов из CSV (по одному файлу на отражение).
    static bool loadReferenceDb(const std::string& path,
                                std::vector<PhaseModel>& out, std::string& error);
    /// Читает эталонную фазу из файла CIF (структура → отражения).
    /// @param path  путь к файлу CIF
    /// @param out   прочитанная фаза
    /// @param error сообщение об ошибке
    static bool loadCifReference(const std::string& path, PhaseModel& out,
                                 std::string& error);
    /// Предварительный отбор кандидатов: совпадения линий с найденными пиками.
    static std::vector<std::size_t> preselectCandidates(
        const std::vector<PhaseModel>& phases, const Sample& sample,
        double tolerance_deg, std::size_t limit);
    /// Число совпадений линий фазы с пиками образца.
    static int countMatches(const PhaseModel& model, const Sample& sample,
                            double tolerance_deg);
    /// Пики образца с учётом ручных правок и ширин.
    std::vector<xrd::Peak> effectivePeaks() const;
    /// Задаёт FWHM выбранного пика (по индексу в effectivePeaks).
    bool setPeakFwhm(int index, double fwhm_deg, std::string& error);
    /// Кристаллическая система по имени и геометрии ячейки.
    /// Для тригональных фаз установка осей выбирается по ячейке:
    /// γ = 120° — гексагональные оси, α = β = γ ≠ 90° — ромбоэдрические.
    static xrd::CrystalSystem parseSystem(const std::string& name,
                                          const xrd::Cell& cell);
    /// Единый спектр анализа (используется и для пробной подгонки, и для
    /// итогового уточнения).
    const std::vector<xrd::SpectrumComponent>& spectrum() const { return sample.spectrum; }
    /// Пересобирает единый спектр по настройкам излучения.
    void updateSpectrum();
    /// Помечает зависимые результаты устаревшими (с причиной).
    void markStale(const std::string& reason);
    /// Эталонные линии фазы при текущем спектре.
    std::vector<PhaseLineView> phaseLines(const PhaseModel& model) const;
    /// Диагностика фазы по актуальному списку пиков образца.
    PhaseDiagnostics diagnose(const PhaseModel& model) const;
    /// Объём ячейки фазы, Å³ (по уточнённым, если есть, параметрам).
    double phaseCellVolume(const PhaseModel& model) const;
    /// Вклад фазы в профиль: доля площади кристаллических пиков, %.
    /// @param known  true, если вклад посчитан
    double phaseContribution(const std::string& phase_id, bool& known) const;
    /// Маска точек по диапазону 2θ (пустой диапазон — маска выключена).
    void setMaskRange(bool enabled, double from_deg, double to_deg);
    /// Сохраняет состояние образца в файл проекта (JSON).
    bool saveProject(const std::string& path, std::string& error) const;
    /// Загружает состояние образца из файла проекта (JSON).
    bool loadProject(const std::string& path, std::string& error);
    /// Дополняет фазы коэффициентом рассеяния из загруженной базы эталонов.
    /// Источник указывается тот, что записан в базе; если источник в базе не
    /// указан, он не выдумывается — остаётся пустым.
    int adoptRirFromDatabase(std::vector<PhaseModel>& phases) const;

    Sample sample;
    /// Настройки шумоподавления для поиска пиков.
    xrd::DenoiseOptions denoise_options_;
    /// История ручных правок: опорные точки, пики и их ширины.
    std::vector<UndoState> undo_states_;

private:
    /// Конфигурация уточнения — одна и та же для пробной и итоговой подгонки.
    xrd::RefineConfig makeRefineConfig() const;
    /// Эталонные фазы активного набора.
    std::vector<xrd::ReferencePhase> activePhases() const;
    /// Пики состояния с учётом ручных правок и ширин (статическая форма).
    static std::vector<xrd::Peak> effectivePeaksOf(const Sample& state);
    /// Пересчитывает веса точек по выбранной схеме.
    void updateWeights();
    /// Пробная оценка указанного набора кандидатов пула.
    bool rankSubset(const std::vector<std::size_t>& subset, std::string& error);
    /// Индекс ближайшего пика к линии фазы (или -1).
    static int matchPeak(const std::vector<xrd::Peak>& peaks,
                         const PhaseLineView& line);
};

/// Текстовое описание метрик с причинами недоступных величин.
std::string metricsText(const xrd::Metrics& metrics, const xrd::OptimizerInfo& opt);

/// Пишет отчёт по образцу (JSON) и сводку (CSV).
bool exportReport(const Sample& sample, const std::string& json_path,
                  const std::string& csv_path, std::string& error);

}  // namespace xrdqt
