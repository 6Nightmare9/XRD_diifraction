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
#include <filesystem>
#include <string>
#include <vector>

#include "xrd/analysis_service.hpp"
#include "xrd/background.hpp"
#include "xrd/denoise.hpp"
#include "xrd/full_curve.hpp"
#include "xrd/json.hpp"
#include "xrd/engine.hpp"
#include "group_view.hpp"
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

/// Файл проекта, которого нет на диске.
///
/// Проект открывается даже без внешних файлов: недостающие файлы
/// перечисляются поимённо (роль и путь), и ссылку на них можно восстановить
/// (Bridge::relinkMeasurement, Bridge::relinkCif). Отсутствующая структура
/// НЕ подменяется другой записью с похожим именем.
struct MissingFile {
    std::string role;      ///< measurement | cif
    std::string path;      ///< путь, указанный в проекте
    std::string phase_id;  ///< фаза, для которой нужен CIF (пусто — общий файл)
};

/// Профиль образца со всем, что вычислено по нему.
/// Состояние ручных правок, сохранённое для отмены.
struct UndoState {
    std::vector<Anchor> anchors;
    std::vector<ManualPeak> manual_peaks;
    std::vector<PeakWidth> peak_widths;
    /// Режим фона на момент снимка: отмена правки возвращает и его, иначе
    /// образец остаётся в ручном режиме с пустым набором опорных точек.
    bool background_manual = false;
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
    std::vector<double> smoothed;     ///< сглаженный сигнал детекции I_smooth
    std::vector<double> background;   ///< вычтенный фон (всегда считается от raw)
    std::vector<double> corrected;    ///< сигнал за вычетом фона (raw − фон)
    /// Настройки сглаживания, по которым построен I_smooth.
    ///
    /// Окно задаётся в градусах 2θ, а фактическое число точек показывается
    /// в панели шумоподавления; при смене файла или шага сетки число точек
    /// пересчитывается.
    xrd::SmoothSettings smooth_settings;
    /// Сегменты сигнала: непрерывные участки, не разорванные пропуском
    /// измерения и не содержащие точек вне маски.
    std::vector<xrd::CurveSegment> segments;
    /// I_fit — сумма вкладов над фоном (разложение на компоненты или
    /// сумма фазовых вкладов).
    std::vector<double> fit_curve;
    /// ΔI_raw = I_raw − (B + I_fit): согласие модели с измерением.
    std::vector<double> residual_raw;
    /// ΔI_smooth = I_smooth − I_fit: качество обработанной кривой.
    std::vector<double> residual_smooth;
    /// Параметры компонент разложения.
    std::vector<xrd::CurveComponent> components;
    /// Качество полной кривой по остатку ΔI_raw.
    xrd::CurveQuality quality;
    /// Качество обработанной кривой по остатку ΔI_smooth.
    xrd::CurveQuality quality_smooth;
    /// Режим модели: «empirical» — разложение, «phase» — фазовая модель.
    std::string curve_mode = "empirical";
    bool subtract_background = false; ///< режим «Вычесть фон»
    std::vector<xrd::Peak> peaks;     ///< найденные пики
    std::vector<Anchor> anchors;      ///< ручные опорные точки фона
    std::vector<ManualPeak> manual_peaks;   ///< ручные пики
    std::vector<PeakWidth> peak_widths;     ///< ручные значения FWHM
    std::vector<PhaseModel> active;   ///< принятые фазы
    /// Видимость фаз в легенде графика: ТОЛЬКО показ.
    ///
    /// Скрытие фазы в легенде не меняет ни расчёт, ни экспорт: суммарный
    /// профиль и остаток остаются прежними. Удаление фазы из модели, напротив,
    /// меняет расчёт.
    std::vector<char> phase_visible;
    std::vector<PhaseModel> candidates_pool;   ///< кандидаты (база эталонов)
    std::vector<std::size_t> preselected;      ///< отобранные для оценки индексы пула
    std::vector<xrd::CandidateEvaluation> candidates;   ///< оценка кандидатов
    std::vector<PhaseDiagnostics> diagnostics;   ///< диагностика по каждому кандидату
    std::vector<std::vector<xrd::UnmatchedRef>> unmatched_ref;
    std::vector<std::vector<xrd::UnmatchedObs>> unmatched_obs;
    bool has_refinement = false;
    xrd::RefineResult refinement;
    /// ЕДИНЫЙ результат профильного расчёта.
    ///
    /// График, метрики, оценка кандидатов и экспорт читают именно его:
    /// это полная сетка образца с исходным сигналом, фоном, маской,
    /// наблюдаемым сигналом, полным расчётом, суммой фазовых вкладов и
    /// остатком. Вертикальный сдвиг кривой, масштаб окна и скрытие фазы в
    /// легенде меняют только показ и не трогают эти массивы.
    xrd::ProfileComputation computation;
    /// Результат расчёта посчитан и применим к текущему состоянию.
    bool has_computation = false;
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
    /// Файлы проекта, которых нет на диске (поимённо).
    std::vector<MissingFile> missing_files;
    /// Предупреждения при загрузке проекта (например, «структура не найдена,
    /// фаза восстановлена из данных проекта»).
    std::vector<std::string> load_warnings;
    /// Наблюдаемые группы: что измерено, чем описано и почему принято
    /// именно такое решение (см. qt/src/group_view.hpp и общий контракт
    /// docs/CONTRACT_GROUPS_RU.md).
    std::vector<ObservedGroupView> groups;
    /// Группы построены по текущему состоянию образца.
    bool has_groups = false;
    // --- устаревание результатов ---
    /// Единый результат расчёта не соответствует текущему состоянию:
    /// после правки фона или пиков прежняя подгонка больше не применима, и
    /// график не должен показывать её как актуальную.
    bool computation_stale = false;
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

/// Снимок состояния образца, для которого запущена фоновая задача.
///
/// Снимок снимается в потоке окна ДО запуска фоновой задачи, а ответ
/// применяется только если к этому моменту состояние не изменилось: тот же
/// образец (sample_id) и та же ревизия настроек (revision). Иначе ответ
/// поздней задачи был бы применён к другому образцу или к устаревшим
/// настройкам.
struct TaskRequest {
    /// Идентификатор образца, для которого запущен расчёт.
    std::string sample_id;
    /// Ревизия настроек на момент запуска.
    unsigned long long revision = 0;
    /// Снимок состояния измерения (полная сетка, маска, фон, спектр, веса).
    xrd::FitInput input;
    /// Активные фазы на момент запуска.
    std::vector<PhaseModel> active;
    /// Кандидаты к оценке (для задачи ранжирования).
    std::vector<PhaseModel> candidates;
    /// Индексы кандидатов в пуле образца (для задачи ранжирования).
    std::vector<std::size_t> subset;
    /// Пороги решения при ранжировании.
    xrd::RankingPolicy policy;
    /// Конфигурация уточнения на момент запуска.
    xrd::RefineConfig config;
    /// Запрос совместной подгонки по всей кривой (фон → I_corr → I_smooth →
    /// пики → I_fit). Собирается в потоке окна, чтобы фоновая задача считала
    /// по снимку, а не по изменяемому состоянию.
    xrd::CurveRequest curve;
};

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
    /// Ширина окна сглаживания в градусах 2θ (0 — окно задано в точках).
    double smoothWindowDeg() const { return smooth_window_deg_; }
    /// Задаёт ширину окна сглаживания в градусах 2θ.
    ///
    /// Число точек окна пересчитывается по шагу сетки образца, поэтому
    /// угловой охват фильтра остаётся заданным при смене файла или шага.
    void setSmoothWindowDeg(double width_deg);
    /// Строит эмпирическое разложение полной кривой по I_smooth.
    ///
    /// Компоненты уточняются совместно по всему выбранному диапазону;
    /// результат кладётся в образец (I_fit, компоненты, качество) и
    /// используется графиком, экспортом и отчётом.
    bool computeEmpiricalCurve(std::string& error);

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
    /// Готовит снимок состояния для фонового уточнения.
    ///
    /// Снимок снимается в потоке окна; сам расчёт идёт в фоновой задаче, а
    /// ответ применяется через applyRefinement() — только если состояние
    /// образца не изменилось.
    bool prepareRefine(TaskRequest& request, std::string& error) const;
    /// Множество кандидатов, к которым применяется оценка.
    enum class RankScope {
        Preselected,  ///< отобранные пользователем (а если их нет — все)
        All,          ///< все кандидаты пула
        OnePhase,     ///< один кандидат по идентификатору фазы
    };
    /// Готовит снимок состояния для фоновой оценки кандидатов.
    bool prepareRank(TaskRequest& request, RankScope scope,
                     const std::string& phase_id, std::string& error) const;
    /// Применяет результат уточнения: только если он посчитан для текущего
    /// образца и текущей ревизии настроек.
    bool applyRefinement(const TaskRequest& request,
                         const xrd::ProfileComputation& computation,
                         std::string& error);
    /// Применяет результат оценки кандидатов: только если он посчитан для
    /// текущего образца и текущей ревизии настроек.
    bool applyRanking(const TaskRequest& request, const xrd::RankingSession& session,
                      std::string& error);
    /// Считает оценку кандидатов по снимку состояния, не меняя образец.
    ///
    /// Расчёт безопасно выполнять в фоновой задаче: состояние образца не
    /// читается и не меняется — используется только снимок.
    xrd::RankingSession computeRanking(const TaskRequest& request) const;
    /// Считает уточнение по снимку состояния, не меняя образец.
    ///
    /// Расчёт безопасно выполнять в фоновой задаче: состояние образца не
    /// читается и не меняется — используется только снимок.
    xrd::ProfileComputation computeRefinement(const TaskRequest& request) const;
    /// Приводит видимость фаз в легенде к составу активного набора.
    ///
    /// Видимость — только показ: ни расчёт, ни экспорт от неё не зависят.
    void syncPhaseVisibility();
    /// Состояние измерения для подгонки: одно и то же для пробной оценки
    /// кандидатов и для итогового уточнения.
    ///
    /// Вход строится на ПОЛНОЙ сетке образца, с маской; срез по маске делает
    /// ядро (xrd::sliceFitInput). Так вход у окна и у командной строки
    /// устроен одинаково.
    xrd::FitInput fitInput() const;
    /// Срез состояния измерения по маске — то, что идёт в пробную подгонку
    /// кандидатов.
    xrd::FitInput slicedFitInput() const;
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
    /// Пересчитывает фон и пики, сохраняя актуальность единого результата
    /// расчёта, если ничего не изменилось.
    ///
    /// Нужен там, где фон и пики пересчитываются «для того же самого»:
    /// после открытия проекта пересчёт приводит обработку к восстановленным
    /// настройкам, и прежний расчёт остаётся верным.
    bool recomputeKeepingCurve(std::string& error);
    /// Наблюдаемые группы по текущему состоянию образца.
    ///
    /// Группы собираются из результатов ядра: компонент совместной подгонки
    /// и найденных пиков. Расчёта в окне нет — числа только читаются.
    std::vector<ObservedGroupView> observedGroups() const;
    /// Пересобирает группы по текущему состоянию (после расчёта).
    void rebuildGroups();
    /// Спектральные линии отражений активных фаз: связь Kα1/Kα2.
    ///
    /// Положения линий считает ядро (xrd::dSpacing, xrd::twoThetaBragg) по
    /// спектру излучения образца.
    std::vector<SpectralLine> spectralLines() const;
    /// Готовит снимок состояния для совместной подгонки по всей кривой.
    bool prepareCurve(TaskRequest& request, std::string& error) const;
    /// Совместная подгонка по всей кривой (фон → I_corr → I_smooth → пики →
    /// I_fit). Расчёт выполняет ядро (xrd::AnalysisService::compute_curve).
    xrd::ProfileComputation computeCurve(const TaskRequest& request) const;
    /// Применяет результат совместной подгонки: только если он посчитан для
    /// текущего образца и текущей ревизии настроек.
    bool applyCurve(const TaskRequest& request,
                    const xrd::ProfileComputation& computation, std::string& error);
    /// Эталонные линии фазы при текущем спектре.
    std::vector<PhaseLineView> phaseLines(const PhaseModel& model) const;
    /// Диагностика кандидата по результату ядра (core/src/ranking.cpp).
    ///
    /// Ядро считает и совпадения, и независимые свидетельства; окно только
    /// показывает готовые числа и списки.
    PhaseDiagnostics diagnose(const xrd::CandidateEvaluation& evaluation,
                              const xrd::PhaseSuggestion& suggestion) const;
    /// Объём ячейки фазы, Å³ (по уточнённым, если есть, параметрам).
    double phaseCellVolume(const PhaseModel& model) const;
    /// Вклад фазы в профиль: доля площади кристаллических пиков, %.
    /// @param known  true, если вклад посчитан
    double phaseContribution(const std::string& phase_id, bool& known) const;
    /// Маска точек по диапазону 2θ (пустой диапазон — маска выключена).
    void setMaskRange(bool enabled, double from_deg, double to_deg);
    /// Сохраняет состояние образца в файл проекта (JSON).
    ///
    /// Запись атомарная: сначала во временный файл рядом, затем
    /// переименование. Неудачное сохранение оставляет предыдущую рабочую
    /// версию проекта доступной.
    bool saveProject(const std::string& path, std::string& error) const;
    /// Загружает состояние образца из файла проекта (JSON).
    ///
    /// Читаются проекты версии xrdtoolkit/3 и более ранние (xrdtoolkit/2):
    /// отсутствующие в старом проекте поля берутся из настроек по умолчанию.
    /// Недостающие внешние файлы перечисляются в sample.missing_files
    /// поимённо; структура при этом НЕ подменяется другой записью.
    bool loadProject(const std::string& path, std::string& error);
    /// Восстанавливает ссылку на файл измерения: измерение читается заново,
    /// а сохранённые настройки проекта применяются к нему.
    bool relinkMeasurement(const std::string& path, std::string& error);
    /// Восстанавливает ссылку на структуру (CIF) активной фазы.
    ///
    /// Фаза получает ячейку и отражения из указанного CIF; идентификатор
    /// фазы сохраняется, поэтому подмена структуры «похожим именем» не
    /// происходит.
    bool relinkCif(const std::string& phase_id, const std::string& path,
                   std::string& error);
    /// Дополняет фазы коэффициентом рассеяния из загруженной базы эталонов.
    /// Источник указывается тот, что записан в базе; если источник в базе не
    /// указан, он не выдумывается — остаётся пустым.
    int adoptRirFromDatabase(std::vector<PhaseModel>& phases) const;

    Sample sample;
    /// Настройки шумоподавления для поиска пиков.
    xrd::DenoiseOptions denoise_options_;
    /// Ширина окна сглаживания в градусах 2θ (0 — окно задано в точках).
    double smooth_window_deg_ = 0.0;
    /// История ручных правок: опорные точки, пики и их ширины.
    std::vector<UndoState> undo_states_;
    /// Путь загруженного проекта и его содержимое: по ним ссылка на
    /// отсутствующий файл восстанавливается без повторного открытия проекта.
    std::string project_path_;
    xrd::Json project_root_;

private:
    /// Восстанавливает единый результат расчёта из блока profile проекта.
    ///
    /// Массивы читаются как есть: без этого открытый проект не показывал бы
    /// расчётную кривую и остаток, и экспорт отличался бы от сохранённого.
    bool restoreComputation(const xrd::Json& profile);
    /// Применяет состояние проекта к уже загруженному образцу.
    ///
    /// Отдельно от чтения файла проекта: так же восстанавливается ссылка на
    /// отсутствующий файл измерения — состояние применяется повторно.
    bool applyProjectState(const xrd::Json& root,
                           const std::filesystem::path& project_dir,
                           std::string& error);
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
};

/// Текстовое описание метрик с причинами недоступных величин.
std::string metricsText(const xrd::Metrics& metrics, const xrd::OptimizerInfo& opt);

/// Пишет отчёт по образцу (JSON) и сводку (CSV).
bool exportReport(const Sample& sample, const std::string& json_path,
                  const std::string& csv_path, std::string& error);

}  // namespace xrdqt
