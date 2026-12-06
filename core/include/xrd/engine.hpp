#pragma once

// ---------------------------------------------------------------------------
// Вычислительное ядро полнопрофильного уточнения XRD (порядок Python-эталона
// xrdtoolkit/refine.py на C++17, стандартная библиотека, без внешних
// зависимостей).
//
// Модель профиля (как в эталоне):
//     y_calc(2θ) = background(2θ) + Σ_фаз Σ_отражений I_k · P(2θ; 2θ_k, FWHM_k, η)
//
// * P — псевдо-Войг, нормированный на единичную площадь по оси 2θ (градусы);
// * I_k — интегральная интенсивность (площадь) отражения;
// * Le Bail — площади итеративно перераспределяются (см. _le_bail_intensities
//   эталона): в числителе наблюдаемое за вычетом фона, в знаменателе —
//   расчётный вклад отражений;
// * Pawley — площади групп перекрытия являются параметрами взвешенного МНК.
//
// Оптимизатор — собственный Левенберг–Марквард с ограничениями (bounds) и
// якобианом конечных разностей; плотные нормальные уравнения решаются
// методом LDLᵀ с частичным выбором ведущего элемента.
// ---------------------------------------------------------------------------

#include <string>
#include <utility>
#include <vector>

#include "xrd/metrics.hpp"
#include "xrd/peaks.hpp"
#include "xrd/spectrum.hpp"

namespace xrd {

/// Индексы Миллера.
struct Hkl {
    int h = 0, k = 0, l = 0;
};

/// Параметры ячейки (Å и градусы).
struct Cell {
    double a = 0, b = 0, c = 0;
    double alpha = 90, beta = 90, gamma = 90;
};

/// Кристаллическая система.
enum class CrystalSystem {
    Triclinic, Monoclinic, Orthorhombic, Tetragonal, Hexagonal, Rhombohedral, Cubic
};

/// Компонент спектра излучения (например, дублет Cu Kα1 / Kα2) описана в
/// xrd/spectrum.hpp — общий тип ядра: и профиль, и движок уточнения пользуются
/// одной структурой. Для одного hkl все компоненты считаются из общего d_hkl;
/// площадь отражения одна суммарная и распределяется между компонентами
/// пропорционально нормированным intensity_ratio.

/// Описание уточнения одного параметра решётки фазы.
///
/// Берётся из модели фазы (поле «cell_refine»): какие параметры решётки
/// уточняются и в каких границах. Если для фазы спецификации нет, решение
/// об уточнении принимает общий переключатель RefineConfig::refine_cell
/// (так работает штатный переключатель в окне и ключ --refine-cell в CLI).
struct CellRefineSpec {
    std::string name;         ///< a | b | c | alpha | beta | gamma
    bool refine = true;       ///< уточнять ли этот параметр
    double lower = 0.0;       ///< абсолютная нижняя граница (0 — не задана)
    double upper = 0.0;       ///< абсолютная верхняя граница (0 — не задана)
    bool has_bounds = false;  ///< заданы ли абсолютные границы
};

/// Эталонная (опорная) фаза: параметры ячейки, список отражений hkl и
/// (необязательно) эталонные интенсивности.
struct ReferencePhase {
    std::string phase_id, name, source;
    CrystalSystem system = CrystalSystem::Cubic;
    Cell cell;
    std::vector<Hkl> hkl;
    std::vector<double> reference_intensities;
    double rir = 0.0;
    bool has_rir = false;
    std::string rir_source;   ///< источник коэффициента рассеяния («structure», «powcod»)
    std::string rir_reason;   ///< причина, если коэффициент недоступен
    /// Спецификация уточнения параметров решётки фазы (из модели, поле
    /// «cell_refine»). Пусто — уточнение ячейки решает общий переключатель
    /// RefineConfig::refine_cell.
    std::vector<CellRefineSpec> cell_refine;
    // --- расширения контракта: индивидуальные параметры ширины фазы ---
    double size_nm = 0.0;      ///< индивидуальный размер кристаллитов фазы (нм)
    double strain = 0.0;       ///< индивидуальная деформация фазы
    bool has_individual_width = false;  ///< индивидуальные значения ширины заданы
    double cell_min = 0.0;     ///< абсолютная нижняя граница параметра ячейки «a» (0 — нет)
    double cell_max = 0.0;     ///< абсолютная верхняя граница параметра ячейки «a» (0 — нет)
};

/// Конфигурация уточнения.
struct RefineConfig {
    std::string method = "le_bail";              ///< le_bail | pawley
    std::string width_model = "constant_fwhm";    ///< constant_fwhm | williamson_hall
    std::string profile_model = "pseudo_voigt";   ///< pseudo_voigt | thompson_cox_hastings
    std::string background_mode = "subtracted";   ///< subtracted | model | residual
    int residual_degree = 1;                      ///< степень остаточного полинома (Лежандр)
    std::string weights_scheme = "unit";          ///< unit | poisson_from_sigma | poisson_from_counts
    bool refine_zero_shift = false;
    double zero_shift = 0.0, zero_min = -0.3, zero_max = 0.3;
    bool refine_cell = false;
    double cell_rel_bounds = 0.05;                ///< относительные границы ячейки
    bool refine_fwhm = true;
    double fwhm_deg = 0.15, fwhm_min = 0.02, fwhm_max = 0.8;
    double mixing = 0.5;
    bool refine_mixing = false;
    double overlap_tolerance_deg = 0.15;
    int inner_iterations = 8;                     ///< внутренние итерации Le Bail
    int max_iterations = 200;
    double xtol = 1e-8, ftol = 1e-8, gtol = 1e-8;
    double output_threshold = 0.2;

    // --- расширения контракта (необязательные; значения по умолчанию
    //     сохраняют поведение базового контракта) ---
    bool enforce_bounds = true;        ///< применять границы параметров в оптимизаторе
    bool counts = false;               ///< данные помечены как счётчики (схема весов 1/λ)
    double size_nm = 60.0;             ///< начальный размер кристаллитов (Уильямсон–Холл)
    double strain = 0.0;               ///< начальная деформация (Уильямсон–Холл)
    bool refine_size = false;
    bool refine_strain = false;
    double size_min = 2.0, size_max = 2000.0;
    double strain_min = 0.0, strain_max = 0.01;
    double wh_K = 0.9;                 ///< постоянная Шеррера
    std::string instrument_model = "none";   ///< none | constant | caglioti
    double instrument_fwhm_deg = 0.0;
    bool refine_background = true;              ///< уточнять коэффициенты остаточного фона
    std::vector<double> background_coefficients; ///< начальные коэффициенты остаточного фона (Лежандр)
};

/// Машинное имя схемы весов, заданных явно (input.weights).
///
/// Явные веса — высший приоритет в общем пути разрешения весов. Если они не
/// совпадают ни с 1/σᵢ², ни с 1/Var(Iᵢ), статистические величины (χ², GOF,
/// Rexp) недоступны: модель неопределённостей для них не подтверждена.
inline constexpr const char* kWeightsExplicit = "explicit";

/// Разрешённая схема весов: значения весов и машинное имя схемы.
///
/// Это общий путь разрешения весов для всех расчётов ядра: Rwp фоновой
/// модели, Rwp активной модели и Rwp совместной модели (пробная подгонка
/// кандидата) должны считаться в одной шкале, иначе улучшение Rwp не имеет
/// смысла.
///
/// ПРИОРИТЕТ ИСТОЧНИКОВ (единый для движка и для ранжирования):
///   1) ЯВНЫЕ веса (input.weights / weights) — если заданы и корректны
///      (все значения конечны и строго положительны);
///   2) σ → 1/σᵢ² (столбец неопределённостей есть и он корректен);
///   3) пуассоновская модель счётчиков → 1/Var(Iᵢ);
///   4) равные веса (wᵢ = 1).
///
/// Явные веса имеют приоритет над σ: если состояние измерения задаёт веса
/// явно, это решение пользователя, и молча подменять его моделью
/// неопределённостей нельзя. Если при этом явные веса совпадают с 1/σᵢ²,
/// схема остаётся poisson_from_sigma — статистические величины сохраняются.
struct ResolvedWeights {
    /// Значения весов по точкам (длина = число точек).
    std::vector<double> values;
    /// Машинное имя схемы (unit | poisson_from_sigma | poisson_from_counts |
    /// explicit).
    std::string scheme = kWeightsUnit;
    /// Откуда взяты веса: "weights" | "sigma" | "counts" | "unit".
    std::string source;
    /// Дисперсия модели счётчиков по точкам (заполняется только для схемы
    /// poisson_from_counts) — из неё движок строит модель неопределённостей
    /// для статистических метрик.
    std::vector<double> counts_variance;
    /// Пояснение для отчёта: почему выбрана именно эта схема.
    std::string note;
};

/// Разрешает веса точек по общему правилу (приоритет — в ResolvedWeights).
///
/// @param y                наблюдаемые интенсивности (для модели счётчиков)
/// @param explicit_weights явные веса (nullptr — не заданы)
/// @param sigma            неопределённости (nullptr — столбца σ нет)
/// @param weights_source   сигнал, по которому определяется статистика счёта
/// @param background_offset фон, вычтенный на предобработке
/// @param cfg              конфигурация уточнения
/// @param noise_gain       во сколько раз сглаживание подавило шум (≤ 1)
ResolvedWeights resolveWeights(const std::vector<double>& y,
                                const std::vector<double>* explicit_weights = nullptr,
                                const std::vector<double>* sigma = nullptr,
                                const std::vector<double>* weights_source = nullptr,
                                const std::vector<double>* background_offset = nullptr,
                                const RefineConfig& cfg = RefineConfig(),
                                double noise_gain = 1.0);

/// Независимые параметры ячейки для кристаллической системы.
///
/// Тот же список, что использует движок уточнения: для гексагональной
/// системы это «a» и «c», для кубической — «a», для тригональной (в
/// ромбоэдрической установке) — «a» и «alpha».
std::vector<std::string> cellParameterNames(CrystalSystem system);

/// Ограничения симметрии кристаллической системы (человекочитаемый вид).
///
/// Это единственный источник формулировок о запрещённых параметрах: его
/// используют и отчёт по уточнению, и карточка фазы в окне.
std::vector<std::string> cellSymmetryConstraints(CrystalSystem system);

/// Ячейка, приведённая к виду, который требует система (b = a для
/// тетрагональной и гексагональной, a = b = c и углы 90° для кубической,
/// γ = 120° для гексагональной и т. п.).
///
/// Метрический тензор и так не использует зависимые компоненты, поэтому
/// приведение не меняет межплоскостные расстояния — оно нужно, чтобы
/// показанная в отчёте ячейка была согласована с системой.
Cell cellWithSymmetry(CrystalSystem system, const Cell& cell);

/// Отражение (одна линия в расчётном профиле).
/// Для многокомпонентного спектра на одно hkl приходятся две записи
/// (Kα1 и Kα2) с общим reflection_id и общей суммарной площадью.
struct Reflection {
    std::string phase_id;
    Hkl hkl;
    double d_A = 0, two_theta_deg = 0, two_theta_no_shift_deg = 0, fwhm_deg = 0;
    double intensity = 0, relative_intensity = 0;
    int multiplicity = 1;
    int overlap_group = 0, overlap_size = 1;
    int lo = 0, hi = 0;
    bool below_output_threshold = false;
    std::string group_id;      ///< идентификатор группы перекрытия ("g1", "g2", …)
    std::string reflection_id; ///< идентификатор отражения hkl (общий для компонентов спектра)
};

/// Профильные R-факторы и статистические метрики.
///
/// Определения метрик живут в xrd/metrics.hpp: команда metrics и
/// полнопрофильное уточнение считают их одной и той же функцией
/// computeMetricsCore(), поэтому определения метрик в отчётах не могут
/// разойтись.
struct Metrics : public QualityMetrics {
    // Собственных полей нет: все метрики считаются общей реализацией.
};

/// Сведения об оптимизаторе.
struct OptimizerInfo {
    std::string status, stop_reason, message;
    int n_iterations = 0, n_function_evals = 0;
    std::vector<std::string> parameters_at_bounds;
    // --- расширения контракта ---
    /// Локализованная подпись условия остановки. Подпись не заменяет
    /// исходное сообщение движка: в отчёте показываются оба.
    std::string stop_reason_label;
    /// Совпадает ли подпись с исходным сообщением движка.
    bool label_matches_message = true;
    /// Описание расхождения подписи и исходного сообщения (пусто, если его нет).
    std::string label_discrepancy;
    /// Фактическое условие остановки: что измерялось и с каким порогом.
    std::string stop_criterion;
    double stop_value = 0.0;      ///< измеренная величина условия остановки
    double stop_threshold = 0.0;  ///< порог, с которым она сравнивалась
    double xtol = 0.0, ftol = 0.0, gtol = 0.0;  ///< пороги оптимизатора
};

/// Итог по одному параметру решётки фазы.
///
/// Показывает, что произошло с параметром в конкретном прогоне уточнения:
/// начальное значение (из CIF или ручного ввода), конечное значение и
/// фактический статус — refined (уточнялся), fixed (зафиксирован) или
/// unstable (уточнялся, но данные не позволяют определить его устойчиво).
/// Происхождение параметра разобрано по отдельным полям (иначе один
/// статус «fixed» смешивал три разные причины фиксации):
///   * unit — единица измерения значения («Å» или «°»);
///   * initial_source — откуда взято начальное значение: «cif» (файл CIF),
///     «model» (модель фазы в JSON), «symmetry» (значение задано соотношением
///     симметрии);
///   * refined — уточнялся ли параметр независимо в этом прогоне;
///   * linked_to — с каким параметром он связан симметрией («b» → «a»);
///   * fix_cause — причина фиксации: «symmetry» (задан симметрией),
///     «user» (уточнение ячейки выключено), «phase_spec» (зафиксирован
///     спецификацией фазы в модели); для уточнённых параметров — пусто.
struct CellParameterResult {
    std::string name;          ///< a | b | c | alpha | beta | gamma
    double initial = 0.0;      ///< начальное значение параметра
    double final_value = 0.0;  ///< конечное значение параметра
    std::string status;        ///< refined | fixed | unstable
    std::string reason;        ///< причина (для fixed и unstable)
    double lower = 0.0;        ///< нижняя граница оптимизатора
    double upper = 0.0;        ///< верхняя граница оптимизатора
    bool independent = false;  ///< независимый параметр системы (иначе запрещён симметрией)
    // --- происхождение параметра (разделено намеренно) --------------------
    /// Единица измерения значения: «Å» для a, b, c; «°» для углов.
    std::string unit;
    /// Источник начального значения: «cif» | «model» | «symmetry».
    std::string initial_source;
    /// Причина фиксации: «symmetry» | «user» | «phase_spec» (пусто, если
    /// параметр уточнялся).
    std::string fix_cause;
    /// Имя параметра, с которым этот параметр связан симметрией
    /// (например, «b» связан с «a»); пусто, если связи нет.
    std::string linked_to;
    /// Уточнялся ли параметр независимо в этом прогоне.
    bool refined = false;
};

/// Единица измерения параметра ячейки: «Å» или «°».
std::string cellParameterUnit(const std::string& name);

/// Имя параметра, с которым данный параметр связан симметрией («b» → «a» у
/// гексагональной и тетрагональной системы, «c» → «a» у кубической и
/// ромбоэдрической). Пустая строка — связи нет (например, γ = 120° задано
/// самим определением гексагональной системы).
std::string cellSymmetryLink(CrystalSystem system, const std::string& name);

/// Человекочитаемая подпись причины фиксации параметра.
std::string cellFixCauseLabel(const std::string& cause);

/// Человекочитаемая подпись источника начального значения параметра.
std::string cellSourceLabel(const std::string& source);

/// Итог уточнения по одной фазе.
struct PhaseFit {
    std::string phase_id;
    Cell cell;
    std::string cell_status = "refined";
    double fwhm_deg = 0, mixing = 0, size_nm = 0, strain = 0;
    int n_refined_lines = 0;
    // --- сводка по статусам параметров решётки (каждый параметр — ровно в
    //     одной из четырёх групп; группы не пересекаются) ---
    /// Уточнялись независимо в этом прогоне.
    std::vector<std::string> refined_parameters;
    /// Зафиксированы симметрией (заданы соотношением симметрии).
    std::vector<std::string> symmetry_fixed_parameters;
    /// Зафиксированы пользователем: уточнение ячейки выключено.
    std::vector<std::string> user_fixed_parameters;
    /// Зафиксированы спецификацией фазы в модели.
    std::vector<std::string> phase_spec_fixed_parameters;
    /// Число отражений фазы в модели (не число уточняемых параметров).
    int n_reflections = 0;
    /// Число параметров решётки фазы, которые уточнялись в прогоне.
    int n_refined_parameters = 0;
    /// Подробности по каждому параметру решётки (все шесть, включая
    /// запрещённые симметрией).
    std::vector<CellParameterResult> cell_parameters;
    // --- расширения контракта ---
    /// Масштабный коэффициент фазы S (Хилл–Хоуард): подгонка рассчитанных
    /// интегральных площадей к эталонным интенсивностям фазы.
    double scale_factor = 0;
    bool has_scale_factor = false;
};

/// Полный результат уточнения.
struct RefineResult {
    std::vector<double> x, observed, calculated, background, residual;
    std::vector<Reflection> reflections;
    std::vector<PhaseFit> phases;
    Metrics metrics;
    OptimizerInfo optimizer;
    int n_observations = 0, n_independent_parameters = 0;
    std::vector<std::pair<double, double>> history;  ///< (целевая функция, Rwp) по итерациям
    // --- расширения контракта ---
    /// Имена и значения всех параметров (полный вектор, не только уточнённые).
    std::vector<std::pair<std::string, double>> parameters;
    /// Фактическая схема весов уточнения (машинное имя), её подпись и
    /// расхождение с запрошенной схемой (если оно есть).
    std::string weights_scheme;
    std::string weights_scheme_label;
    std::string weights_scheme_note;
    // --- согласованность остатка и метрик (этап 4) ---
    /// Описание шкалы, в которой посчитаны Rp и Rwp.
    std::string r_factor_scale;
    /// Описание набора точек, по которому посчитаны остаток и метрики.
    std::string point_set_note;
    /// Входит ли фон в Iрасч (модель «фон в модели» — фон прибавляется к
    /// модели; режим «фон вычтен» — фон вынесен из обеих сторон остатка).
    bool background_in_calculated = false;
    /// Пояснение к тому, как фон участвует в расчёте (для отчёта).
    std::string background_note;
    /// Фон, вычтенный на этапе предобработки: по нему наблюдаемый профиль и
    /// модель возвращаются к шкале R-факторов (Iнабл = Iсигнал + Δфона).
    std::vector<double> background_offset;
};

/// Эталонная линия фазы, совпавшая с пиком образца.
struct MatchedRef {
    Hkl hkl;
    double two_theta_deg = 0;             ///< расчётное положение линии, ° 2θ
    double observed_two_theta_deg = 0;    ///< положение наблюдаемого пика, ° 2θ
    double deviation_deg = 0;             ///< |наблюдаемое − расчётное|, °
    double intensity = 0;                 ///< относительная интенсивность эталона
    // --- принадлежность сопоставления (для разбора перекрытий) ---
    /// Фаза-владелец отражения.
    std::string phase_id;
    /// Идентификатор отражения hkl; общий для компонентов спектра Kα1/Kα2
    /// одного hkl (группировка компонентов сохраняется).
    std::string reflection_id;
    /// Группа перекрытия в модели («g1», «g2», …).
    std::string group_id;
    /// Индекс наблюдаемого пика в данном измерении (идентификатор пика,
    /// по которому ведётся дедупликация). −1 — сопоставления нет.
    int observed_peak_index = -1;
    /// Пик объяснён ТОЛЬКО кандидатом: независимое свидетельство в его пользу.
    bool exclusive = false;
    /// Пик объясняется также активной фазой (перекрытие линий).
    bool overlap = false;
    /// Пик в совместной модели объясняется СДВИНУВШЕЙСЯ активной фазой:
    /// совпадение появилось после уточнения, но независимым свидетельством
    /// это не является.
    bool redistributed = false;
};

/// Оценка кандидата при пробной подгонке.
struct CandidateEvaluation {
    std::string phase_id, decision, decision_reason, status, exclusion_reason;
    double rwp_before = 0, rwp_after = 0, delta_rwp = 0, delta_rwp_percent_points = 0;
    /// Число РАЗНЫХ экспериментальных пиков, впервые объяснённых кандидатом
    /// относительно активной модели. Это и есть число независимых
    /// свидетельств, по которому принимается решение.
    int n_newly_explained = 0;
    /// Число совпавших ТЕОРЕТИЧЕСКИХ отражений (запись на hkl и компонент
    /// спектра). Два hkl, попавшие в один пик, дают здесь 2.
    int n_matched_reflections = 0;
    /// Число РАЗНЫХ экспериментальных пиков, с которыми сопоставлены
    /// отражения кандидата.
    int n_matched_peaks = 0;
    /// Число совпавших отражений (историческое имя n_matched) — равно
    /// n_matched_reflections.
    int n_matched = 0;
    /// Число независимых свидетельств (историческое имя n_exclusive) —
    /// равно n_newly_explained: решение принимается по этому числу.
    int n_exclusive = 0;
    double rwp_base = 0;   ///< Rwp базовой модели «только фон» (расширение контракта)
    // --- карточка кандидата (этап 6) ---
    /// Название фазы.
    std::string name;
    /// Источник структуры фазы (путь к CIF или иной источник).
    std::string source;
    /// Ожидаемые линии эталона в измеренном диапазоне 2θ (все линии).
    int n_expected_lines = 0;
    /// Из них — выше порога интенсивности (порог задаёт конфигурация
    /// уточнения output_threshold).
    int n_expected_strong_lines = 0;
    /// Сильные линии эталона без наблюдаемого пика.
    int n_unmatched_ref = 0;
    /// Наблюдаемые пики, не объяснённые ни активной смесью, ни кандидатом.
    int n_unmatched_obs = 0;
    /// Совпавшие линии эталона: положение, отклонение, интенсивность.
    std::vector<MatchedRef> matched_ref;
    /// Идентификаторы кандидатов, неразличимых по улучшению Rwp
    /// (пусто — кандидат различим).
    std::string ambiguous_with;
};

/// Эталонная линия, не имеющая наблюдаемого соответствия.
struct UnmatchedRef {
    Hkl hkl;
    double two_theta_deg = 0, intensity = 0;
    /// Расстояние до ближайшего наблюдаемого пика, ° (отрицательное —
    /// рядом пиков нет).
    double deviation_deg = -1.0;
};

/// Наблюдаемый пик, не объяснённый ни активной смесью, ни кандидатом.
struct UnmatchedObs {
    double two_theta_deg = 0, intensity = 0;
};

/// Полнопрофильное уточнение.
///
/// @param x, y            углы 2θ (°) и наблюдаемые интенсивности
/// @param phases          эталонные фазы
/// @param spectrum        компоненты спектра излучения
/// @param cfg             конфигурация уточнения
/// @param sigma           стандартные неопределённости интенсивностей (необязательно)
/// @param background      фиксированный фон, входящий в модель (необязательно)
/// @param background_offset фон, вычтенный на этапе предобработки (для шкалы R-факторов)
/// @param weights_source  сигнал, по которому определяется статистика счёта
/// @param noise_gain      во сколько раз сглаживание подавило шум (≤ 1)
/// @param weights         явно разрешённые веса (nullptr — веса выбираются
///                        движком по общему правилу resolveWeights). Задаются
///                        тем же набором, что и у фоновой и совместной моделей,
///                        поэтому все Rwp считаются в одной шкале.
RefineResult refinePattern(const std::vector<double>& x,
                            const std::vector<double>& y,
                            const std::vector<ReferencePhase>& phases,
                            const std::vector<SpectrumComponent>& spectrum,
                            const RefineConfig& cfg,
                            const std::vector<double>* sigma = nullptr,
                            const std::vector<double>* background = nullptr,
                            const std::vector<double>* background_offset = nullptr,
                            const std::vector<double>* weights_source = nullptr,
                            double noise_gain = 1.0,
                            const ResolvedWeights* weights = nullptr);

/// Ранжирование кандидатов по пробной подгонке.
///
/// Для каждого кандидата выполняется совместная подгонка «активные фазы +
/// кандидат» при одинаковых маске, диапазоне 2θ, модели фона, спектре и
/// схеме весов; результаты сортируются по улучшению Rwp (по убыванию).
///
/// @param min_delta_rwp_percent_points минимальное улучшение Rwp (процентные пункты)
/// @param min_exclusive_matches        минимальное число независимых
///                                      свидетельств (разных новых пиков)
/// @param unmatched_ref                (необязательно) сильные эталонные линии без наблюдаемого соответствия
/// @param unmatched_obs                (необязательно) наблюдаемые пики без объяснения
/// Параметры пробной подгонки, общие для всех кандидатов.
///
/// Структура живёт в engine.hpp рядом с остальными общими типами ядра,
/// чтобы и публичный вызов xrd::rankCandidates, и окно передавали подгонке
/// одно и то же состояние измерения: один фон, одни веса, один спектр.
struct TrialOptions {
    /// Фон, входящий в модель (nullptr — нулевой фон).
    const std::vector<double>* background = nullptr;
    /// Фон, вычтенный на предобработке (для шкалы R-факторов).
    const std::vector<double>* background_offset = nullptr;
    /// Наблюдаемые пики образца (nullptr — пики ищутся по сигналу).
    const std::vector<Peak>* observed_peaks = nullptr;
    /// Веса точек (nullptr — веса считаются по схеме уточнения).
    const std::vector<double>* weights = nullptr;
};

std::vector<CandidateEvaluation> rankCandidates(const std::vector<double>& x,
                                                 const std::vector<double>& y,
                                                 const std::vector<ReferencePhase>& active,
                                                 const std::vector<ReferencePhase>& candidates,
                                                 const std::vector<SpectrumComponent>& spectrum,
                                                 const RefineConfig& cfg,
                                                 const std::vector<double>* sigma = nullptr,
                                                 double min_delta_rwp_percent_points = 1.0,
                                                 int min_exclusive_matches = 2,
                                                 std::vector<std::vector<UnmatchedRef>>* unmatched_ref = nullptr,
                                                 std::vector<std::vector<UnmatchedObs>>* unmatched_obs = nullptr,
                                                 const TrialOptions& options = TrialOptions(),
                                                 double ambiguity_delta_rwp_percent_points = 0.25);

/// Межплоскостное расстояние d(hkl) в Å.
double dSpacing(CrystalSystem sys, const Cell& cell, const Hkl& hkl);

/// Угол Брэгга 2θ (°) по закону Брэгга. Возвращает false, если отражение
/// не наблюдаемо (sinθ ≥ 1).
bool twoThetaBragg(double d, double lambda, double& two_theta_deg);

// --- вспомогательные функции (реализованы как удобно) -----------------------

/// Псевдо-Войг, нормированный на единичную площадь по оси 2θ (градусы).
double pseudoVoigt(double x, double center, double fwhm, double mixing);

/// Профиль Томпсона–Кокса–Хастингса (нормирован на единичную площадь).
std::vector<double> thompsonCoxHastingsProfile(const std::vector<double>& grid,
                                                double center, double fwhm, double mixing);

/// FWHM (2θ,°) по модели Уильямсона–Холла (квадратичное суммирование).
double williamsonHallFwhm(double two_theta_deg, double size_nm, double strain,
                          double wavelength_A, double K = 0.9,
                          double instrument_fwhm_deg = 0.0,
                          const std::string& instrument_model = "none");

/// Кратность отражения в кубической ячейке (1 для прочих систем).
int multiplicity(const Hkl& hkl, CrystalSystem system);

/// Имя кристаллической системы (как в эталоне).
std::string crystalSystemName(CrystalSystem system);

/// Межплоскостное расстояние по параметрам ячейки, приведённым к полному виду.
double cellVolume(CrystalSystem system, const Cell& cell);

}  // namespace xrd
