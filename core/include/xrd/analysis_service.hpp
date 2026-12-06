#pragma once

// ---------------------------------------------------------------------------
// Публичный вход прикладных операций xrdtoolkit 2.0.
//
// xrd::AnalysisService — единственная точка входа прикладного слоя: командная
// строка (core/src/cli.cpp) и нативное окно (qt/src) обращаются к ядру через
// неё, а не к его внутренним функциям.
//
// Сервис ничего не считает сам: это координация. Импорт идёт через
// xrd::readProfileFile, фон и пики — через xrd::background/xrd::peaks,
// уточнение и оценка кандидатов — через xrd::refinePattern и
// xrd::rankCandidates, количественный анализ — через xrd::quantifyPhases.
// Вторая копия научных формул в прикладном слое не заводится.
//
// Ошибки данных не бросаются наружу: каждая операция возвращает результат с
// признаком ok() и полем error с конкретной причиной.
//
// Пример:
//
//   xrd::AnalysisService service;
//   const xrd::Measurement measurement =
//       service.import_measurement("образец.mdi");
//   if (!measurement.ok()) return;
//   const xrd::PreparedProfile prepared = service.prepare_profile(
//       measurement, options, edits);
//   const xrd::FitInput input = prepared.make_fit_input("образец", path);
//   const xrd::RefinementResult result = service.refine(input, phases, refine_options);
// ---------------------------------------------------------------------------

#include <filesystem>
#include <vector>

#include "xrd/analysis_types.hpp"

namespace xrd {

// --- Полная кривая -----------------------------------------------------------

/// Режим модели полной кривой.
///
/// Режим указывается явно, потому что хороший профильный фит сам по себе не
/// устанавливает фазовый состав: разложение на компоненты даёт описание
/// кривой, а фазовая модель — объяснение её составом.
enum class CurveMode {
    Empirical,  ///< эмпирическое разложение на компоненты
    Phase,      ///< фазовая модель (полнопрофильное уточнение)
};

/// Запрос расчёта полной кривой.
///
/// Вход содержит исходное измерение (I_raw); фон, сглаживание, пики и
/// подгонка выполняются в указанном порядке.
struct CurveRequest {
    std::string sample_id;
    std::string profile_id;
    std::string source_path;
    unsigned long long settings_revision = 0;

    /// Угловая сетка, ° 2θ.
    std::vector<double> x;
    /// Измеренные интенсивности I_raw.
    std::vector<double> raw;
    /// Фон B; пусто — фон считается по background_config и опорным точкам.
    std::vector<double> background;
    /// Конфигурация автоматического фона (если фон не задан явно).
    BackgroundConfig background_config;
    /// Опорные точки ручного фона.
    std::vector<BackgroundAnchor> background_anchors;
    /// Маска точек (пусто — все точки входят).
    std::vector<char> mask;
    /// Неопределённости интенсивностей (пусто — столбца σ нет).
    std::vector<double> sigma;
    bool has_sigma = false;
    /// Схема весов (машинное имя).
    std::string weights_scheme = kWeightsUnit;

    /// Настройки сглаживания I_smooth.
    SmoothSettings smooth;
    /// Настройки поиска пиков по I_smooth.
    PeakConfig peaks;
    /// Параметры совместной подгонки компонент.
    CurveFitOptions fit;
    /// Пороги разбора перекрывающихся профилей: детекция наблюдаемых групп
    /// и правило принятия расширенной модели.
    GroupModelOptions groups;
    /// Спектральная пара Kα1/Kα2 внутри групп: одно отражение с общим
    /// reflection_id и отношением интенсивностей.
    bool spectral_pair = false;
    /// Выполнять разбор перекрывающихся профилей: наблюдаемые группы и
    /// выбор модели для каждой группы.
    bool analyze_groups = true;
    /// Начальные оценки компонент (пусто — берутся из найденных пиков).
    std::vector<Peak> initial_peaks;
    /// Длина волны для расчёта d по Бреггу (0 — d не считается).
    double wavelength_A = 0.0;
    /// Спектр излучения анализа (режим «phase»).
    std::vector<SpectrumComponent> spectrum;

    /// Режим модели.
    CurveMode mode = CurveMode::Empirical;
    /// Активные фазы (режим «phase»).
    std::vector<PhaseModel> phases;
    /// Параметры уточнения (режим «phase»).
    RefinementOptions refinement;
};

/// Прикладные операции над дифрактограммой.
class AnalysisService final {
public:
    /// Импортирует измерение из файла (.mdi или текстовый формат).
    ///
    /// @param input путь к файлу измерения
    /// @return измерение; при ошибке чтения profile пуст, а error содержит причину
    [[nodiscard]] Measurement import_measurement(const std::filesystem::path& input) const;

    /// Готовит профиль к анализу: считает фон, сглаживает сигнал детекции,
    /// находит пики, применяет ручные правки и строит маску точек.
    ///
    /// @param measurement измерение (результат import_measurement)
    /// @param options    параметры фона, пиков, спектра и маски
    /// @param edits      ручные правки пользователя
    /// @return подготовленный профиль; при ошибке error содержит причину
    [[nodiscard]] PreparedProfile prepare_profile(const Measurement& measurement,
                                                   const PreparationOptions& options,
                                                   const ManualEdits& edits) const;

    /// Считает теоретический порошковый паттерн.
    ///
    /// Пока модуль теории (core/src/theory.cpp) не реализован, возвращает
    /// результат с признаком implemented = false и причиной.
    ///
    /// @param request запрос теоретического расчёта
    /// @return теоретический результат
    [[nodiscard]] TheoryResult calculate_theory(const TheoryRequest& request) const;

    /// Считает ЕДИН результат профильного расчёта.
    ///
    /// Это единственная точка, где собираются фон, маска, наблюдаемый сигнал,
    /// фазовые вклады, полный расчёт, остаток и метрики. И окно, и командная
    /// строка берут числа отсюда, поэтому график, метрики, оценка кандидатов и
    /// экспорт показывают одно и то же.
    ///
    /// @param input         вход подгонки (полная сетка, маска, фон, спектр, веса)
    /// @param active_phases активные фазы
    /// @param options       параметры уточнения
    /// @return результат расчёта; при ошибке error содержит причину
    [[nodiscard]] ProfileComputation compute_profile(
        const FitInput& input,
        const std::vector<PhaseModel>& active_phases,
        const RefinementOptions& options) const;

    /// Считает ЕДИН результат расчёта полной кривой.
    ///
    /// Порядок обработки общий для окна и командной строки:
    ///
    ///   фон → I_corr = I_raw − B → I_smooth = Smooth(I_corr) (по сегментам)
    ///   → пики по I_smooth → I_fit (сумма вкладов над фоном).
    ///
    /// В режиме «empirical» I_fit — сумма совместно уточнённых компонент;
    /// в режиме «phase» — сумма фазовых вкладов уточнения. Остатки
    /// ΔI_smooth и ΔI_raw считаются на одной сетке и одной маске.
    ///
    /// @param request запрос расчёта полной кривой
    /// @return результат расчёта; при ошибке error содержит причину
    [[nodiscard]] ProfileComputation compute_curve(const CurveRequest& request) const;

    /// Выполняет полнопрофильное уточнение по активным фазам.
    ///
    /// @param input         вход подгонки (профиль, сетка, маска, фон, спектр, веса)
    /// @param active_phases активные фазы
    /// @param options       параметры уточнения
    /// @return результат уточнения; при ошибке error содержит причину
    [[nodiscard]] RefinementResult refine(const FitInput& input,
                                           const std::vector<PhaseModel>& active_phases,
                                           const RefinementOptions& options) const;

    /// Оценивает кандидатов по пробной подгонке.
    ///
    /// Использует тот же вход и тот же механизм подгонки, что и refine():
    /// маска, фон, спектр и схема весов — одни и те же, поэтому Rwp
    /// кандидатов измеряется в той же шкале, что и Rwp уточнения.
    ///
    /// @param input         вход подгонки
    /// @param active_phases активные фазы
    /// @param candidates    кандидаты на оценку
    /// @param options       параметры уточнения
    /// @param ranking       пороги ранжирования
    /// @return результат ранжирования; при ошибке error содержит причину
    [[nodiscard]] RankingResult rank_candidates(const FitInput& input,
                                                const std::vector<PhaseModel>& active_phases,
                                                const std::vector<PhaseModel>& candidates,
                                                const RefinementOptions& options,
                                                const RankingOptions& ranking) const;
};

/// Срез входа подгонки по маске.
///
/// Возвращает вход с теми же полями, но без маскированных точек: маска,
/// фон, вычтенный на предобработке, неопределённости и веса режутся
/// согласованно, поэтому точка среза всегда соответствует той же точке
/// полной сетки (индекс — в source_index).
///
/// @param input вход подгонки на полной сетке
/// @return срез по маске (если маска пуста — копия входа)
[[nodiscard]] FitInput sliceFitInput(const FitInput& input);

}  // namespace xrd
