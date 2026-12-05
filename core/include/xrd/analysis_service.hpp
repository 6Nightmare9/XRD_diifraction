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

}  // namespace xrd
