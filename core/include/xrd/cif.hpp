#pragma once

// ---------------------------------------------------------------------------
// Разбор CIF и структура кристалла.
//
// Парсер покрывает формат CIF1/CIF2: одиночные теги, петли (loop_),
// значения в кавычках, многострочные значения (; … ;) и комментарии (#).
// Из разобранного блока собирается структура: параметры ячейки,
// пространственная группа, формула, число формульных единиц, позиции
// атомов и операции симметрии.
//
// Расчёт отражений по структуре — в xrd/reference.hpp.
// ---------------------------------------------------------------------------

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "xrd/engine.hpp"
#include "xrd/space_groups.hpp"

namespace xrd {

/// Блок данных CIF: теги и петли.
class CifBlock {
public:
    /// Одна петля (loop_): список тегов и строки значений.
    struct Loop {
        std::vector<std::string> tags;
        std::vector<std::vector<std::string>> rows;
    };

    std::string name;                                   ///< имя блока (data_…)
    std::vector<std::pair<std::string, std::string>> items;  ///< одиночные теги
    std::vector<Loop> loops;                            ///< петли
    std::size_t phase_index = 0;   ///< номер блока в файле (с нуля)
    std::size_t phase_count = 1;   ///< сколько блоков данных в файле

    /// Есть ли тег.
    bool has(const std::string& tag) const;

    /// Значение первого подходящего тега (пустая строка, если нет).
    /// @param names   список возможных имён тега
    /// @param found   необязательный указатель: имя найденного тега
    std::string get(const std::vector<std::string>& names, std::string* found = nullptr) const;

    /// Значение тега: сначала одиночный тег, затем — первая строка петли.
    ///
    /// Нужна для файлов FullProf, где параметры ячейки и состав заданы по
    /// фазам в петле (loop_): для одной фазы это одна строка петли, для
    /// нескольких — строка каждой фазы. Берётся первая фаза.
    ///
    /// @param names   список возможных имён тега
    /// @param found   необязательный указатель: имя найденного тега
    std::string getOrLoop(const std::vector<std::string>& names,
                          std::string* found = nullptr) const;

    /// Петля, содержащая хотя бы один из указанных тегов (nullptr, если нет).
    const Loop* loopWith(const std::vector<std::string>& names) const;

    /// Значения одного столбца петли (по первому подходящему тегу).
    std::vector<std::string> column(const std::vector<std::string>& names) const;
};

/// Разбирает текст CIF в блок данных.
///
/// Если в файле несколько блоков (data_), берётся первая фаза — тот блок,
/// в котором заданы параметры ячейки; если таких нет — первый непустой блок.
/// Полный список блоков даёт parseCifBlocks.
CifBlock parseCif(const std::string& text);

/// Разбирает текст CIF в список блоков данных (все блоки data_).
std::vector<CifBlock> parseCifBlocks(const std::string& text);

/// Читает CIF-файл.
/// @param path   путь к файлу
/// @param block  разобранный блок
/// @param error  сообщение об ошибке, если файл не удалось прочитать
/// @return true при успехе
bool readCif(const std::string& path, CifBlock& block, std::string& error);

/// Атом в асимметричной единице.
struct CifAtom {
    std::string label;      ///< метка атома (как в CIF)
    std::string element;    ///< химический символ
    double fx = 0.0, fy = 0.0, fz = 0.0;  ///< дробные координаты
    double occupancy = 1.0; ///< занятость
    bool has_b_iso = false; ///< задан ли изотропный температурный фактор
    double b_iso = 0.0;     ///< B_iso, Å²
};

/// Структура, собранная из блока CIF.
struct CifStructure {
    std::string name;        ///< название вещества
    std::string formula;     ///< химическая формула
    std::string source;      ///< путь к файлу-источнику
    std::string system;      ///< кристаллическая система («trigonal», «cubic» …)
    std::string space_group_symbol;  ///< символ пространственной группы
    int space_group_number = 0;
    bool has_space_group_number = false;
    int z = 0;              ///< число формульных единиц в ячейке
    bool has_z = false;
    double density = 0.0;    ///< плотность, г/см³
    bool has_density = false;
    Cell cell;              ///< параметры ячейки
    CrystalSystem geometry = CrystalSystem::Cubic;  ///< система для метрики
    std::vector<CifAtom> atoms;
    std::vector<SymOp> symops;
    std::vector<std::string> notes;  ///< предупреждения (на русском)
};

/// Собирает структуру из разобранного блока CIF.
CifStructure structureFromCif(const CifBlock& block, const std::string& source);

/// Разбирает операцию симметрии вида «-x+1/2, y, -z+1/4».
/// @param text  текст операции
/// @param op    разобранная операция
/// @return true, если операция разобрана
bool parseSymOp(const std::string& text, SymOp& op);

}  // namespace xrd
