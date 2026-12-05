#pragma once

// ---------------------------------------------------------------------------
// Пространственные группы: операции симметрии.
//
// Таблица International Tables (564 установки) перенесена в ядро C++
// скриптом tools/gen_core_tables.py; источник — xrdtoolkit/data/space_groups.json
// (проект gemmi). Операции заданы точно: матрица поворота из элементов
// {-1, 0, +1} и перенос в единицах 1/24 — без округлений.
// ---------------------------------------------------------------------------

#include <string>
#include <vector>

namespace xrd {

/// Операция симметрии: матрица поворота (3×3, построчно) и перенос
/// (в долях ячейки).
struct SymOp {
    int rot[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    double trans[3] = {0.0, 0.0, 0.0};
};

/// Одна установка пространственной группы.
struct SpaceGroupSetting {
    int number = 0;          ///< номер по International Tables
    std::string hm;          ///< символ Холла–Мaatена
    char ext = ' ';           ///< оси: ' ' — обычные, 'H' — гексагональные, 'R' — ромбоэдрические
    std::string qualifier;   ///< уточнение установки (ось, выбор ячейки)
    std::string hall;        ///< символ Холла
    int basisop = 0;         ///< преобразование базиса
    std::string centering;   ///< тип центрировки (P, A, B, C, I, F, R)
    std::string label;       ///< человекочитаемая подпись
    std::vector<SymOp> operations;
};

/// Все известные установки группы с указанным номером.
/// Если номер неизвестен, возвращается пустой вектор.
const std::vector<SpaceGroupSetting>& settingsFor(int number);

/// Установка по умолчанию (первая в порядке International Tables).
/// Бросает std::out_of_range, если номер неизвестен.
SpaceGroupSetting standardSetting(int number);

/// Операции группы по номеру и индексу установки.
/// Пустой вектор, если номер или установка неизвестны.
std::vector<SymOp> operationsFor(int number, int setting = 0);

/// Тип центрировки решётки (P, A, B, C, I, F, R).
std::string centeringOf(int number, int setting = 0);

/// Ищет группу по символу (символ Холла–Мaatена или Холла).
/// Пробелы, подчёркивания и суффикс установки не учитываются.
/// @param symbol   искомый символ
/// @param number   найденный номер группы
/// @param setting  индекс установки внутри группы
/// @return true, если группа найдена
bool spaceGroupNumberFromSymbol(const std::string& symbol, int& number, int& setting);

/// Символ группы по номеру и индексу установки (пустая строка, если нет).
std::string spaceGroupSymbol(int number, int setting = 0);

}  // namespace xrd
