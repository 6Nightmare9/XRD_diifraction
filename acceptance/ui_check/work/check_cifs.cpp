// Проверка чтения CIF из коллекции тем же кодом, что и ядро окна
// (xrd::readCif + xrd::structureFromCif + xrd::powderLines).
#include <iostream>
#include <string>
#include <vector>

#include "xrd/cif.hpp"
#include "xrd/reference.hpp"

int main(int argc, char** argv) {
  int failed = 0;
  for (int i = 1; i < argc; ++i) {
    const std::string path = argv[i];
    xrd::CifBlock block;
    std::string error;
    if (!xrd::readCif(path, block, error)) {
      std::cout << "ОШИБКА-ЧТЕНИЕ " << path << ": " << error << "\n";
      ++failed;
      continue;
    }
    const xrd::CifStructure structure = xrd::structureFromCif(block, path);
    if (!(structure.cell.a > 0.0)) {
      std::cout << "ОШИБКА-ЯЧЕЙКА " << path
                << ": в CIF нет параметров ячейки (нужны _cell_length_a, b, c)\n";
      ++failed;
      continue;
    }
    const std::vector<xrd::PowderLine> lines =
        xrd::powderLines(structure, 1.5406, 1.0, 24);
    if (lines.empty()) {
      std::cout << "ОШИБКА-ЛИНИИ " << path
                << ": в диапазоне d >= 1,0 Å не найдено ни одной линии\n";
      ++failed;
      continue;
    }
    std::cout << "OK " << path << "  система=" << structure.system
              << "  линий=" << lines.size() << "  атомов=" << structure.atoms.size()
              << "  Z=" << structure.z << "  группа=" << structure.space_group_symbol << "\n";
  }
  std::cout << "всего файлов: " << (argc - 1) << ", с ошибками: " << failed << "\n";
  return failed == 0 ? 0 : 1;
}