// Дампер операций симметрии всех установок пространственных групп.
//
// Служебный инструмент: он перегенерирует xrdtoolkit/data/space_groups.json
// (таблица пространственных групп для расчёта систематических погашений).
// В поставку не обязателен — готовый файл данных уже лежит в пакете.
//
// Данные берутся из таблицы gemmi (tools/gen_sg_table.py) и генерируются
// из Холл-символов, поэтому установки соответствуют International Tables.
//
// Формат вывода (JSON):
//   sym: список операций [код_поворота, tx, ty, tz], где код_поворота —
//        9 символов из набора '+', '-', '0' (матрица 3x3 построчно,
//        1 → '+', -1 → '-', 0 → '0'), а переносы заданы в единицах 1/24;
//   cen: векторы центрировки в тех же единицах.
//
// Сборка (нужны только заголовки gemmi, без установки пакета):
//   mkdir -p gemmi_inc/gemmi
//   curl -sSL -o gemmi_inc/gemmi/symmetry.hpp \
//     https://raw.githubusercontent.com/project-gemmi/gemmi/master/include/gemmi/symmetry.hpp
//   curl -sSL -o gemmi_inc/gemmi/fail.hpp \
//     https://raw.githubusercontent.com/project-gemmi/gemmi/master/include/gemmi/fail.hpp
//   curl -sSL -o symmetry.cpp \
//     https://raw.githubusercontent.com/project-gemmi/gemmi/master/src/symmetry.cpp
//   g++ -O2 -Igemmi_inc -o dump_sg dump_space_group_ops.cpp symmetry.cpp
//   ./dump_sg > xrdtoolkit/data/space_groups.json
#include <gemmi/symmetry.hpp>
#include <cstdio>
#include <string>

// Экранирование строк для JSON: в Холл-символах встречаются кавычки.
static std::string json_str(const char* s) {
  std::string out;
  for (const char* p = s; *p; ++p) {
    if (*p == '"' || *p == '\\') out.push_back('\\');
    out.push_back(*p);
  }
  return out;
}

// Матрица поворота 3x3 → 9 символов '+', '-', '0'.
static std::string rot_code(const gemmi::Op::Rot& rot) {
  std::string out;
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) {
      int v = rot[r][c] / gemmi::Op::DEN;
      out.push_back(v > 0 ? '+' : (v < 0 ? '-' : '0'));
    }
  return out;
}

int main() {
  std::printf("{\n  \"source\": \"gemmi, таблица пространственных групп "
              "(International Tables, 530 установок)\",\n");
  std::printf("  \"groups\": [\n");
  const auto& main_tbl = gemmi::spacegroup_tables::main;
  const int n = int(sizeof(main_tbl) / sizeof(main_tbl[0]));
  for (int i = 0; i < n; ++i) {
    const gemmi::SpaceGroup& sg = main_tbl[i];
    gemmi::GroupOps ops = sg.operations();
    std::printf("    {");
    std::printf("\"number\": %d, \"ccp4\": %d, \"hm\": \"%s\", \"ext\": \"%c\", ",
                sg.number, sg.ccp4, json_str(sg.hm).c_str(),
                sg.ext ? sg.ext : ' ');
    std::printf("\"qualifier\": \"%s\", \"hall\": \"%s\", \"basisop\": %d, ",
                json_str(sg.qualifier).c_str(), json_str(sg.hall).c_str(),
                sg.basisop_idx);
    std::printf("\"sym\": [");
    for (size_t j = 0; j < ops.sym_ops.size(); ++j) {
      const gemmi::Op& op = ops.sym_ops[j];
      if (j) std::printf(", ");
      std::printf("[\"%s\", %d, %d, %d]", rot_code(op.rot).c_str(),
                  op.tran[0], op.tran[1], op.tran[2]);
    }
    std::printf("], \"cen\": [");
    for (size_t j = 0; j < ops.cen_ops.size(); ++j) {
      if (j) std::printf(", ");
      std::printf("[%d, %d, %d]", ops.cen_ops[j][0], ops.cen_ops[j][1],
                  ops.cen_ops[j][2]);
    }
    std::printf("]}%s\n", (i + 1 < n) ? "," : "");
  }
  std::printf("  ]\n}\n");
  return 0;
}
