# Подготовка тестовых файлов для проверки перетаскивания в окно.
# 1) Две копии реального измерения (.mdi).
# 2) Битый .mdi — чтобы проверить, что ошибка одного файла не прерывает
#    обработку остальных.
# 3) Текстовый профиль .xy в той же сетке, что и исходный .mdi (4501 точка).
# 4) Профиль 9001 точек (шаг 0,0100°) для проверки отзывчивости графика.

import os
import shutil

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
WORK = os.path.join(ROOT, ".ui_tmp")
MEAS = os.path.join(WORK, "meas")
SRC = os.path.join(ROOT, "data", "measurements",
                  "SrW_relax_Co3O4_X=2_1400°C_16h_241126_N5.mdi")

os.makedirs(MEAS, exist_ok=True)

def read_mdi(path):
    with open(path, "r", encoding="latin-1") as handle:
        lines = handle.read().splitlines()
    header = lines[:2]
    values = []
    for line in lines[2:]:
        for token in line.split():
            try:
                values.append(float(token))
            except ValueError:
                pass
    return header, values

def main():
    shutil.copyfile(SRC, os.path.join(MEAS, "SrW_N5_copy1.mdi"))
    shutil.copyfile(SRC, os.path.join(MEAS, "SrW_N5_copy2.mdi"))
    with open(os.path.join(MEAS, "broken.mdi"), "w", encoding="latin-1") as handle:
        handle.write("THIS IS NOT AN MDI FILE\n1 2 3\n")
    header, values = read_mdi(SRC)
    declared = int(header[1].split()[-1])
    assert len(values) >= declared, (len(values), declared)
    values = values[:declared]
    x0, step = 5.0, 0.02
    points = []
    for i, value in enumerate(values):
        points.append((x0 + step * i, value))
    with open(os.path.join(MEAS, "SrW_N5_4501.xy"), "w", encoding="ascii") as handle:
        handle.write("2theta intensity\n")
        for x, y in points:
            handle.write("%.4f %.1f\n" % (x, y))
    with open(os.path.join(MEAS, "SrW_N5_9001.xy"), "w", encoding="ascii") as handle:
        handle.write("2theta intensity\n")
        for i in range(9001):
            x = x0 + 0.01 * i
            index = min(4500, int(round(i / 2.0)))
            handle.write("%.4f %.1f\n" % (x, values[index]))
    print("готово:", MEAS)
    for name in sorted(os.listdir(MEAS)):
        print("  ", name)

if __name__ == "__main__":
    main()