# -*- coding: utf-8 -*-
import os

MEAS = '/workspace/wt_n_qt/data/measurements'
OUT = '/workspace/wt_n_qt/acceptance/night_qt/testdata'
os.makedirs(OUT, exist_ok=True)
src = os.path.join(MEAS, os.listdir(MEAS)[0])
lines = open(src, encoding='latin-1').read().splitlines()
hdr1, hdr2 = lines[0], lines[1]
vals = []
for line in lines[2:]:
    for tok in line.split():
        vals.append(float(tok))
vals = vals[:-3]   # хвостовые маркеры (-1, 0, 0) не являются данными
n = len(vals)
start, step = 5.0, 0.02


def write_mdi(path, header2, values):
    out = [hdr1, header2]
    row = []
    for v in values:
        row.append('%9.3f' % v)
        if len(row) == 8:
            out.append('  '.join(row))
            row = []
    if row:
        out.append('  '.join(row))
    open(path, 'w', encoding='latin-1').write('\n'.join(out) + '\n')


# 1) копия с шагом 0,01° (9001 точка) — линейная интерполяция
n2 = 9001
step2 = 0.01
vals2 = []
for i in range(n2):
    x = start + i * step2
    pos = (x - start) / step
    j = int(pos)
    if j >= n - 1:
        vals2.append(vals[-1])
        continue
    frac = pos - j
    vals2.append(vals[j] * (1 - frac) + vals[j + 1] * frac)
hdr2b = '005.000  0.0100  1 cu 1.54184 095.000     %d' % n2
p2 = os.path.join(OUT, 'SrW_step001.mdi')
write_mdi(p2, hdr2b, vals2)

# 2) повреждённый файл: заголовок обещает 4501 точек, данных вдвое меньше
n3 = 2000
hdr2c = '005.000  0.0200  1 cu 1.54184 095.000     4501'
p3 = os.path.join(OUT, 'SrW_broken.mdi')
write_mdi(p3, hdr2c, vals[:n3])

print('source:', src, n, 'points')
print('written:', p2, len(vals2), 'points;', p3, n3, 'points (header claims 4501)')