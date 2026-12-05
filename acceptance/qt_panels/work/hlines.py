import sys
from PIL import Image
import numpy as np
path, x0, x1, y0, y1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
a = np.array(Image.open(path).convert('L').crop((x0, y0, x1, y1)))
w = a.shape[1]
for i in range(a.shape[0]):
    frac = (a[i] < 200).sum() / w
    if frac > 0.8:
        print('hline y=', y0+i, round(frac,2))
