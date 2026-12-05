import sys
from PIL import Image
import numpy as np
path, x0, x1, y0, y1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
im = Image.open(path).convert('L')
a = np.array(im.crop((x0, y0, x1, y1)))
rowmin = a.min(axis=1)
for i in range(a.shape[0]):
    if rowmin[i] < 235:
        print(y0+i, int(rowmin[i]))
