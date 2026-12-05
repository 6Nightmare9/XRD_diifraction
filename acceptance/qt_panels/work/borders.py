import sys
from PIL import Image
import numpy as np
path, y0, y1, x0, x1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
im = Image.open(path).convert('L')
a = np.array(im.crop((x0, y0, x1, y1)))
colmin = a.min(axis=0)
dark = [x0+i for i in range(a.shape[1]) if colmin[i] < 140]
# group consecutive
groups=[]
for x in dark:
    if groups and x-groups[-1][-1]<=2: groups[-1].append(x)
    else: groups.append([x])
print([(g[0],g[-1]) for g in groups])
