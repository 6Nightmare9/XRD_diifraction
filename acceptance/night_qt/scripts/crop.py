from PIL import Image
import sys
src = '/workspace/wt_n_qt/acceptance/night_qt/screenshots/'
im = Image.open(src + sys.argv[1] + '.png')
box = tuple(int(v) for v in sys.argv[2].split(','))
crop = im.crop(box)
f = float(sys.argv[4]) if len(sys.argv) > 4 else 2
crop = crop.resize((int(crop.size[0] * f), int(crop.size[1] * f)), Image.LANCZOS)
crop.save('/workspace/wt_n_qt/acceptance/night_qt/logs/view_cur.png')
print('ok', crop.size)