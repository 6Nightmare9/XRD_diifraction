import sys
from PIL import ImageFont
from PIL import Image, ImageDraw
src, x0, y0, w, h, step, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
im = Image.open(src).convert('RGB').crop((x0, y0, x0+w, y0+h))
d = ImageDraw.Draw(im)
try:
    font = ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf', 18)
except Exception:
    font = None
for x in range(0, w, step):
    d.line([(x,0),(x,h)], fill=(255,0,0), width=1)
    d.text((x+2, 2), str(x0+x), fill=(255,0,0), font=font)
for y in range(0, h, step):
    d.line([(0,y),(w,y)], fill=(0,0,255), width=1)
    d.text((2, y+2), str(y0+y), fill=(0,0,255), font=font)
im.save(out)
print(out, im.size)
