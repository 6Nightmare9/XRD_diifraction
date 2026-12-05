import sys
sys.path.insert(0, '/workspace/wt_n_qt/acceptance/night_qt/scripts')
import gui
path = sys.argv[1]
needles = sys.argv[2:]
words = gui.ocr_words(path)
for t, x, y, w, h, c in words:
    if not needles or any(n.lower() in t.lower() for n in needles):
        print('%5d %4d %4d %3d  %s' % (x, y, w, h, t))