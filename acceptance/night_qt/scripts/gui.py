# -*- coding: utf-8 -*-
"""Помощник для GUI-прогона xrdtoolkit под Xvfb.

Снимки: import -window root.  Поиск элементов: tesseract (rus) -> tsv с боксами.
"""
import os
import subprocess
import sys

DISPLAY = os.environ.get('XRD_DISPLAY', ':97')
SHOTS = '/workspace/wt_n_qt/acceptance/night_qt/screenshots'
os.makedirs(SHOTS, exist_ok=True)


def sh(cmd, **kw):
    env = dict(os.environ, DISPLAY=DISPLAY)
    return subprocess.run(cmd, shell=True, capture_output=True, text=True, env=env, **kw)


def shot(name, display=DISPLAY):
    path = os.path.join(SHOTS, name + '.png')
    env = dict(os.environ, DISPLAY=display)
    subprocess.run(['import', '-window', 'root', path], env=env, check=True)
    return path


def ocr_words(path, lang='rus'):
    """-> [(слово, x, y, w, h, conf)] в пикселях полного экрана."""
    base = path[:-4]
    subprocess.run(['tesseract', path, base, '-l', lang, '--psm', '11', 'tsv'],
                   capture_output=True, text=True)
    out = []
    with open(base + '.tsv', encoding='utf-8') as fh:
        rows = fh.read().splitlines()
    for row in rows[1:]:
        cells = row.split('\t')
        if len(cells) < 12:
            continue
        text = cells[11].strip()
        if not text:
            continue
        try:
            conf = float(cells[10])
            left, top, width, height = (int(cells[6]), int(cells[7]), int(cells[8]), int(cells[9]))
        except ValueError:
            continue
        if conf < 30:
            continue
        out.append((text, left, top, width, height, conf))
    return out


def find_text(path, needle, lang='rus'):
    hits = []
    words = ocr_words(path, lang)
    low = [w[0].lower() for w in words]
    target = needle.lower()
    for i, w in enumerate(words):
        if target in w[0].lower():
            hits.append((w[1] + w[3] // 2, w[2] + w[4] // 2, w[0]))
    return hits, words


def dump_words(path, lang='rus'):
    for t, x, y, w, h, c in ocr_words(path, lang):
        print('%5d %4d %4d %3d  %s' % (x, y, w, h, t))


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'shot':
        print(shot(sys.argv[2]))
    elif cmd == 'words':
        dump_words(sys.argv[2])
    elif cmd == 'find':
        hits, _ = find_text(sys.argv[2], sys.argv[3])
        for h in hits:
            print(h)