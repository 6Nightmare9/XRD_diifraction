# Вспомогательные функции для ручной проверки окна под Xvfb.
# Использование:
#   python3 ui.py shot <file.png>            — снимок корневого окна Xvfb
#   python3 ui.py win <подстрока имени>      — печать id окон
#   python3 ui.py focus <подстрока>          — передать фокус окну
#   python3 ui.py click <x> <y> [n]          — щелчки мышью
#   python3 ui.py drag <x1> <y1> <x2> <y2> [шагов]
#   python3 ui.py key <сочетание>           — нажать клавиши
#   python3 ui.py type <текст>              — напечатать текст
#   python3 ui.py markers <png> <r,g,b> [rad] — координаты точек цвета
#   python3 ui.py crop <png> <x> <y> <w> <h> <out> — вырезка для чтения
#   python3 ui.py diff <png1> <png2> [x y w h] — число различающихся пикселей

import os
import subprocess
import sys

DISPLAY = os.environ.get("DISPLAY", ":98")


def run(args, **kw):
    env = dict(os.environ)
    env["DISPLAY"] = DISPLAY
    return subprocess.run(args, env=env, capture_output=True, text=True, **kw)


def shot(path):
    result = run(["import", "-window", "root", path])
    if result.returncode != 0:
        print("ОШИБКА снимка:", result.stderr)
        return 1
    print("снимок:", path)
    return 0


def windows(substr):
    result = run(["xdotool", "search", "--name", substr])
    print(result.stdout.strip() or "(нет окон)")
    return 0


def focus(substr):
    result = run(["xdotool", "search", "--name", substr])
    ids = [line for line in result.stdout.split() if line.strip()]
    if not ids:
        print("ОШИБКА: окно не найдено:", substr)
        return 1
    for wid in ids:
        run(["xdotool", "windowfocus", wid])
        run(["xdotool", "windowraise", wid])
    print("фокус:", " ".join(ids))
    return 0


def click(x, y, times=1):
    run(["xdotool", "mousemove", str(x), str(y)])
    for _ in range(times):
        run(["xdotool", "click", "1"])
    print("щелчок:", x, y, "x", times)
    return 0


def right_click(x, y):
    run(["xdotool", "mousemove", str(x), str(y)])
    run(["xdotool", "click", "3"])
    print("правый щелчок:", x, y)
    return 0


def drag(x1, y1, x2, y2, steps=12):
    import time
    run(["xdotool", "mousemove", str(x1), str(y1)])
    time.sleep(0.2)
    run(["xdotool", "mousedown", "1"])
    time.sleep(0.3)
    for index in range(1, steps + 1):
        x = int(x1 + (x2 - x1) * index / steps)
        y = int(y1 + (y2 - y1) * index / steps)
        run(["xdotool", "mousemove", str(x), str(y)])
        time.sleep(0.03)
    time.sleep(0.4)
    run(["xdotool", "mouseup", "1"])
    print("перетаскивание:", (x1, y1), "->", (x2, y2))
    return 0


def key(combo):
    run(["xdotool", "key", combo])
    print("клавиши:", combo)
    return 0


def type_text(text):
    run(["xdotool", "type", "--delay", "40", text])
    print("текст введён")
    return 0


def markers(path, color, radius=12):
    from PIL import Image
    import numpy as np
    image = np.asarray(Image.open(path).convert("RGB")).astype(int)
    target = np.array([int(part) for part in color.split(",")])
    diff = np.abs(image - target).sum(axis=2)
    mask = diff <= radius
    ys, xs = np.nonzero(mask)
    points = []
    used = set()
    for x, y in zip(xs, ys):
        key_ = (x // 12, y // 12)
        if key_ in used:
            continue
        used.add(key_)
        points.append((int(x), int(y)))
    print("найдено точек:", len(points))
    for point in points[:80]:
        print("  ", point)
    return 0


def crop(src, x, y, w, h, out):
    from PIL import Image
    image = Image.open(src).crop((int(x), int(y), int(x + w), int(y + h)))
    image = image.resize((int(w * 3), int(h * 3)), Image.LANCZOS)
    image.save(out)
    print("вырезка:", out, image.size)
    return 0


def diff(first, second, box=None):
    from PIL import Image
    import numpy as np
    a = Image.open(first).convert("RGB")
    b = Image.open(second).convert("RGB")
    if box:
        a = a.crop(box)
        b = b.crop(box)
    na = np.asarray(a).astype(int)
    nb = np.asarray(b).astype(int)
    changed = int((np.abs(na - nb).sum(axis=2) > 30).sum())
    print("различающихся пикселей:", changed, "из", na.shape[0] * na.shape[1])
    return 0


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 1
    command = argv[1]
    args = argv[2:]
    table = {
        "shot": lambda: shot(args[0]),
        "win": lambda: windows(args[0]),
        "focus": lambda: focus(args[0]),
        "click": lambda: click(int(args[0]), int(args[1]),
                               int(args[2]) if len(args) > 2 else 1),
        "rclick": lambda: right_click(int(args[0]), int(args[1])),
        "drag": lambda: drag(int(args[0]), int(args[1]), int(args[2]), int(args[3]),
                             int(args[4]) if len(args) > 4 else 12),
        "key": lambda: key(args[0]),
        "type": lambda: type_text(" ".join(args)),
        "markers": lambda: markers(args[0], args[1],
                                  int(args[2]) if len(args) > 2 else 12),
        "crop": lambda: crop(args[0], int(args[1]), int(args[2]), int(args[3]),
                           int(args[4]), args[5]),
        "diff": lambda: diff(args[0], args[1],
                           tuple(int(v) for v in args[2:6]) if len(args) >= 6 else None),
    }
    if command not in table:
        print("неизвестная команда:", command)
        return 1
    return table[command]()


if __name__ == "__main__":
    sys.exit(main(sys.argv))