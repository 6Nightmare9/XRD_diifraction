# -*- coding: utf-8 -*-
"""Выбор всех элементов списка в окне-источнике (клик + ctrl-клики)."""
import subprocess
import sys
import time

DISPLAY = ':97'


def sh(args):
    return subprocess.run(args, env=dict(__import__('os').environ, DISPLAY=DISPLAY),
                          capture_output=True, text=True)


def click(x, y):
    sh(['xdotool', 'mousemove', str(x), str(y)])
    time.sleep(0.12)
    sh(['xdotool', 'click', '1'])
    time.sleep(0.3)


def ctrl_click(x, y):
    sh(['xdotool', 'keydown', 'ctrl'])
    time.sleep(0.08)
    click(x, y)
    sh(['xdotool', 'keyup', 'ctrl'])
    time.sleep(0.15)


if __name__ == '__main__':
    ys = [int(v) for v in sys.argv[1].split(',')]
    x = int(sys.argv[2]) if len(sys.argv) > 2 else 1380
    click(x, ys[0])
    for y in ys[1:]:
        ctrl_click(x, y)
    print('selected', len(ys))