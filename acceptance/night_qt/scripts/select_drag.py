# -*- coding: utf-8 -*-
"""Выбор нескольких элементов в окне-источнике перетаскивания."""
import subprocess
import time

DISPLAY = ':97'


def sh(args):
    return subprocess.run(args, env=dict(__import__('os').environ, DISPLAY=DISPLAY),
                          capture_output=True, text=True)


def click(x, y):
    sh(['xdotool', 'mousemove', str(x), str(y)])
    time.sleep(0.15)
    sh(['xdotool', 'click', '1'])
    time.sleep(0.35)


def ctrl_click(x, y):
    sh(['xdotool', 'keydown', 'ctrl'])
    time.sleep(0.1)
    click(x, y)
    sh(['xdotool', 'keyup', 'ctrl'])
    time.sleep(0.2)


if __name__ == '__main__':
    click(1380, 90)
    ctrl_click(1380, 107)
    ctrl_click(1380, 123)
    print('selected')