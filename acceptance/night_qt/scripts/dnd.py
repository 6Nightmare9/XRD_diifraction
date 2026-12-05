# -*- coding: utf-8 -*-
"""Перетаскивание между окнами под Xvfb (xdotool)."""
import subprocess
import sys
import time

DISPLAY = ':97'


def sh(args):
    return subprocess.run(args, env=dict(__import__('os').environ, DISPLAY=DISPLAY),
                          capture_output=True, text=True)


def drag(x1, y1, x2, y2, steps=25, hold=0.03):
    sh(['xdotool', 'mousemove', str(x1), str(y1)])
    time.sleep(0.3)
    sh(['xdotool', 'mousedown', '1'])
    time.sleep(0.2)
    for i in range(1, steps + 1):
        x = int(x1 + (x2 - x1) * i / steps)
        y = int(y1 + (y2 - y1) * i / steps)
        sh(['xdotool', 'mousemove', str(x), str(y)])
        time.sleep(hold)
    time.sleep(0.4)
    sh(['xdotool', 'mouseup', '1'])
    time.sleep(0.5)


def click(x, y, button=1):
    sh(['xdotool', 'mousemove', str(x), str(y)])
    time.sleep(0.15)
    sh(['xdotool', 'click', str(button)])
    time.sleep(0.3)


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'drag':
        drag(int(a[1]), int(a[2]), int(a[3]), int(a[4]))
    elif a[0] == 'click':
        click(int(a[1]), int(a[2]))