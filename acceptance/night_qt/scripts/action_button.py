# -*- coding: utf-8 -*-
"""Клик по кнопке группы «Действия» по её номеру (слева сверху)."""
import os
import subprocess
import sys
import time

DISPLAY = ':97'
SHOTS = '/workspace/wt_n_qt/acceptance/night_qt/screenshots'


def sh(args):
    return subprocess.run(args, env=dict(os.environ, DISPLAY=DISPLAY),
                          capture_output=True, text=True)


def action_buttons(path):
    from PIL import Image
    import numpy as np
    im = Image.open(path).convert('RGB')
    a = np.array(im)
    reg = a[950:1345, 1580:1890]
    rows = []
    for i in range(reg.shape[0]):
        if (reg[i][:, 0] < 215).sum() > 250:
            rows.append(950 + i)
    pairs = []
    for i in range(len(rows) - 1):
        if 15 <= rows[i + 1] - rows[i] <= 32:
            pairs.append((rows[i], rows[i + 1]))
    return pairs


def click_action(number, shot_name='tmp'):
    path = os.path.join(SHOTS, shot_name + '.png')
    sh(['import', '-window', 'root', path])
    pairs = action_buttons(path)
    if len(pairs) < 9:
        print('найдено пар:', len(pairs), pairs)
        return None
    buttons = pairs[-9:]
    top, bottom = buttons[number - 1]
    y = (top + bottom) // 2
    sh(['xdotool', 'mousemove', '1600', str(y)])
    time.sleep(0.2)
    sh(['xdotool', 'click', '1'])
    time.sleep(0.3)
    print('кнопка', number, 'y =', y, 'из', buttons)
    return y


if __name__ == '__main__':
    click_action(int(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else 'tmp')