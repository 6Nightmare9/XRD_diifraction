#!/bin/sh
# Сценарий: single_no_false_split (ci_single_symmetric)
# Ядро берётся из переменной XRD_CORE, иначе — из сборки
# в корне репозитория.
set -e
cd "$(dirname "$0")"
XRD_CORE="${XRD_CORE:-../../../../../../build/core/xrd-core}"
"$XRD_CORE" curve --input input/ci_single_symmetric.txt --mode empirical --out out.json --csv out.csv
echo "--- компоненты ядра ---"
python3 -c "import json;d=json.load(open('out.json'));[print('  центр %+.5f  FWHM %.5f  площадь %.4f%s' % (c['two_theta_deg'], c['fwhm_deg'], c['area'], ' НЕОДНОЗНАЧНО' if c.get('ambiguous') else '')) for c in d['components']]"
