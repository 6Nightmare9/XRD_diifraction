import json
d = json.load(open('/workspace/wt_n_qt/acceptance/night_qt/report_item3.json'))
print('keys:', list(d.keys()))
print('sample_id:', d.get('sample_id'))
print('source:', d.get('source'))
print('wavelength:', json.dumps(d.get('wavelength'), ensure_ascii=False)[:600])
print('background:', json.dumps(d.get('background'), ensure_ascii=False)[:400])
print('analysis:', json.dumps(d.get('analysis'), ensure_ascii=False)[:400])
ref = d.get('refinement', {})
print('refinement keys:', list(ref.keys()))
for k in ('Rp', 'Rwp', 'rwp', 'rp', 'n_observations', 'method', 'weights_scheme'):
    if k in ref: print(' ', k, '=', ref[k])
ph = d.get('phases')
print('phases:', json.dumps(ph, ensure_ascii=False)[:1200] if ph else None)