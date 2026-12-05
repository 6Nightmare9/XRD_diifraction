import json
d = json.load(open('/workspace/wt_n_qt/acceptance/night_qt/report_item3.json'))
ref = d['refinement']
print('metrics:', json.dumps(ref['metrics'], ensure_ascii=False)[:800])
print()
print('phases:', json.dumps(ref['phases'], ensure_ascii=False)[:1500])
print()
print('quantification:', json.dumps(d.get('quantification'), ensure_ascii=False)[:600])
print()
print('peak_widths:', json.dumps(d.get('peak_widths'), ensure_ascii=False)[:400])
prof = d.get('profile', {})
print()
print('profile keys:', list(prof.keys()))