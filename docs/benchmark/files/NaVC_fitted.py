import symident as si

m = si.Model(
    {
        'm': 'am*exp((v - 80)/kam)*(1 - m) - bm*exp(-(v - 80)/kbm)*m',
        'h': 'ah*exp(-(v - 80)/kah)*(1 - h) - bh*exp((v - 80)/kbh)*h',
        'v': '0',
    },
    {'y1': 'gNa*m^3*h*(v - 80 - ENa)'},
    conditions={
        'rows': ['act40', 'act60', 'act80', 'act100', 'inact'],
        'cols': {'s1': [40, 60, 80, 100, 50], 's2': [0, 0, 0, 0, 80]},
    },
    events=[
        {'var': 'v', 'time': 0, 'value': 's1', 'method': 'replace'},
        {'var': 'v', 'time': 20, 'value': 's2', 'method': 'replace', 'cond': [4]},
        {'var': 'v', 'time': 25, 'value': 0, 'method': 'replace'},
    ],
    inputs=['v'],
    equilibrate=True,
    positive=['gNa', 'am', 'bm', 'kam', 'kbm', 'ah', 'bh', 'kah', 'kbh', 'm', 'h'],
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
