import symident as si

m = si.Model(
    {
        'x1': 'k01 + k1/(1 + (x2/(1 + (u1/tatc)^natc))^ntetr) - x1',
        'x2': 'k02 + k2/(1 + (x1/(1 + (u2/tiptg)^niptg))^nlaci) - x2',
        'u1': '0',
        'u2': '0',
    },
    {'y1': 's1*x1', 'y2': 's2*x2'},
    conditions={
        'rows': ['aTc1', 'aTc2', 'IPTG1', 'IPTG2'],
        'cols': {'atc': [5, 50, 0, 0], 'iptg': [0, 0, '1/10', 1]},
    },
    events=[
        {'var': 'u1', 'time': 0, 'value': 'atc', 'method': 'replace'},
        {'var': 'u2', 'time': 0, 'value': 'iptg', 'method': 'replace'},
    ],
    inputs=['u1', 'u2'],
    equilibrate=True,
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
