import symident as si

m = si.Model(
    {
        'x1': '-(k1 + k2)*x1',
        'x2': 'k1*x1 - (k3 + k6 + k7)*x2 + k5*x4',
        'x3': 'k2*x1 + k3*x2 - k4*x3',
        'x4': 'k6*x2 - k5*x4',
    },
    {'y1': 's2*x2', 'y2': 's3*x3'},
    trafo={'x1': '0', 'x2': '0', 'x3': '0', 'x4': '0'},
    conditions={'rows': ['dose1', 'dose2'], 'cols': {'dose': [1, 3]}},
    events=[{'var': 'x1', 'time': 0, 'value': 'dose', 'method': 'add'}],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
