import symident as si

m = si.Model(
    {
        'x1': '-(k3 + k7)*x1 + k4*x2',
        'x2': 'k3*x1 - (k4 + a*k5 + b*d*k5)*x2 + k6*x3 + k6*x4 + k5*x2*x3 + k5*x2*x4',
        'x3': 'a*k5*x2 - k6*x3 - k5*x2*x4',
        'x4': 'b*d*k5*x2 - k6*x4 - k5*x2*x4',
        'x5': 'k7*x1',
    },
    {'y1': 'x5'},
    trafo={'x1': 'dose', 'x2': '0', 'x3': '0', 'x4': '0', 'x5': '0'},
    conditions={'rows': ['dose1', 'dose2'], 'cols': {'dose': [1, 5]}},
    fixed=['a', 'b', 'd'],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
