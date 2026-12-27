import symident as si

m = si.Model(
    {
        'x1': 'k4*x6 + k2*x4 - k1*x1*x2',
        'x2': 'k3*x4 + k2*x4 + k1*x1*x2',
        'x3': 'k5*x6 + k3*x4 - k6*x5*x3',
        'x4': '-k3*x4 - k2*x4 + k1*x1*x2',
        'x5': 'k5*x6 + k4*x6 - k6*x5*x3',
        'x6': '-k5*x6 - k4*x6 + k6*x5*x3',
    },
    {'y1': 's1*x2', 'y2': 's2*x3'},
    trafo={'x4': '0', 'x6': '0'},
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
