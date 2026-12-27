import symident as si

m = si.Model(
    {
        'x1': '-x1*x5/(k2 + x1)',
        'x2': '2*x1*x5/((k2 + x1)*3) - k4*x2',
        'x3': 'k4*x2/2 - k4*x3',
        'x4': 'x1*x5/(3*(k2 + x1)) + k4*x2/2 + k4*x3',
        'x5': '-k3*x5',
    },
    {'y1': 'x1', 'y2': 'x2 + x3', 'y3': 'x4'},
    trafo={'x1': 'init_x1', 'x2': '0', 'x3': '0', 'x4': '0'},
    conditions={'rows': ['init_x11', 'init_x12'], 'cols': {'init_x1': [1, 2]}},
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
