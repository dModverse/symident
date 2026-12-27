import symident as si

m = si.Model(
    {
        'x1': 'u - (k1 + k2)*x1',
        'x2': 'k1*x1 - (k3 + k6 + k7)*x2 + k5*x4',
        'x3': 'k2*x1 + k3*x2 - k4*x3',
        'x4': 'k6*x2 - k5*x4',
    },
    {'y1': 's2*x2', 'y2': 's3*x3'},
    known_inputs=['u'],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
