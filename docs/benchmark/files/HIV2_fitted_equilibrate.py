import symident as si

m = si.Model(
    {
        'x1': '-b*(1 - eff*u)*x1*x4 - d*x1 + s',
        'x2': 'b*(1 - eff*u)*q1*x1*x4 - k1*x2 - w1*x2',
        'x3': 'b*(1 - eff*u)*q2*x1*x4 + k1*x2 - w2*x3',
        'x4': '-c*x4 + k2*x3',
        'u': '0',
    },
    {'y1': 'x1', 'y2': 'x4'},
    events=[{'var': 'u', 'time': 0, 'value': 1, 'method': 'replace'}],
    inputs=['u'],
    equilibrate=True,
    positive=True,
)
res = si.detect(m, reconstruct=True, free_initial=['x2', 'x3', 'x4'])
print(res)
if not res.identifiable:
    print(res.reduce())
