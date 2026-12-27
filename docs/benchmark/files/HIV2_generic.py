import symident as si

m = si.Model(
    {
        'x1': '-b*x1*x4 - d*x1 + s',
        'x2': 'b*q1*x1*x4 - k1*x2 - w1*x2',
        'x3': 'b*q2*x1*x4 + k1*x2 - w2*x3',
        'x4': '-c*x4 + k2*x3',
    },
    {'y1': 'x1', 'y2': 'x4'},
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
