import symident as si

m = si.Model(
    {
        'x1': 'k01 + k1/(1 + (x2/(1 + (u1/tatc)^natc))^ntetr) - x1',
        'x2': 'k02 + k2/(1 + (x1/(1 + (u2/tiptg)^niptg))^nlaci) - x2',
    },
    {'y1': 'x1', 'y2': 'x2'},
    known_inputs=['u1', 'u2'],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
