import symident as si

m = si.Model(
    {
        'x1': 'n1*x6^a/(g1^a + x6^a) - m1*x1/(k1 + x1) + q1*x7*u',
        'x2': 'p1*x1 - r1*x2 + r2*x3 - m2*x2/(k2 + x2)',
        'x3': 'r1*x2 - r2*x3 - m3*x3/(k3 + x3)',
        'x4': 'n2*g2^2/(g2^2 + x3^2) - m4*x4/(k4 + x4)',
        'x5': 'p2*x4 - r3*x5 + r4*x6 - m5*x5/(k5 + x5)',
        'x6': 'r3*x5 - r4*x6 - m6*x6/(k6 + x6)',
        'x7': 'p3 - m7*x7/(k7 + x7) - (p3 + q2*x7)*u',
    },
    {'y1': 'x1', 'y2': 'x4'},
    trafo={'x1': '0', 'x2': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x6': '0', 'x7': '0'},
    known_inputs=['u'],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
