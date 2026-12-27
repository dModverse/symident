import symident as si

m = si.Model(
    {
        'x1': 'kprod - kdeg*x1 - k1*x1*u',
        'x2': '-k3*x2 - kdeg*x2 - 1/5*x2*x10 + t1*x4 - x2*x13 + t2*x5 + (k1*x1 - k2*x2*x8)*u',
        'x3': 'k3*x2 - kdeg*x3 + k2*x2*x8*u',
        'x4': '1/5*x2*x10 - t1*x4',
        'x5': 'x2*x13 - t2*x5',
        'x6': '2/10^5*x13 - 1/2*x6*x10 + t2*x5 - i1*x6',
        'x7': 'i1*5*x6 - 1/2*x11*x7',
        'x8': '1/2*x9 - c5*x8',
        'x9': '5/10^7*x7 - 4/10^4*x9',
        'x10': '-1/5*x2*x10 - 1/2*x10*x6 + c4a*x12 - 1/10^4*x10 - i1a*x10 + 5/10^4*x11',
        'x11': '-1/2*x11*x7 + i1a*5*x10 - 5/10^4*5*x11',
        'x12': '5/10^7*x7 - c3a*x12',
        'x13': '1/2*x10*x6 - 2/10^5*x13 - x2*x13 + e2a*x14',
        'x14': '1/2*x11*x7 - e2a*5*x14',
        'x15': '5/10^7*x7 - 4/10^4*x15',
    },
    {'y1': 'x7', 'y2': 'x10 + x13', 'y3': 'x9', 'y4': 'x1 + x2 + x3', 'y5': 'x2', 'y6': 'x12'},
    known_inputs=['u'],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
