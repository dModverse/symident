import symident as si

m = si.Model(
    {
        'x1': 'kprod - kdeg*x1 - k1*x1*u - kb*x1',
        'x2': '-k3*x2 - kdeg*x2 - a2*x2*x10 + t1*x4 - a3*x2*x13 + t2*x5 + kb*x1 + (k1*x1 - k2*x2*x8)*u',
        'x3': 'k3*x2 - kdeg*x3 + k2*x2*x8*u',
        'x4': 'a2*x2*x10 - t1*x4',
        'x5': 'a3*x2*x13 - t2*x5',
        'x6': 'c6a*x13 - a1*x6*x10 + t2*x5 - i1*x6',
        'x7': 'i1*kv*x6 - a1*x11*x7',
        'x8': 'c4*x9 - c5*x8',
        'x9': 'c2 + c1*x7 - c3*x9',
        'x10': '-a2*x2*x10 - a1*x10*x6 + c4a*x12 - c5a*x10 - i1a*x10 + e1a*x11',
        'x11': '-a1*x11*x7 + i1a*kv*x10 - e1a*kv*x11',
        'x12': 'c2a + c1a*x7 - c3a*x12',
        'x13': 'a1*x10*x6 - c6a*x13 - a3*x2*x13 + e2a*x14',
        'x14': 'a1*x11*x7 - e2a*kv*x14',
        'x15': 'c2c + c1c*x7 - c3c*x15',
        'u': '0',
    },
    {
        'y1': 's1*x7',
        'y2': 's2*(x10 + x13)',
        'y3': 's3*x9',
        'y4': 's4*(x1 + x2 + x3)',
        'y5': 's5*x2',
        'y6': 's6*x12',
    },
    totals={'NFkB': 'x5 + x6 + x13 + (x7 + x14)/kv'},
    conditions={'rows': ['dose1', 'dose2'], 'cols': {'dose': [1, '1/10']}},
    events=[{'var': 'u', 'time': 0, 'value': 'dose', 'method': 'replace'}],
    inputs=['u'],
    equilibrate=True,
    positive=True,
    reduce_cq=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
