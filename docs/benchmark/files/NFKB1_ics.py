import symident as si

m = si.Model(
    {
        'x1': 'kprod - kdeg*x1 - k1*x1*u',
        'x2': '-k3*x2 - kdeg*x2 - a2*x2*x10 + t1*x4 - a3*x2*x13 + t2*x5 + (k1*x1 - k2*x2*x8)*u',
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
    },
    {'y1': 'x7', 'y2': 'x10 + x13', 'y3': 'x9', 'y4': 'x1 + x2 + x3', 'y5': 'x2', 'y6': 'x12'},
    trafo={
        'x1': 'x01',
        'x2': '0',
        'x3': '0',
        'x4': '0',
        'x5': '0',
        'x6': 'x06',
        'x7': 'x07',
        'x8': 'x08',
        'x9': 'x09',
        'x10': 'x010',
        'x11': 'x011',
        'x12': 'x012',
        'x13': 'NF',
        'x14': 'x014',
        'x15': 'x015',
    },
    known_inputs=['u'],
    fixed=['x01', 'x06', 'x07', 'x08', 'x09', 'x010', 'x011', 'x012', 'NF', 'x014', 'x015'],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
