import symident as si

m = si.Model(
    {
        'V': '(Iapp - gNa*m^3*h*(V - ENa) - gK*n^4*(V - EK) - gL*(V - EL))/C',
        'm': 'am*exp(V/kam)*(1 - m) - bm*exp(-V/kbm)*m',
        'h': 'ah*exp(-V/kah)*(1 - h) - bh*exp(V/kbh)*h',
        'n': 'an*exp(V/kan)*(1 - n) - bn*exp(-V/kbn)*n',
        'Iapp': '0',
    },
    {'y1': 'V + Vlj'},
    events=[
        {'var': 'Iapp', 'time': 1, 'value': 10, 'method': 'replace'},
        {'var': 'Iapp', 'time': 6, 'value': 0, 'method': 'replace'},
    ],
    inputs=['Iapp'],
    equilibrate=True,
    positive=[
        'C',
        'gNa',
        'gK',
        'gL',
        'am',
        'bm',
        'kam',
        'kbm',
        'ah',
        'bh',
        'kah',
        'kbh',
        'an',
        'bn',
        'kan',
        'kbn',
        'm',
        'h',
        'n',
        'Iapp',
    ],
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
