import symident as si

m = si.Model(
    {
        'm': 'am*exp(V0/kam)*(1 - m) - bm*exp(-V0/kbm)*m',
        'h': 'ah*exp(-V0/kah)*(1 - h) - bh*exp(V0/kbh)*h',
        'n0': 'an*exp(V0/kan)*(1 - n0) - bn*exp(-V0/kbn)*n0',
        'V0': '(Iapp - gNa*m^3*h*(V0 - ENa) - gK*n0^4*(V0 - EK) - gL*(V0 - EL) + gc*(V1 - V0))/C',
        'n1': 'aD*exp(V1/kaD)*(1 - n1) - bD*exp(-V1/kbD)*n1',
        'V1': '(-gKd1*n1^4*(V1 - EK) - gLd1*(V1 - EL) + gc*(V0 - V1))/C',
        'Iapp': '0',
    },
    {'y0': 'V0 + Vlj', 'y1': 'sd*V1 + od'},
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
        'gc',
        'sd',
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
        'aD',
        'kaD',
        'bD',
        'kbD',
        'gKd1',
        'gLd1',
        'm',
        'h',
        'n0',
        'n1',
        'Iapp',
    ],
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
