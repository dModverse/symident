import symident as si

m = si.Model(
    {
        'ps1': 'k1*(s1t - ps1)*(kb + u)*KK1^n1/(KK1^n1 + ps3^n1) - k2*ps1',
        'ps2': 'k3*(s2t - ps2)*ps1*(1 + alpha*ps3^n2/(KK2^n2 + ps3^n2)) - k4*ps2',
        'ps3': 'k5*(s3t - ps3)*ps2 - k6*ps3',
        'u': '0',
    },
    {'y1': 'sc1*ps1', 'y2': 'sc2*ps2', 'y3': 'sc3*ps3'},
    conditions={'rows': ['dose1', 'dose2'], 'cols': {'dose': [1, 10]}},
    events=[{'var': 'u', 'time': 0, 'value': 'dose', 'method': 'replace'}],
    inputs=['u'],
    equilibrate=True,
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
