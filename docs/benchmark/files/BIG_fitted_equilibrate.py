import symident as si

m = si.Model(
    {
        'G': 'u0 - (c + si*II)*G',
        'beta': 'beta*((1/(48*24*60))/(1 + (8/G)^2) - (1/(40*24*60))/(1 + (G/5)^8))',
        'II': 'p1*beta*G^2/(alpha^2 + G^2) - gm*II',
    },
    {'y1': 'G'},
    conditions={'rows': ['dose1', 'dose2'], 'cols': {'dose': [1, 3]}},
    events=[{'var': 'G', 'time': 0, 'value': 'dose', 'method': 'add'}],
    equilibrate=True,
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
