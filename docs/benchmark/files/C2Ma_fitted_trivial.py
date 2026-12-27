import symident as si

m = si.Model(
    {'x1': '-(k12 + k1e)*x1 + k21*x2 + b*u', 'x2': 'k12*x1 - k21*x2', 'u': '0'},
    {'y1': 'x1'},
    trafo={'x1': '0', 'x2': '0'},
    conditions={'rows': ['dose1', 'dose2'], 'cols': {'dose': [1, 5]}},
    events=[
        {'var': 'u', 'time': 0, 'value': 'dose', 'method': 'replace'},
        {'var': 'u', 'time': 1, 'value': 0, 'method': 'replace'},
    ],
    inputs=['u'],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
