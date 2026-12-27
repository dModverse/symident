import symident as si

m = si.Model(
    {'x1': '-(k12 + k1e)*x1 + k21*x2 + b*u', 'x2': 'k12*x1 - k21*x2'},
    {'y1': 'x1'},
    trafo={'x1': 'b*u/k1e', 'x2': 'b*k12*u/(k1e*k21)'},
    conditions={'rows': ['dose1', 'dose2'], 'cols': {'dose': [2, 10]}},
    events=[{'var': 'x1', 'time': 0, 'value': 'dose', 'method': 'add'}],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
