import symident as si

m = si.Model(
    {
        'x1': 'a1*(x2 - x1) - (ka*n*x1)/(kc*ka + kc*x3 + ka*x1)',
        'x2': 'a2*(x1 - x2)',
        'x3': 'b1*(x4 - x3) - (kc*n*x3)/(kc*ka + kc*x3 + ka*x1)',
        'x4': 'b2*(x3 - x4)',
    },
    {'y1': 'x1'},
    trafo={'x1': 'dose', 'x2': '0', 'x3': '0', 'x4': '0'},
    conditions={'rows': ['dose1', 'dose2'], 'cols': {'dose': [1, 4]}},
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
