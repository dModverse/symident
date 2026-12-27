import symident as si

m = si.Model(
    {'x1': '-(k12 + k1e)*x1 + k21*x2 + b*u', 'x2': 'k12*x1 - k21*x2'},
    {'y1': 'x1'},
    unknown_inputs=['u'],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
