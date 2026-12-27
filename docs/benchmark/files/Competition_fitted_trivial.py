import symident as si

m = si.Model(
    {'x1': 'x1*(a1 - b11*log(x1) - b12*log(x2))', 'x2': 'x2*(a2 - b21*log(x1) - b22*log(x2))'},
    {'y1': 'x1'},
    trafo={'x1': 'init_x1', 'x2': 'init_x2'},
    conditions={'rows': ['even', 'skewed'], 'cols': {'init_x1': [1, 1], 'init_x2': [1, '1/10']}},
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
