import symident as si

m = si.Model(
    {
        'x1': 'p1*x4 - p3*x1 - p4*(x1^2/(p5 + x1))*(1 + p6*u/(p7 + u))',
        'x2': 'p8 - p9*x2 - p10*(x1*x2/(p11 + x2))*(1 + p12*u/(p13 + u))',
        'x3': 'p14 - p15*x3 - p16*x1*x3*(1 - p18*u)/(p17 + x3)',
        'x4': 'p20 - p21*(1 - p24)*(1 - p25)/(p22^4 + 1) - p20*x4 + p21*x3^4 + (1 + p23*u)*(1 - p24*x1)*(1 - p25*x2)/(p22^4 + x3^4)',
    },
    {'y1': 'x1', 'y2': 'x2', 'y3': 'x3', 'y4': 'x4'},
    known_inputs=['u'],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
