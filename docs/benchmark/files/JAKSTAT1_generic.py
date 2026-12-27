import symident as si

m = si.Model(
    {
        'x1': '-t1*x1*(2265/1000)*u - t5*x1 + t6*x2',
        'x2': 't5*x1 - t6*x2',
        'x3': 't1*(2265/1000)*u*x1 - t2*x3*((28/10) - x6)',
        'x4': 't2*x3*((28/10) - x6) - t3*x4',
        'x5': 't3*x4 - t4*x5',
        'x6': '-t7*x3*x6/(1 + t13*x1) - t7*x4*x6/(1 + t13*x13) + t8*((28/10) - x6)*91',
        'x8': '-t9*x8*((28/10) - x6) + t10*(165 - x8)*91',
        'x10': 't11*(165 - x8)',
        'x11': '-t12*(2265/1000)*u*x11',
        'x13': 'x10*t14/(t15 + x10) - t16*x13',
    },
    {
        'y1': 'x1 + x3 + x4',
        'y2': 't18*(x3 + x4 + x5 + ((34/100) - x11))',
        'y3': 't19*(x4 + x5)',
        'y4': 't20*((28/10) - x6)',
        'y5': 't21*x10',
        'y6': 't22*x10*t17/t11',
        'y7': 'x13',
        'y8': '165 - x8',
    },
    known_inputs=['u'],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
