import symident as si

m = si.Model(
    {
        'q': '(sqrt(A/Ke))*(176*((2*KD/Ms)/2*sin(2*phi) + (314159/200000)*((D/(Ms*sqrt(A/Ke))) + Bx)*sin(phi)) + alpha*176*(Bz + (314159/200000)*J*(thSH/(Ms*tF))*cos(phi)))/(1 + alpha^2)',
        'phi': '(176*(Bz + (314159/200000)*J*(thSH/(Ms*tF))*cos(phi)) - alpha*176*((2*KD/Ms)/2*sin(2*phi) + (314159/200000)*((D/(Ms*sqrt(A/Ke))) + Bx)*sin(phi)))/(1 + alpha^2)',
        'J': '0',
    },
    {'y1': 'cal*q'},
    trafo={'q': '0', 'phi': '0', 'J': '0'},
    conditions={
        'rows': ['H1', 'H2', 'J1', 'J2', 'J1x', 'J1mx'],
        'cols': {
            'Jdc': [0, 0, 1, 2, 1, 1],
            'Bz': ['1/100', '3/100', 0, 0, 0, 0],
            'Bx': [0, 0, 0, 0, '1/10', '-1/10'],
        },
    },
    events=[{'var': 'J', 'time': 0, 'value': 'Jdc', 'method': 'replace'}],
    inputs=['J'],
    fixed=['Bz', 'Bx'],
    positive=['alpha', 'Delta', 'A', 'Ke', 'Ms', 'tF', 'cal'],
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
