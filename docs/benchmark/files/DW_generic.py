import symident as si

m = si.Model(
    {
        'q': '(Delta)*(176*((BK)/2*sin(2*phi) + (314159/200000)*((BD) + Bx)*sin(phi)) + alpha*176*(Bz + (314159/200000)*J*(BSL)*cos(phi)))/(1 + alpha^2)',
        'phi': '(176*(Bz + (314159/200000)*J*(BSL)*cos(phi)) - alpha*176*((BK)/2*sin(2*phi) + (314159/200000)*((BD) + Bx)*sin(phi)))/(1 + alpha^2)',
    },
    {'y1': 'q'},
    known_inputs=['J'],
    fixed=['Bz', 'Bx'],
    positive=['alpha', 'Delta'],
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
