import symident as si

m = si.Model(
    {'Tu': 'lam - rho*Tu - eta*Tu*V', 'Ti': 'eta*Tu*V - delta*Ti', 'V': 'N*delta*Ti - c*V'},
    {'y1': 'V', 'y2': 'Tu + Ti'},
    unknown_inputs=['eta'],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
