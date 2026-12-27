import symident as si

m = si.Model(
    {
        'Tu': 'lam - rho*Tu - eta0*(1 - eff*u)*Tu*V',
        'Ti': 'eta0*(1 - eff*u)*Tu*V - delta*Ti',
        'V': 'N*delta*Ti - c*V',
        'u': '0',
    },
    {'y1': 'V', 'y2': 'Tu + Ti'},
    events=[{'var': 'u', 'time': 0, 'value': 1, 'method': 'replace'}],
    inputs=['u'],
    equilibrate=True,
    positive=True,
)
res = si.detect(m, reconstruct=True, free_initial=['Ti', 'V'])
print(res)
if not res.identifiable:
    print(res.reduce())
