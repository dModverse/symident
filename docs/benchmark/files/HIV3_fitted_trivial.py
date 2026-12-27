import symident as si

m = si.Model(
    {
        'x': 'lm - d*x - beta*(1 - eff*u)*x*v',
        'y': 'beta*(1 - eff*u)*x*v - a*y',
        'v': 'k*y - u*v',
        'w': 'c*x*y*w - c*q*y*w - b*w',
        'z': 'c*q*y*w - h*z',
        'u': '0',
    },
    {'y1': 'w', 'y2': 'z'},
    events=[{'var': 'u', 'time': 0, 'value': 1, 'method': 'replace'}],
    inputs=['u'],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
