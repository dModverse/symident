import symident as si

m = si.Model(
    {
        'x': 'lm - d*x - beta*x*v',
        'y': 'beta*x*v - a*y',
        'v': 'k*y - u*v',
        'w': 'c*x*y*w - c*q*y*w - b*w',
        'z': 'c*q*y*w - h*z',
    },
    {'y1': 'w', 'y2': 'z'},
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
