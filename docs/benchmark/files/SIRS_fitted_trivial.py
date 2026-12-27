import symident as si

m = si.Model(
    {
        's': 'mu - mu*s - b0*(1 + b1*x1)*i*s + g*r',
        'i': 'b0*(1 + b1*x1)*i*s - (nu + mu)*i',
        'r': 'nu*i - (mu + g)*r',
        'x1': '-M*x2',
        'x2': 'M*x1',
    },
    {'y1': 'rho*i', 'y2': 'r'},
    trafo={'s': 'init_s', 'i': 'init_i', 'r': '1 - init_s - init_i', 'x1': '1', 'x2': '0'},
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
