import symident as si

m = si.Model(
    {
        'S': 'mu - bi*S*I - bw*S*W - mu*S + a*R',
        'I': 'bw*S*W + bi*S*I - (gam + mu)*I',
        'W': 'xi*(I - W)',
        'R': 'gam*I - (mu + a)*R',
    },
    {'y1': 'k*I', 'y2': 'S + I + R'},
    trafo={'S': '1 - init_I', 'I': 'init_I', 'R': '0'},
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
