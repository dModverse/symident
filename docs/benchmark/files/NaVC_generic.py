import symident as si

m = si.Model(
    {
        'm': 'am*exp((v - 80)/kam)*(1 - m) - bm*exp(-(v - 80)/kbm)*m',
        'h': 'ah*exp(-(v - 80)/kah)*(1 - h) - bh*exp((v - 80)/kbh)*h',
    },
    {'y1': 'gNa*m^3*h*(v - 80 - ENa)'},
    known_inputs=['v'],
    positive=['gNa', 'am', 'bm', 'kam', 'kbm', 'ah', 'bh', 'kah', 'kbh', 'm', 'h'],
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
