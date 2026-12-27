import symident as si

m = si.Model(
    {
        'mx': '-176/(1 + alpha^2)*(((my)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mx)*(0) - (my)*(1)) + Bext + (2*Ku/Ms - 4*314159/1000000*Ms)*mz) - (mz)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mz)*(1) - (mx)*(0)) + Bin*my)) + alpha*((my)*(((mx)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mz)*(1) - (mx)*(0)) + Bin*my) - (my)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((my)*(0) - (mz)*(0)) + (etaF/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))^2))) - (mz)*(((mz)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((my)*(0) - (mz)*(0)) + (etaF/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))^2) - (mx)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mx)*(0) - (my)*(1)) + Bext + (2*Ku/Ms - 4*314159/1000000*Ms)*mz)))))',
        'my': '-176/(1 + alpha^2)*(((mz)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((my)*(0) - (mz)*(0)) + (etaF/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))^2) - (mx)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mx)*(0) - (my)*(1)) + Bext + (2*Ku/Ms - 4*314159/1000000*Ms)*mz)) + alpha*((mz)*(((my)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mx)*(0) - (my)*(1)) + Bext + (2*Ku/Ms - 4*314159/1000000*Ms)*mz) - (mz)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mz)*(1) - (mx)*(0)) + Bin*my))) - (mx)*(((mx)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mz)*(1) - (mx)*(0)) + Bin*my) - (my)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((my)*(0) - (mz)*(0)) + (etaF/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))^2)))))',
        'mz': '-176/(1 + alpha^2)*(((mx)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mz)*(1) - (mx)*(0)) + Bin*my) - (my)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((my)*(0) - (mz)*(0)) + (etaF/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))^2)) + alpha*((mx)*(((mz)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((my)*(0) - (mz)*(0)) + (etaF/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))^2) - (mx)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mx)*(0) - (my)*(1)) + Bext + (2*Ku/Ms - 4*314159/1000000*Ms)*mz))) - (my)*(((my)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mx)*(0) - (my)*(1)) + Bext + (2*Ku/Ms - 4*314159/1000000*Ms)*mz) - (mz)*((eta/(Ms*vol))*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mz)*(1) - (mx)*(0)) + Bin*my)))))',
        'J': '0',
    },
    {'y1': 'G*J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2)'},
    trafo={'mx': 'cos(th0)', 'my': '0', 'mz': 'sin(th0)', 'J': '0'},
    conditions={
        'rows': ['J0', 'J1', 'J2', 'J3', 'J4', 'J5', 'J6', 'J7'],
        'cols': {
            'Jdc': ['1/2', '1', '3/2', '2', '1/2', '1', '3/2', '2'],
            'Bext': ['3/100', '3/100', '3/100', '3/100', '7/1000', '7/1000', '7/1000', '7/1000'],
        },
    },
    events=[{'var': 'J', 'time': 0, 'value': 'Jdc', 'method': 'replace'}],
    inputs=['J'],
    fixed=['Bext'],
    positive=['alpha', 'apar', 'RP', 'dR', 's', 'eta', 'Ms', 'vol', 'Ku', 'G'],
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
