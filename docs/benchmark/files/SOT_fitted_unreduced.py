import symident as si

m = si.Model(
    {
        'mx': '-176/(1 + alpha^2)*(((my)*((2*Ku/Ms - 4*314159/1000000*Ms)*mz + Bz + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((mx)*(1) - (my)*(0))) - (mz)*(By + J*(thFL/(Ms*tF)) + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((mz)*(0) - (mx)*(0)))) + alpha*((my)*(((mx)*(By + J*(thFL/(Ms*tF)) + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((mz)*(0) - (mx)*(0))) - (my)*(Bx + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((my)*(0) - (mz)*(1))))) - (mz)*(((mz)*(Bx + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((my)*(0) - (mz)*(1))) - (mx)*((2*Ku/Ms - 4*314159/1000000*Ms)*mz + Bz + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((mx)*(1) - (my)*(0)))))))',
        'my': '-176/(1 + alpha^2)*(((mz)*(Bx + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((my)*(0) - (mz)*(1))) - (mx)*((2*Ku/Ms - 4*314159/1000000*Ms)*mz + Bz + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((mx)*(1) - (my)*(0)))) + alpha*((mz)*(((my)*((2*Ku/Ms - 4*314159/1000000*Ms)*mz + Bz + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((mx)*(1) - (my)*(0))) - (mz)*(By + J*(thFL/(Ms*tF)) + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((mz)*(0) - (mx)*(0))))) - (mx)*(((mx)*(By + J*(thFL/(Ms*tF)) + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((mz)*(0) - (mx)*(0))) - (my)*(Bx + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((my)*(0) - (mz)*(1)))))))',
        'mz': '-176/(1 + alpha^2)*(((mx)*(By + J*(thFL/(Ms*tF)) + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((mz)*(0) - (mx)*(0))) - (my)*(Bx + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((my)*(0) - (mz)*(1)))) + alpha*((mx)*(((mz)*(Bx + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((my)*(0) - (mz)*(1))) - (mx)*((2*Ku/Ms - 4*314159/1000000*Ms)*mz + Bz + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((mx)*(1) - (my)*(0))))) - (my)*(((my)*((2*Ku/Ms - 4*314159/1000000*Ms)*mz + Bz + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((mx)*(1) - (my)*(0))) - (mz)*(By + J*(thFL/(Ms*tF)) + J*(thSH/(Ms*tF) + thSH2/(Ms*tF)*(mx^2 + my^2))*((mz)*(0) - (mx)*(0)))))))',
        'J': '0',
    },
    {'y1': 'G*(RAHE*mz + 2*RPHE*mx*my) + offs'},
    trafo={'mx': '0', 'my': '0', 'mz': '1', 'J': '0'},
    conditions={
        'rows': ['x+', 'x-', 'y+', 'y-', 'xx', 'yy'],
        'cols': {
            'Jdc': [1, -1, 1, -1, 1, 1],
            'Bx': ['1/10', '1/10', 0, 0, '2/5', 0],
            'By': [0, 0, '1/10', '1/10', 0, '2/5'],
            'Bz': ['1/100', '1/100', '1/100', '1/100', '1/100', '1/100'],
        },
    },
    events=[{'var': 'J', 'time': 0, 'value': 'Jdc', 'method': 'replace'}],
    inputs=['J'],
    fixed=['Bx', 'By', 'Bz'],
    positive=['alpha', 'Ku', 'Ms', 'tF', 'G'],
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
