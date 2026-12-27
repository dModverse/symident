import symident as si

m = si.Model(
    {
        'mx': '-176/(1 + alpha^2)*(((my)*((Bk)*mz + Bz + J*(BDL + BDL2*(mx^2 + my^2))*((mx)*(1) - (my)*(0))) - (mz)*(By + J*(BFL) + J*(BDL + BDL2*(mx^2 + my^2))*((mz)*(0) - (mx)*(0)))) + alpha*((my)*(((mx)*(By + J*(BFL) + J*(BDL + BDL2*(mx^2 + my^2))*((mz)*(0) - (mx)*(0))) - (my)*(Bx + J*(BDL + BDL2*(mx^2 + my^2))*((my)*(0) - (mz)*(1))))) - (mz)*(((mz)*(Bx + J*(BDL + BDL2*(mx^2 + my^2))*((my)*(0) - (mz)*(1))) - (mx)*((Bk)*mz + Bz + J*(BDL + BDL2*(mx^2 + my^2))*((mx)*(1) - (my)*(0)))))))',
        'my': '-176/(1 + alpha^2)*(((mz)*(Bx + J*(BDL + BDL2*(mx^2 + my^2))*((my)*(0) - (mz)*(1))) - (mx)*((Bk)*mz + Bz + J*(BDL + BDL2*(mx^2 + my^2))*((mx)*(1) - (my)*(0)))) + alpha*((mz)*(((my)*((Bk)*mz + Bz + J*(BDL + BDL2*(mx^2 + my^2))*((mx)*(1) - (my)*(0))) - (mz)*(By + J*(BFL) + J*(BDL + BDL2*(mx^2 + my^2))*((mz)*(0) - (mx)*(0))))) - (mx)*(((mx)*(By + J*(BFL) + J*(BDL + BDL2*(mx^2 + my^2))*((mz)*(0) - (mx)*(0))) - (my)*(Bx + J*(BDL + BDL2*(mx^2 + my^2))*((my)*(0) - (mz)*(1)))))))',
        'mz': '-176/(1 + alpha^2)*(((mx)*(By + J*(BFL) + J*(BDL + BDL2*(mx^2 + my^2))*((mz)*(0) - (mx)*(0))) - (my)*(Bx + J*(BDL + BDL2*(mx^2 + my^2))*((my)*(0) - (mz)*(1)))) + alpha*((mx)*(((mz)*(Bx + J*(BDL + BDL2*(mx^2 + my^2))*((my)*(0) - (mz)*(1))) - (mx)*((Bk)*mz + Bz + J*(BDL + BDL2*(mx^2 + my^2))*((mx)*(1) - (my)*(0))))) - (my)*(((my)*((Bk)*mz + Bz + J*(BDL + BDL2*(mx^2 + my^2))*((mx)*(1) - (my)*(0))) - (mz)*(By + J*(BFL) + J*(BDL + BDL2*(mx^2 + my^2))*((mz)*(0) - (mx)*(0)))))))',
    },
    {'y1': 'RAHE*mz + 2*RPHE*mx*my'},
    known_inputs=['J'],
    fixed=['Bx', 'By', 'Bz'],
    positive=['alpha'],
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
