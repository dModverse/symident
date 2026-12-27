import symident as si

m = si.Model(
    {
        'mx': '-176/(1 + alpha^2)*(((my)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mx)*(0) - (my)*(1)) + Bext + Bk*mz) - (mz)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mz)*(1) - (mx)*(0)) + Bin*my)) + alpha*((my)*(((mx)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mz)*(1) - (mx)*(0)) + Bin*my) - (my)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((my)*(0) - (mz)*(0)) + (aperp)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))^2))) - (mz)*(((mz)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((my)*(0) - (mz)*(0)) + (aperp)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))^2) - (mx)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mx)*(0) - (my)*(1)) + Bext + Bk*mz)))))',
        'my': '-176/(1 + alpha^2)*(((mz)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((my)*(0) - (mz)*(0)) + (aperp)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))^2) - (mx)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mx)*(0) - (my)*(1)) + Bext + Bk*mz)) + alpha*((mz)*(((my)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mx)*(0) - (my)*(1)) + Bext + Bk*mz) - (mz)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mz)*(1) - (mx)*(0)) + Bin*my))) - (mx)*(((mx)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mz)*(1) - (mx)*(0)) + Bin*my) - (my)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((my)*(0) - (mz)*(0)) + (aperp)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))^2)))))',
        'mz': '-176/(1 + alpha^2)*(((mx)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mz)*(1) - (mx)*(0)) + Bin*my) - (my)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((my)*(0) - (mz)*(0)) + (aperp)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))^2)) + alpha*((mx)*(((mz)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((my)*(0) - (mz)*(0)) + (aperp)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))^2) - (mx)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mx)*(0) - (my)*(1)) + Bext + Bk*mz))) - (my)*(((my)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mx)*(0) - (my)*(1)) + Bext + Bk*mz) - (mz)*((apar)*(J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2))*((mz)*(1) - (mx)*(0)) + Bin*my)))))',
    },
    {'y1': 'J*(RP + dR*(1 - mx)/2)/(1 + J*s*(1 - mx)/2)'},
    known_inputs=['J'],
    fixed=['Bext'],
    positive=['alpha', 'apar', 'RP', 'dR', 's'],
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
