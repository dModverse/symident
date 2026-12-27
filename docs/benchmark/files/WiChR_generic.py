import symident as si

m = si.Model(
    {
        'C1': 'd*qT*O2 - k*P*C1',
        'Cs': 'k*P*C1 - a*(150 - U)*Cs',
        'O1': 'a*(150 - U)*Cs - e*(150 + U)*O1',
        'O2': 'e*(150 + U)*O1 - d*qT*O2',
        'Ki': '-(g1*O1*(U - VT*log((Nae + R1*Ke)/(Nai + R1*Ki)))*R1*(Ki - Ke*w)/((Nai - Nae*w) + R1*(Ki - Ke*w)) + g1*g2r*O2*(U - VT*log((Nae + R2*Ke)/(Nai + R2*Ki)))*R2*(Ki - Ke*w)/((Nai - Nae*w) + R2*(Ki - Ke*w)))*214/15/96485 - (Ki - 110)/6000',
        'Nai': '-(g1*O1*(U - VT*log((Nae + R1*Ke)/(Nai + R1*Ki)))*(Nai - Nae*w)/((Nai - Nae*w) + R1*(Ki - Ke*w)) + g1*g2r*O2*(U - VT*log((Nae + R2*Ke)/(Nai + R2*Ki)))*(Nai - Nae*w)/((Nai - Nae*w) + R2*(Ki - Ke*w)))*214/15/96485 - (Nai - 1)*133/(196*6000)',
    },
    {
        'y1': 'g1*O1*(U - VT*log((Nae + R1*Ke)/(Nai + R1*Ki))) + g1*g2r*O2*(U - VT*log((Nae + R2*Ke)/(Nai + R2*Ki)))',
    },
    known_inputs=['P'],
    fixed=['U', 'VT', 'w', 'Nae', 'Ke', 'qT'],
    positive=[
        'k',
        'a',
        'e',
        'd',
        'g1',
        'g2r',
        'R1',
        'R2',
        'C1',
        'Cs',
        'O1',
        'O2',
        'Ki',
        'Nai',
        'qT',
        'P',
        'VT',
        'Nae',
        'Ke',
        'w',
    ],
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
