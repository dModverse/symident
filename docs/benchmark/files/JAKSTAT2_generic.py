import symident as si

m = si.Model(
    {
        'EpoRJAK2': 'JAK2EpoRDeaSHP1/init_SHP1*SHP1Act*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2) - Epo*EpoRJAK2*JAK2ActEpo/(SOCS3*SOCS3Inh/SOCS3Eqc + 1)',
        'EpoRpJAK2': 'Epo*EpoRJAK2*JAK2ActEpo/(SOCS3*SOCS3Inh/SOCS3Eqc + 1) - EpoRpJAK2*EpoRActJAK2/(SOCS3*SOCS3Inh/SOCS3Eqc + 1) - 3*EpoRpJAK2*EpoRActJAK2/((EpoRCISInh*EpoRJAK2_CIS + 1)*(SOCS3*SOCS3Inh/SOCS3Eqc + 1)) - EpoRpJAK2*JAK2EpoRDeaSHP1/init_SHP1*SHP1Act',
        'p1EpoRpJAK2': 'EpoRpJAK2*EpoRActJAK2/(SOCS3*SOCS3Inh/SOCS3Eqc + 1) - JAK2EpoRDeaSHP1/init_SHP1*SHP1Act*p1EpoRpJAK2 - 3*EpoRActJAK2*p1EpoRpJAK2/((EpoRCISInh*EpoRJAK2_CIS + 1)*(SOCS3*SOCS3Inh/SOCS3Eqc + 1))',
        'p2EpoRpJAK2': '3*EpoRpJAK2*EpoRActJAK2/((EpoRCISInh*EpoRJAK2_CIS + 1)*(SOCS3*SOCS3Inh/SOCS3Eqc + 1)) - EpoRActJAK2*p2EpoRpJAK2/(SOCS3*SOCS3Inh/SOCS3Eqc + 1) - JAK2EpoRDeaSHP1/init_SHP1*SHP1Act*p2EpoRpJAK2',
        'p12EpoRpJAK2': 'EpoRActJAK2*p2EpoRpJAK2/(SOCS3*SOCS3Inh/SOCS3Eqc + 1) - JAK2EpoRDeaSHP1/init_SHP1*SHP1Act*p12EpoRpJAK2 + 3*EpoRActJAK2*p1EpoRpJAK2/((EpoRCISInh*EpoRJAK2_CIS + 1)*(SOCS3*SOCS3Inh/SOCS3Eqc + 1))',
        'EpoRJAK2_CIS': '-EpoRJAK2_CIS*EpoRCISRemove/init_EpoRJAK2*(p12EpoRpJAK2 + p1EpoRpJAK2)',
        'SHP1': 'SHP1Dea*SHP1Act - SHP1*SHP1ActEpoR/init_EpoRJAK2*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)',
        'SHP1Act': 'SHP1*SHP1ActEpoR/init_EpoRJAK2*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2) - SHP1Dea*SHP1Act',
        'STAT5': 'STAT5Exp*npSTAT5*(275/1000)/(4/10) - STAT5*STAT5ActJAK2/init_EpoRJAK2*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)/(SOCS3*SOCS3Inh/SOCS3Eqc + 1) - STAT5*STAT5ActEpoR/init_EpoRJAK2^2*(p12EpoRpJAK2 + p1EpoRpJAK2)^2/((CIS*CISInh/CISEqc + 1)*(SOCS3*SOCS3Inh/SOCS3Eqc + 1))',
        'pSTAT5': 'STAT5*STAT5ActJAK2/init_EpoRJAK2*(EpoRpJAK2 + p12EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2)/(SOCS3*SOCS3Inh/SOCS3Eqc + 1) - STAT5Imp*pSTAT5 + STAT5*STAT5ActEpoR/init_EpoRJAK2^2*(p12EpoRpJAK2 + p1EpoRpJAK2)^2/((CIS*CISInh/CISEqc + 1)*(SOCS3*SOCS3Inh/SOCS3Eqc + 1))',
        'npSTAT5': 'STAT5Imp*(4/10)*pSTAT5/(275/1000) - STAT5Exp*npSTAT5',
        'CISnRNA1': '-CISnRNA1*CISRNADelay - CISRNATurn*npSTAT5*(ActD - 1)/init_STAT5',
        'CISnRNA2': 'CISRNADelay*(CISnRNA1 - CISnRNA2)',
        'CISnRNA3': 'CISRNADelay*(CISnRNA2 - CISnRNA3)',
        'CISnRNA4': 'CISRNADelay*(CISnRNA3 - CISnRNA4)',
        'CISnRNA5': 'CISRNADelay*(CISnRNA4 - CISnRNA5)',
        'CISRNA': 'CISnRNA5*CISRNADelay*(275/1000)/(4/10) - CISRNA*CISRNATurn',
        'CIS': 'CISRNA*CISEqc*CISTurn - CIS*CISTurn + CISoe*CISTurn*CISEqcOE*CISEqc',
        'SOCS3nRNA1': '-SOCS3nRNA1*SOCS3RNADelay - SOCS3RNATurn*npSTAT5*(ActD - 1)/init_STAT5',
        'SOCS3nRNA2': 'SOCS3RNADelay*(SOCS3nRNA1 - SOCS3nRNA2)',
        'SOCS3nRNA3': 'SOCS3RNADelay*(SOCS3nRNA2 - SOCS3nRNA3)',
        'SOCS3nRNA4': 'SOCS3RNADelay*(SOCS3nRNA3 - SOCS3nRNA4)',
        'SOCS3nRNA5': 'SOCS3RNADelay*(SOCS3nRNA4 - SOCS3nRNA5)',
        'SOCS3RNA': 'SOCS3nRNA5*SOCS3RNADelay*(275/1000)/(4/10) - SOCS3RNA*SOCS3RNATurn',
        'SOCS3': 'SOCS3RNA*SOCS3Eqc*SOCS3Turn - SOCS3*SOCS3Turn + SOCS3oe*SOCS3Turn*SOCS3EqcOE*SOCS3Eqc',
    },
    {
        'y1': '2*(EpoRpJAK2 + p1EpoRpJAK2 + p2EpoRpJAK2 + p12EpoRpJAK2)/init_EpoRJAK2',
        'y2': '16*(p1EpoRpJAK2 + p2EpoRpJAK2 + p12EpoRpJAK2)/init_EpoRJAK2',
        'y3': 'SOCS3/SOCS3Eqc',
        'y4': '(STAT5 + pSTAT5)/init_STAT5',
        'y5': 'pSTAT5/init_STAT5',
        'y6': 'STAT5',
        'y7': 'SHP1 + SHP1Act',
        'y8': 'CIS',
        'y9': 'SOCS3',
        'y10': '100*pSTAT5/(pSTAT5 + STAT5)',
        'y11': 'SOCS3RNA',
        'y12': 'CISRNA',
        'y13': '(SHP1 + SHP1Act)*(1 + SHP1oe*SHP1ProOE)/init_SHP1',
        'y14': 'CIS/CISEqc',
    },
    known_inputs=['ActD', 'CISoe', 'SOCS3oe', 'SHP1oe', 'Epo'],
    positive=True,
)
res = si.detect(m, reconstruct=True)
print(res)
if not res.identifiable:
    print(res.reduce())
