# %% Heating values per kilogram of primary fuel
# Habib Hamam, MIT. Python 3.9+. Source for rows and reaction numbers:
# Pashchenko, PECS 118, 101311. Gas data from NIST Chemistry WebBook SRD 69.
from math import isclose, log
H2,CO=241.826,393.51-110.53  # positive combustion energies, kJ/mol, gaseous water
# name, grams of fuel per reaction, n_H2, n_CO, inlet LHV, enthalpy, printed LHV, printed ratio
rows=[
 ('methane + steam',16.04246,3,1,50.009,206.1,62.854,1.2568),
 ('methane + CO2',16.04246,2,2,50.009,247.3,65.410,1.3070),
 ('methanol',32.04186,2,1,19.930,91.0,22.772,1.1426),
 ('methanol + steam',32.04186,3,0,19.930,49.7,21.348,1.0711),
 ('ammonia (two moles)',34.06104,3,0,18.600,91.8,22.325,1.2003)]
values=[]
for name,m,h,c,f,dh,p,eta in rows:
    v=(h*H2+c*CO)/m
    values.append(v)
    print(name, 'printed / products / inlet plus listed heat (MJ/kg) / product ratio / printed ratio')
    print('  ',*[round(a,6) for a in (p,v,f+dh/m,v/f,eta)])
assert [round(v,3) for v in values]==[62.862,65.427,23.926,22.642,21.299]
print('Ammonia relative discrepancies in gain and total (%)',
      100*((p-f)/(v-f)-1),100*(p/v-1))
# %% Two paths for the same water-gas shift
# Difference between combustible products, kJ per mole of fuel.
for i,j in [(1,0),(2,3)]:
    m=rows[i][1]
    assert isclose(m*(values[i]-values[j]),CO-H2)
    print('Rows',i+1,j+1,'printed gap, product gap, printed enthalpy difference',
          m*(rows[i][6]-rows[j][6]),CO-H2,rows[i][5]-rows[j][5])
gap=(rows[2][6]-rows[3][6])*rows[2][1]
print('Methanol gap discrepancy, kJ/mol and relative %',gap-(CO-H2),100*(gap/(CO-H2)-1))
assert abs(gap-(CO-H2))>0.001*rows[2][1]
# %% Stoichiometry and reaction enthalpies
# Columns CH4, H2O, CO, H2, CO2, C. Products positive.
atoms=[(1,4,0),(0,2,1),(1,0,1),(0,2,0),(1,0,2),(1,0,0)]
def residual(r):
    return tuple(sum(x*y for x,y in zip(r,element)) for element in zip(*atoms))
def diff(a,b):
    return tuple(x-y for x,y in zip(a,b))
r1=(-1,-1,1,3,0,0)
r2=(0,-1,-1,1,1,0)
r4=(-1,0,0,2,0,1)
r6=diff(r4,r1)
r7=diff(r6,r2)
assert r6==(0,1,-1,-1,0,1) and r7==(0,2,0,-2,-1,1)
assert all(residual(r)==(0,0,0) for r in [r1,r2,r4,r6,r7])
h6=74.8-206.1
h7=h6-(-41.1)
print('Rows 6 and 7 by Hess law (kJ/mol)',round(h6,3),round(h7,3))
print('Formation enthalpy check',-H2+110.53,393.51-2*H2)
print('Equation 12 residual C,H,O',residual((1,2,-1,-3,0,0)))
assert residual((1,2,-1,-3,0,0))==(0,2,1)
assert residual((1,1,-1,-3,0,0))==(0,0,0)
# %% Forward equilibrium constants and reciprocal tests
# Dimensionless illustrative values, not equilibrium data for a reactor.
for K in (.25,.5,1,2,4):
    for Q in (.125,.25,.5,1,2,4,8):
        assert (log(Q/K)>0)==(1/Q<1/K)
print('At K=4, Q=2, forward Gibbs energy / RT:',log(2/4))
assert 1/2 < 4 and not 1/2 < 1/4
# %% Exergy balance and comparison with reference 97
# Simplified PECS balance and the distinct temperature ratio in Fuel Eq. 11.
def factors(ts=973,tf=2573,t0=298,duty=4.99):
    if not (ts>t0>0 and tf>t0 and duty>0):
        raise ValueError('Use positive heat and absolute temperatures above ambient')
    bq=duty*(1-t0/ts)
    return bq,duty*(1-t0/tf)/bq
bq,k=factors()
print('Heat exergy MJ/kg, temperature ratio, implied destruction fraction',bq,k,1-k)
assert round(k,5)==1.27453 and factors(973,973)[1]==1
# Standard chemical exergies (Model II, Moran and Shapiro, 5th ed., A-26).
gain=1.5*236.10+.5*.72-337.90+.008314462618*298.15*(1.5*log(.75)+.5*log(.25))
print('Ideal full conversion reference, kJ/mol and ratio',gain,gain/17.03052/bq)
assert round(gain/17.03052/bq,5)==.23445
print('All checks passed.')
