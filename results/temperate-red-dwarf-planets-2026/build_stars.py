import pyarrow.parquet as pq,numpy as np,pandas as pd
d=pq.read_table('tic_mdwarfs.parquet').to_pandas(); print(len(d)); print(d.head(3).T)
for c in d.columns:
  if c not in('GAIA','TWOMASS','objType','disposition'): d[c]=pd.to_numeric(d[c],errors='coerce')
d['MK']=d.Kmag+5*np.log10(d.plx/100)
# Mann+2015 R(MK), Mann+2019 M(MK)
x=d.MK; d['R']=1.9515-0.3520*x+0.01680*x*x
z=x-7.5; d['M']=10**(-0.642-0.208*z-8.43e-4*z**2+7.87e-3*z**3+1.42e-4*z**4-2.13e-4*z**5)
# BCK via Teff from MK (Pecaut-Mamajek-like table)
mk=[6.2,6.6,7.1,7.55,7.93,8.36,9.01,9.32,9.69,9.95,10.3,10.6,11.0]; te=[3400,3300,3200,3100,3050,2930,2810,2680,2570,2450,2400,2300,2200]; bc=[2.68,2.72,2.77,2.82,2.85,2.90,2.97,3.03,3.10,3.13,3.18,3.2,3.22]
d['T']=np.interp(x,mk,te); d['L']=10**(-0.4*(x+np.interp(x,mk,bc)-4.74))
d['rho']=d.M/d.R**3
print(d.disposition.value_counts(dropna=False).head(), d.objType.value_counts().head())
print(d[['plx','e_plx','Tmag','Kmag','MK','R','M','T','L','Teff','rad','mass','contratio']].describe().T)
d.to_pickle('md.pkl')
