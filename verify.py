"""Audit saved tables without invoking the mechanics kernels."""
import pandas as pd,numpy as np
from itertools import product
read=lambda f:pd.read_csv(f+'.csv')
grid=read('grid');extra=read('extended')
assert len(extra)==3520 and len(grid)==1216
pairs={'20 I':('3-1','5-1'),'20 II':('3-2','5-2'),'80 I':('4-1','2-1'),'80 II':('4-2','2-2')}
def near(a,b):np.testing.assert_allclose(a,b,rtol=1.e-8,atol=1.e-10)
totals=[]
for n,r in [(41,28),(41,56),(61,28),(61,56),(81,56)]:
 z=(grid if (n,r)==(41,28) else extra).query('n==@n and steps==@r')
 a=read('allcontrasts').query('n==@n and steps==@r')
 keys='method rotation ell amplitude sign'.split()
 assert z.peak.min()>0 and z.residual.max()<.0005
 assert not z.duplicated(keys+['id']).any()
 summary=read('stability').query('n==@n and steps==@r').iloc[0]
 count=0
 for pair,(s,w) in pairs.items():
  contrast=z[z.id==s].set_index(keys).peak-z[z.id==w].set_index(keys).peak
  near(contrast.sort_index(),a.set_index(keys)[pair].sort_index())
  ab=contrast.unstack('sign');count+=np.sum(np.sign(ab[-1])!=np.sign(ab[1]))
  if n==81:continue
  # Orthogonal two-factor interaction via centered conditional means.
  vals=contrast.groupby(level=['rotation','sign']).mean().unstack().to_numpy()
  h=vals-vals.mean(1,keepdims=True)-vals.mean(0,keepdims=True)+vals.mean()
  co=read('components').query('n==@n and steps==@r').set_index('component')[pair]
  near(co.sum(),1);near((h*h).mean()/np.var(contrast.to_numpy()),co['rotation*sign'])
 assert count==summary.reversed==summary.kept+summary.gained
 totals.append(count)
print('Reversals:',totals)
peaks=read('runs')
for q in read('matched').query('count==100').itertuples():
 s,w=pairs[q.pair]
 arr=[peaks.loc[(peaks.id==t)&(peaks.seed>=101),q.mode].to_numpy() for t in (s,w)]
 dist=np.array([i-j for i,j in product(*arr)])
 assert len(dist)==10000
 near(np.percentile(dist,[2.5,50,97.5]),[q.low,q.median,q.high]);near(100*(dist<=q.original).mean(),q.percentile)
d=read('boundary').set_index(['mode','id','B','sign'])
assert len(d)==112 and d.minJ.min()>0
for key,g in read('extra_curves').groupby(['mode','id','B','sign']):
 u,p=g.U.values,g.reaction.values
 assert np.diff(u).min()>0
 work=np.r_[0,np.cumsum(np.diff(u)*(p[1:]+p[:-1])*.5)]
 near(work,g.work);near(work-(g.elastic+g.surface).values+(g.elastic+g.surface).iloc[0],g.gap)
 near(p.max(),d.loc[key,'peak'])
print('Verified all contrast signs, sign by rotation terms, product ensembles and 112 tensile histories.')
