import pandas as pd,numpy as np,itertools
def analyse():
 g=pd.read_csv('grid.csv');x=pd.read_csv('extended.csv')
 assert x.peak.min()>0 and x.residual.max()<.0005
 keys=['method','rotation','ell','amplitude','sign']
 names=['20 I','20 II','80 I','80 II']
 pairs=[('3-1','5-1'),('3-2','5-2'),('4-1','2-1'),('4-2','2-2')]
 rows=[];shares=[];deltas=[];comparison=[];fine=[];base=None
 for n,r in [(41,28),(41,56),(61,28),(61,56),(81,56)]:
  source=g if (n,r)==(41,28) else x
  z=source[(source.n==n)&(source.steps==r)]
  if len(z)!=(64 if n==81 else 1152):
   print('unfinished',n,r,len(z));continue
  p=z.pivot(index=keys,columns='id',values='peak').sort_index()
  assert not p.isna().any().any()
  y=pd.DataFrame({name:p[t]-p[w] for name,(t,w) in zip(names,pairs)})
  if base is None:base=y;bp=p
  ref=base.loc[y.index];d=y-ref
  rev=lambda Y:Y.xs(-1,level='sign')*Y.xs(1,level='sign')<0
  b=rev(y);b0=rev(ref)
  deltas.append(y.reset_index().assign(n=n,steps=r))
  dr=((p-bp.loc[p.index])/bp.loc[p.index]).abs().to_numpy()
  comparison.append([n,r,len(z),b.size,b.values.sum(),(b&b0).values.sum(),(b0&~b).values.sum(),(~b0&b).values.sum(),(y*ref<0).values.sum(),np.abs(d.values).max(),np.median(dr)*100,dr.max()*100,z.iterations.max()])
  for key in names:
   rows.append([n,r,key,b[key].sum(),(b0[key]!=b[key]).sum(),(y[key]*ref[key]<0).sum(),abs(d[key]).max()])
  if n==81:continue
  parts={}
  for k in range(1,6):
   for j in itertools.combinations(keys,k):
    parts[j]=y.groupby(level=list(j)).mean().var(ddof=0)/y.var(ddof=0)-sum(v for e,v in parts.items() if set(e)<set(j))
  assert np.allclose(sum(parts.values()),1)
  for j,v in parts.items():shares.append([n,r,'*'.join(j),*v])
 pd.DataFrame(comparison,columns='n steps jobs tested reversed kept lost gained changed_sign max_delta_shift medianPeakPct maxPeakPct maxIterations'.split()).to_csv('stability.csv',index=False)
 pd.DataFrame(rows,columns='n steps pair reversals changed_reversal changed_sign max_change'.split()).to_csv('byview.csv',index=False)
 pd.DataFrame(shares,columns=['n','steps','component',*names]).to_csv('components.csv',index=False)
 pd.concat(deltas).to_csv('allcontrasts.csv',index=False)
 y=pd.concat(deltas);m=y.query('n<81').set_index(keys+['n','steps'])[names]
 u=m.xs(-1,level='sign')*m.xs(1,level='sign')<0
 stable=u.groupby(level=keys[:-1]).sum()
 print('Distribution, reversals across designs',np.unique(stable,return_counts=True))
 stable.to_csv('persistent.csv')
 print(pd.read_csv('stability.csv').to_string(index=False))
 print(pd.read_csv('components.csv').query('component=="rotation*sign"'))
if __name__=='__main__':analyse()
