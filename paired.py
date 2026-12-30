import pandas as pd,numpy as np
from itertools import product
x=pd.read_csv('runs.csv')
ref=x.iloc[:10].set_index('id')
sub=x.query('method=="gradient" and seed>=101 and seed<=200').sort_values(['id','seed'])
assert len(sub)==1000 and not sub.duplicated(['id','seed']).any()
rows=[];dist={}
for label,t,u in [('20 I','3-1','5-1'),('20 II','3-2','5-2'),('80 I','4-1','2-1'),('80 II','4-2','2-2')]:
 for mode in ['weak','strong']:
  a=sub[sub.id==t][mode].values;b=sub[sub.id==u][mode].values
  obs=ref.loc[t,mode]-ref.loc[u,mode]
  for n in [10,25,50,75,100]:
   delta=np.subtract.outer(a[:n],b[:n]).ravel()
   lo,med,hi=np.quantile(delta,[.025,.5,.975])
   rows.append([label,mode,n,obs,lo,med,hi,100*np.mean(delta<=obs),100*np.mean(delta>0),(obs-delta.mean())/delta.std(),lo<=obs<=hi])
   if n==100:dist[label+' '+mode]=delta
out=pd.DataFrame(rows,columns='pair mode count original low median high percentile positive z inside'.split())
out.to_csv('matched.csv',index=False)
print(out.query('count==100').round(5).to_string(index=False))
np.savez_compressed('distributions.npz',**dist)
