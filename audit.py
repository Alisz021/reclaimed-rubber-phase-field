from plane import *
import pandas as pd
def gradcheck():
 rng=np.random.default_rng(515);n=9;N=n*n;G=mapping('4-1',n,.45);o=np.empty((128,6))
 for B in (0,.35):
  x=rng.uniform(-.002,.002,3*N);x[2*N:]+=.015;g=x.copy();err=[]
  lib(n,B,G,x,g,o)
  for _ in range(10):
   v=rng.normal(size=len(g));v/=np.linalg.norm(v)
   df=(lib(n,B,G,x+1e-6*v,g.copy(),o)-lib(n,B,G,x-1e-6*v,g.copy(),o))/2e-6
   err.append(abs(df-g@v))
  print('directional derivative',B,max(err));assert max(err)<1e-8
def fem():
 gradcheck();rows=[];curves=[]
 for f in sorted(Path('states').glob('*.npz')):
  t,n,B,s,c,r=f.stem.split('_');n=int(n);B=float(B);z=np.load(f);h=z['history'];x=z['x'];o=z['fields']
  assert np.all(np.isfinite(h)) and (np.diff(x[:,2],axis=0)>=-1e-10).all() and h[:,4].min()>0
  i=h[:,1].argmax();U,P,E,S=h[:,:4].T;work=np.r_[0,np.cumsum((P[1:]+P[:-1])*np.diff(U)/2)]
  gap=work-(E+S-S[0]);y=[t,n,B,int(s),int(c),int(r)]
  for k,v in enumerate(h):curves.append([*y,*v,work[k],gap[k]])
  if t=='flat':
   L=1+U;W=((1-B)*(L**2+2/L-3)+B*(2*L+L**-2-3))/2
   ref=((1/(1+2*W*.0625/.014))**2+1e-6)*((1-B)*(L-L**-2)+B*(1-L**-3))
   print('flat',B,abs(P[:i+1]-ref[:i+1]).max(),i)
  rows.append([*y,P[i],U[i],gap[i]/work[i],gap[i+1]/work[i+1] if i+1<len(h) else np.nan,h[:,4].min(),h[:,5].max(),h[:,6].max()])
 cols='id n B sign grip steps '.split()
 pd.DataFrame(curves,columns=cols+'U reaction elastic surface minJ projected iterations work gap'.split()).to_csv('curves.csv',index=False)
 df=pd.DataFrame(rows,columns=cols+'peak Upeak gapPeak gapNext minJ projected iterations'.split());df.to_csv('fem.csv',index=False)
 print(df.iloc[:,8:].agg(['min','max']))
 a=df[df.id!='flat'].pivot(index=cols[1:],columns='id',values='peak')
 b=pd.DataFrame({t:a[t]-a[w] for t,w in zip(tags[::2],tags[1::2])})
 print(b.round(6));b.to_csv('pairs.csv')
def gridcheck():
 df=pd.read_csv('grid.csv');assert len(df)==1216 and df.residual.max()<.0005
 keys=list(df.columns[1:8]);a=df.pivot(index=keys,columns='id',values='peak')
 b=pd.DataFrame({t:a[t]-a[w] for t,w in zip(tags[::2],tags[1::2])});b.to_csv('contrasts.csv')
 full=b.loc[41,28];s=full.unstack('sign');rev=full.xs(-1,level='sign')*full.xs(1,level='sign')<0
 print(rev.sum(),rev.sum().sum(),full.min(),full.max())
 print(b.xs((0,0,.0625,.45),level=keys[2:6]).round(6))
 v=full.var(ddof=0);shares={}
 for k in range(1,6):
  for key in it.combinations(keys[2:],k):
   shares[key]=full.groupby(level=list(key)).mean().var(ddof=0)/v-sum(val for e,val in shares.items() if set(e)<set(key))
 w=pd.DataFrame({'*'.join(k):v for k,v in shares.items()}).T
 assert np.allclose(w.sum(),1)
 w.to_csv('shares.csv');print(w.iloc[:5],w.loc['rotation*sign'])
 ref=pd.read_csv('runs.csv')[:10].set_index('id')
 for key,name in [(-1,'weak'),(1,'strong')]:assert np.allclose(a.loc[(41,28,0,0,.0625,.45,key)],ref.loc[a.columns,name],rtol=1e-10)
if __name__=='__main__':
 fem()
 if len(pd.read_csv('grid.csv'))==1216:gridcheck()
