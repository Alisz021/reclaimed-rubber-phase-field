from additional import *
import pandas as pd
def gradient():
 rng=np.random.default_rng(42);n=9;N=n*n;G=mapping('4-1',n,.45);o=np.empty((128,6))
 for B in (0,.35):
  x=rng.uniform(-.002,.002,3*N);x[2*N:]+=.015;g=x.copy();err=[]
  mirror(n,B,G,x,g,o)
  for _ in range(10):
   v=rng.normal(size=len(g));v/=np.linalg.norm(v)
   df=(mirror(n,B,G,x+1e-6*v,g.copy(),o)-mirror(n,B,G,x-1e-6*v,g.copy(),o))/2e-6
   err.append(abs(df-g@v))
  print('mirrored derivative error',B,max(err));assert max(err)<1e-8
def evaluate():
 gradient()
 summary=[];curves=[];bands=[]
 for path in sorted(list(Path('extra').glob('*.npz'))+list(Path('states').glob('*_33_*_30.npz'))):
  if path.parent.name=='states':
   t,_,b,s,grip,_=path.stem.split('_');mode=['natural','edge'][int(grip)]
  else:mode,t,b,s,grip=path.stem.split('_')
  z=np.load(path);h=z['history'];x=z['x'];fields=z['fields'];d=x[:,2,:].reshape(len(h),33,33)/.035
  assert np.diff(d,axis=0).min()>=-1e-10 and np.isfinite(h).all() and h[:,4].min()>0 and d.max()<=1.000001
  if int(grip):assert d[:,:int(grip)].max()==0 and d[:,-int(grip):].max()==0
  i=h[:,1].argmax();u,p,e,a=h[:,:4].T;w=np.r_[0,np.cumsum((p[1:]+p[:-1])*np.diff(u)/2)]
  res=w-e-a+e[0]+a[0];rel=res/np.where(w>0,w,1)
  row=[mode,t,float(b),int(s)]
  for k,v in enumerate(h):curves.append(row+list(v)+[w[k],res[k],rel[k]])
  inc=(d[i+1]-d[i]);profile=inc.sum(1);index=profile.argmax()
  start=inc[14:19,8:13].sum()/max(inc.sum(),1.e-30)
  mask=np.zeros_like(inc);mask[:3]=mask[-3:]=1
  bands.append(row+list(profile/profile.sum()))
  summary.append(row+[len(h),u[i],p[i],rel[i],rel[i+1],h[:,4].min(),h[:,5].max(),index,(inc*mask).sum()/inc.sum(),start,np.diff(u).min()])
 cols=['mode','id','B','sign']
 pd.DataFrame(curves,columns=cols+'U reaction elastic surface minJ pg it work gap gapFraction'.split()).to_csv('extra_curves.csv',index=False)
 pd.DataFrame(bands,columns=cols+list(map(str,range(33)))).to_csv('profiles.csv',index=False)
 a=pd.DataFrame(summary,columns=cols+'length extension peak gapPeak gapNext minJ pg row edgeShare tipShare minIncrement'.split())
 a.to_csv('boundary.csv',index=False)
 print(a.groupby('mode').agg({'peak':'count','pg':'max','gapPeak':lambda x:abs(x).max(),'gapNext':lambda x:abs(x).max(),'edgeShare':'median','tipShare':'median'}).to_string())
 v=a.pivot(index=['mode','B','sign'],columns='id',values='peak')
 contrasts=pd.DataFrame({name:v[t]-v[u] for name,t,u in zip(['20 I','20 II','80 I','80 II'],tags[::2],tags[1::2])})
 contrasts.to_csv('extra_pairs.csv');print(contrasts.round(6))
 print(a[(a.id=='4-1')&(a.B==0)&(a.sign==-1)].round(6).to_string(index=False))
if __name__=='__main__':evaluate()
