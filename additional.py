from gridrun import *
from scipy.optimize import minimize
lib=c.CDLL('./fem.so').ev;lib.restype=c.c_double;lib.argtypes=[c.c_int,c.c_double,D,D,D,D]
mirror=c.CDLL('./mirror.so').ev;mirror.restype=lib.restype;mirror.argtypes=lib.argtypes
def solve(j):
 mode,t,B,s,grip=j;n=33;r=30;kernel=mirror if mode=="flip" else lib
 N=n*n;G=mapping(t,n,s*.45);x=np.zeros((3,N));o=np.empty((2*(n-1)**2,6));h=[];xs=[];fs=[]
 lo=np.full_like(x,-np.inf);hi=-lo
 lo[0,0]=hi[0,0]=0;lo[1,:n]=hi[1,:n]=0;hi[2]=.035
 if grip:hi[2,:n*grip]=hi[2,-n*grip:]=0
 if t!='flat':x[2].reshape(n,n)[n//2,:(n-1)//4+1]=.035
 def obj(z):
  g=np.zeros_like(z);e=kernel(n,B,G,z,g,o)
  return e,g
 targets=list(np.linspace(0,.45,r+1))
 while targets:
  i=len(h);U=targets.pop(0);prev=x.copy();du=U-h[-1][0] if i else 0
  lo[2]=x[2];lo[1,-n:]=hi[1,-n:]=U
  if i:x[1]+=np.repeat(np.linspace(0,du,n),n)
  a=minimize(obj,x.flatten(),jac=True,method='L-BFGS-B',bounds=list(zip(lo.ravel(),hi.ravel())),options=dict(maxiter=12000,ftol=1e-13,gtol=1e-8,maxls=60))
  for _ in range(5):
   if abs(a.x-np.clip(a.x-a.jac,lo.ravel(),hi.ravel())).max()<5e-6:break
   a=minimize(obj,a.x,jac=True,method='L-BFGS-B',bounds=list(zip(lo.ravel(),hi.ravel())),options=dict(maxiter=12000,ftol=1e-14,gtol=1e-8,maxls=60))
  x=a.x.reshape(3,N);e,g=obj(a.x);g=g.reshape(x.shape)
  assert e<1e20 and a.success,(j,i,a.message)
  P=g[1,-n:].sum()
  if mode=='adapt' and i and du>.015/64+1e-10 and (P<.95*h[-1][1] or (x[2]-prev[2]).max()>.035*.08):
   x=prev;targets=[U-du/2,U]+targets;continue
  h.append([U,P,*o[:,4:].sum(0),o[:,0].min(),abs(x-np.clip(x-g,lo,hi)).max(),a.nit]);xs.append(x.copy());fs.append(o.copy())
  if i>5 and P<.08*max(v[1] for v in h):break
 np.savez_compressed('extra/'+'_'.join(map(str,j)),history=h,x=xs,fields=fs,G=G)
 return [*j,max(v[1] for v in h)]

if __name__=='__main__':
 Path('extra').mkdir(exist_ok=True)
 jobs=[('strip',t,B,s,3) for t,B,s in it.product(tags,[0,.35],[-1,1])]
 jobs+=[(m,t,B,s,0) for m,t,B,s in it.product(['flip','adapt'],['4-1','2-1'],[0,.35],[-1,1])]
 with Pool(2) as pool:
  for row in pool.imap_unordered(solve,[j for j in jobs if not Path('extra/'+'_'.join(map(str,j))+'.npz').exists()]):print(row,flush=True)
