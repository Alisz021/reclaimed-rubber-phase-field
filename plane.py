from gridrun import *
from scipy.optimize import minimize
lib=c.CDLL('./fem.so').ev;lib.restype=c.c_double;lib.argtypes=[c.c_int,c.c_double,D,D,D,D]
def solve(j):
 t,n,B,s,grip,r=j;N=n*n;G=mapping(t,n,s*.45);x=np.zeros((3,N));o=np.empty((2*(n-1)**2,6));h=[];xs=[];fs=[]
 lo=np.full_like(x,-np.inf);hi=-lo
 lo[0,0]=hi[0,0]=0;lo[1,:n]=hi[1,:n]=0;hi[2]=.035
 if grip:hi[2,:n]=hi[2,-n:]=0
 if t!='flat':x[2].reshape(n,n)[n//2,:(n-1)//4+1]=.035
 def obj(z):
  g=np.zeros_like(z);e=lib(n,B,G,z,g,o)
  return e,g
 for i,U in enumerate(np.linspace(0,.45,r+1)):
  lo[2]=x[2];lo[1,-n:]=hi[1,-n:]=U
  if i:x[1]+=np.repeat(np.linspace(0,.45/r,n),n)
  a=minimize(obj,x.flatten(),jac=True,method='L-BFGS-B',bounds=list(zip(lo.ravel(),hi.ravel())),options=dict(maxiter=12000,ftol=1e-13,gtol=1e-8,maxls=60))
  for _ in range(5):
   if abs(a.x-np.clip(a.x-a.jac,lo.ravel(),hi.ravel())).max()<5e-6:break
   a=minimize(obj,a.x,jac=True,method='L-BFGS-B',bounds=list(zip(lo.ravel(),hi.ravel())),options=dict(maxiter=12000,ftol=1e-14,gtol=1e-8,maxls=60))
  x=a.x.reshape(3,N);e,g=obj(a.x);g=g.reshape(x.shape)
  assert e<1e20 and a.success,(j,i,a.message)
  P=g[1,-n:].sum();h.append([U,P,*o[:,4:].sum(0),o[:,0].min(),abs(x-np.clip(x-g,lo,hi)).max(),a.nit]);xs.append(x.copy());fs.append(o.copy())
  if i>5 and P<.08*max(v[1] for v in h):break
 np.savez_compressed('states/'+'_'.join(map(str,j)),history=h,x=xs,fields=fs,G=G)
 return [*j,max(v[1] for v in h)]
if __name__=='__main__':
 Path('states').mkdir(exist_ok=True)
 jobs=[('flat',17,B,0,0,30) for B in [0,.35]]+list(it.product(tags,[33],[0,.35],[-1,1],[0,1],[30]))+list(it.product(['4-1','2-1'],[25,41],[0,.35],[-1,1],[0],[30]))
 with Pool(7) as pool:
  for row in pool.imap_unordered(solve,jobs):print(row,flush=True)
