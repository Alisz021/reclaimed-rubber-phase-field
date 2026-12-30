from model import *
from scipy.ndimage import laplace
import ctypes as c,itertools as it
D=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
fun=c.CDLL('./solver.so').peak;fun.argtypes=[c.c_int,D,c.c_int,D,c.c_double];fun.restype=c.c_double
def mapping(t,n,b,k=0,m=0):
 if t=='flat':return np.full((n,n),.014)
 with np.load('maps.npz') as maps:
  y=maps[f'{t}_{n}_{m}']
 g=1+b*np.rot90(y,k)
 return np.ascontiguousarray(.014*g/g.mean())
def calc(j):
 t,n,r,m,k,l,a,s=j
 log=np.full((r+1,3),np.nan);p=fun(n,mapping(t,n,a*s,k,m),r,log,l)
 assert p>0
 return [*j,p,np.nanmax(log[:,2]),np.nanmax(log[:,1])]
tags=['3-1','5-1','3-2','5-2','4-1','2-1','4-2','2-2']
if __name__=='__main__':
 jobs=list(it.product(tags,[41],[28],[0,1],range(4),[.05,.0625,.075],[.15,.3,.45],[-1,1]))
 jobs+=[(t,n,r,0,0,.0625,.45,s) for n,r in [(61,28),(81,28),(41,56),(41,112)] for t in tags for s in [-1,1]]
 with Pool(7) as pool,open('grid.csv','w') as f:
  w=csv.writer(f);w.writerow('id n steps method rotation ell amplitude sign peak residual iterations'.split())
  for r in pool.imap(calc,jobs):w.writerow(r);f.flush()
