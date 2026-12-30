import gridrun as g
from gridrun import *
import time
g.fun=c.CDLL('./fast.so').peak;g.fun.argtypes=fun.argtypes;g.fun.restype=fun.restype
def work(j):
 try:return calc(j)
 except Exception:return list(j)+[-1,1,6000]
if __name__=='__main__':
 start=time.time()
 jobs=[(t,n,r,m,k,l,a,s) for n,r in [(41,56),(61,28),(61,56)] for m,k,l,a,s,t in it.product([0,1],range(4),[.05,.0625,.075],[.15,.3,.45],[-1,1],tags)]
 jobs+=[(t,81,56,0,k,.0625,.45,s) for k,s,t in it.product(range(4),[-1,1],tags)]
 name=Path('extended.csv')
 done=set()
 if name.exists():
  for row in list(csv.reader(open(name)))[1:]:done.add(tuple(row[:8]))
 with Pool(8) as pool,open(name,'a') as f:
  w=csv.writer(f)
  if not done:w.writerow('id n steps method rotation ell amplitude sign peak residual iterations'.split())
  for i,r in enumerate(pool.imap_unordered(work,[j for j in jobs if tuple(map(str,j)) not in done])):
   w.writerow(r);f.flush()
   if i%50==0:print(i,time.time()-start,flush=True)
