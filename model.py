"""Exploratory nondimensional graph phase field. No fit to tensile or fracture data."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np,csv,sys
from pathlib import Path
from scipy.ndimage import gaussian_filter
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve
from PIL import Image
from multiprocessing import Pool
root=Path(__file__).resolve().parent
out=root/'output';out.mkdir(exist_ok=True)
def write(name,rows):
 with open(out/name,'w',newline='') as f:
  w=csv.writer(f);w.writerows(rows)
def texture(a):
 a=a.astype(float)
 a=(a-a.mean())/(a.std()+1.e-10)
 y,x=np.gradient(gaussian_filter(a,2.0))
 v=gaussian_filter(np.hypot(x,y),8.)
 return (v-v.mean())/(v.std()+1.e-9)
def grid(a,n):
 return np.asarray(Image.fromarray(a.astype('float32')).resize((n,n),Image.Resampling.BOX),float)
def geometry(n):
 i=np.arange(n*n).reshape(n,n)
 return np.r_[i[:-1].ravel(),i[:,:-1].ravel()],np.r_[i[1:].ravel(),i[:,1:].ravel()]
def experiment(args):
 tag,n,beta,shift,steps=args
 if tag=='uniform':z=np.zeros(n*n)
 else:
  z=texture(np.array(Image.open(root/'input'/(tag+'.png'))))
  z=grid(np.roll(z,shift,axis=1),n).ravel()
 h=1/(n-1);ell=.0625
 G=1+beta*np.tanh(z)
 G=.014*G/G.mean()
 a,b=geometry(n)
 ii=np.r_[a,b,a,b];jj=np.r_[a,b,b,a]
 def lap(k):return coo_matrix((np.r_[k,k,-k,-k],(ii,jj)),shape=(n*n,n*n)).tocsc()
 def avg(k):return (k[a]+k[b])*.5
 L=lap(ell*avg(G))
 masses=G*h*h/ell
 d=np.zeros(n*n);d.reshape(n,n)[n//2,:(n-1)//4+1]=1.
 u=np.zeros_like(d)
 def mech(U,d):
  K=lap(avg((1.-d)**2+1.e-6))
  u[-n:]=U
  u[n:-n]=spsolve(K[n:-n,n:-n],-(K@np.r_[np.zeros(n*n-n),u[-n:]])[n:-n])
  return (K@u)[-n:].sum()
 rows=[];states=[]
 for U in np.linspace(0,.37,steps+1):
  floor=d.copy()
  for it in range(600):
   mech(U,d)
   w=(u[b]-u[a])**2*.5
   energy=np.bincount(a,w,n*n)+np.bincount(b,w,n*n)
   A=L+diags(masses+energy,format='csc')
   # Convex damage subproblem, bound-constrained active set
   trial=d.copy()
   for _ in range(25):
    grad=A@trial-energy
    fixed=(trial-floor <= grad/A.diagonal()) | (floor==1)
    free=~fixed
    x=floor.copy()
    x[free]=spsolve(A[free,:][:,free],(energy-A@floor)[free])+floor[free]
    if np.max(abs(x-trial))<1e-8: break
    trial=x
   x=np.clip(x,floor,1.)
   res=max(abs(x-d));d=x
   if res<.0005:break
  force=mech(U,d)
  rows.append([U,force,d.mean(),d.max(),it+1,res])
  states.append(d.reshape(n,n).copy())
  if len(rows)>5 and force<.08*max(r[1] for r in rows):break
 key=f'{tag}_{n}_{beta}_{shift}_{steps}'
 write(key+'.csv',[['U','reaction','mean_damage','max_damage','iterations','delta_d']]+rows)
 ix=np.argmax([r[1] for r in rows])
 np.savez_compressed(out/(key+'.npz'),Gc=G.reshape(n,n),damage=states,peak=ix)
 return [tag,n,beta,shift,steps,rows[ix][0],rows[ix][1],max(t[-1] for t in rows),int(ix==len(rows)-1)]
if __name__=='__main__':
 tags=sorted(p.stem for p in (root/'input').glob('*.png'))
 jobs=[('uniform',41,0,0,28)]+[(tag,41,b,0,28) for tag in tags for b in (-.45,.45)]
 jobs+=[(tag,61,b,0,28) for tag,b in [('uniform',0)]+[(t,-.45) for t in tags]]
 jobs+=[(tag,41,-.45,120,28) for tag in tags]+[('uniform',41,0,0,56)]
 if '--quick' in sys.argv:jobs=jobs[:3]
 with Pool(min(4,os.cpu_count() or 1)) as pool:
  result=[]
  for r in pool.imap_unordered(experiment,jobs):
   print(r,flush=True);result.append(r)
 write('summary.csv',[['panel','n','beta','shift_px','increments','U_at_peak','peak','max_delta','peak_at_end']]+sorted(result))
