"""Recreate spatial surrogates from the stored descriptor arrays. No SEM required."""
from gridrun import *
import argparse
def replay(row):
 tag,seed,weak,strong,old_error=row
 with np.load('maps.npz') as maps:y=maps[f'{tag}_41_0']
 order=np.sort(y.ravel());target=abs(np.fft.fft2(y))
 a=np.random.default_rng(seed).permutation(y.ravel()).reshape(y.shape)
 for _ in range(100):
  b=np.fft.ifft2(target*np.exp(1j*np.angle(np.fft.fft2(a)))).real
  a.ravel()[b.ravel().argsort()]=order
 assert np.array_equal(np.sort(a.ravel()),order)
 e=np.linalg.norm(abs(np.fft.fft2(a))-target)/np.linalg.norm(abs(np.fft.fft2(y-y.mean())))
 peaks=[]
 for beta in [-.45,.45]:
  G=1+beta*a;log=np.full((29,3),np.nan)
  p=fun(41,np.ascontiguousarray(.014*G/G.mean()),28,log,.0625);assert p>0
  peaks.append(p)
 return tag,seed,e,*peaks,abs(old_error-e),abs(weak-peaks[0]),abs(strong-peaks[1])
if __name__=='__main__':
 parser=argparse.ArgumentParser()
 parser.add_argument('--all',action='store_true',help='all 100 seeds per field instead of a one-seed audit')
 parser.add_argument('--workers',type=int,default=4)
 args=parser.parse_args()
 jobs=[(r['id'],int(r['seed']),float(r['weak']),float(r['strong']),float(r['mismatch'])) for r in csv.DictReader(open('runs.csv')) if 101<=int(r['seed'])<=(200 if args.all else 101)]
 assert len(jobs)==(1000 if args.all else 10)
 with Pool(args.workers) as pool,open('surrogate_all.csv' if args.all else 'surrogate_replay.csv','w') as f:
  w=csv.writer(f);w.writerow('id seed mismatch weak strong deltaSpectrum deltaWeak deltaStrong'.split())
  for r in pool.imap(replay,jobs):w.writerow(r);f.flush()
