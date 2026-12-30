from gridrun import *
fun=c.CDLL("./patch.so").peak;fun.argtypes=[c.c_int,D,c.c_int,D,c.c_double];fun.restype=c.c_double
import pandas as pd
E=.0625;G=.014;P=3*np.sqrt(3*G/E)/16
rows=[]
for n in [21,41,81]:
 a=np.full((n,n),G);log=np.full((113,3),np.nan)
 p=fun(n,a,112,log,E);assert p>0
 rows.append([n,p,P,100*(p/P-1)])
 np.savetxt('uniform%d.csv'%n,log[np.isfinite(log[:,0])],delimiter=',',header='P,iterations,residual')
print(rows);pd.DataFrame(rows,columns=['n','peak','exact','errorPercent']).to_csv('patch.csv',index=False)
rows=[]
for N in [16,32,64,128,256]:
 h=1/N;d=np.exp(-np.abs(np.arange(-N,N+1)*h)/E)
 val=(np.trapezoid(d*d,dx=h)/E+E*np.sum(np.diff(d)**2)/h)/2
 rows.append([N,val])
print(rows);pd.DataFrame(rows,columns=['N','energy']).to_csv('profile.csv',index=False)
