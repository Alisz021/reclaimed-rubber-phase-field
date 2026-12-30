from extend import *
import pandas as pd
def compare():
 d=pd.read_csv('grid.csv')
 a=d.query('steps==28 and n==41 and rotation==0 and method==0 and ell==0.0625 and amplitude==0.45')
 with Pool(2) as pool:
  b=pool.map(work,[tuple(x) for x in a.iloc[:,:8].itertuples(index=False,name=None)])
 assert len(a)==16
 a=a.copy();a['fast']=[x[8] for x in b]
 a['error']=abs(a.fast-a.peak);a.to_csv('checkfast.csv',index=False)
 print(a.error.max());assert a.error.max()<1e-8
if __name__=='__main__':compare()
