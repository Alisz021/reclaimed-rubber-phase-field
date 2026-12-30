import pandas as pd,numpy as np
x=pd.read_csv('contrasts.csv').query('n==41 and steps==28')
a=x[x.sign<0].values[:,-4:].astype(float);b=x[x.sign>0].values[:,-4:].astype(float)
data=[]
for t in [0,.0005,.001,.002]:
 ok=np.minimum(abs(a),abs(b))>t
 data.append([t,ok.sum(),((a*b<0)&ok).sum()])
pd.DataFrame(data,columns=['threshold','retained','reversals']).to_csv('thresholds.csv',index=False)
