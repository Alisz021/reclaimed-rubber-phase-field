import pandas as pd,numpy as np
x=pd.read_csv('extra_curves.csv')
rows=[]
for key,g in x.groupby(['mode','id','B','sign']):
 p=g.reaction.to_numpy();i=p.argmax();u=g.U.to_numpy();gap=g.gapFraction.to_numpy();idx=np.flatnonzero((np.arange(len(p))>i)&(p<.5*p[i]))
 j=idx[0] if len(idx) else None
 rows.append([*key,i,u[i],p[i],u[i+1],gap[i+1],u[j] if j else np.nan,gap[j] if j else np.nan,max(abs(gap[i:])),min(np.diff(u))])
df=pd.DataFrame(rows,columns=['mode','id','B','sign','peakStep','Up','P','Unext','gapNext','Uhalf','gapHalf','maxAfter','minStep'])
df.to_csv('drop.csv',index=False)
print(df.loc[(df['mode']=='adapt')|((df.id=='4-1')&(df.sign==-1)&(df.B==0))].round(6).to_string(index=False))
