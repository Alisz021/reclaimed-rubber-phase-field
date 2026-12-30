from style import *
from pathlib import Path
from matplotlib.lines import Line2D
names=['20 I','20 II','80 I','80 II']
modes=['natural','edge','strip']
def paired():
 a=pd.read_csv('matched.csv').query('count==100')
 d=np.load('distributions.npz')
 fig,axes=plt.subplots(1,2,figsize=(13,6),layout='constrained',sharey=True)
 for j,(ax,key) in enumerate(zip(axes,['weak','strong'])):
  letter(ax,j);ax.axvline(0,color='#707878',ls=':',lw=2.5,zorder=-2)
  for k,name in enumerate(names):
   row=a[(a.pair==name)&(a['mode']==key)].iloc[0]
   y=3-k
   dist=d[name+' '+key]*1000
   hist,bins=np.histogram(dist,np.arange(-35,36,.75))
   hist=np.convolve(hist,[.25,.5,.25],'same')
   ax.fill_between((bins[1:]+bins[:-1])/2,y,y+.58*hist/hist.max(),color='#bfd6d8')
   ax.plot(1000*np.array([row.low,row.high]),[y,y],color=teal)
   ax.plot(1000*row['median'],y,'|',ms=19,mew=3,color=teal)
   ax.plot(1000*row.original,y,'D',ms=10,color=clay,mec='white')
  ax.set(xlim=(-28,28),ylim=(-.25,3.8),yticks=range(4),yticklabels=names[::-1],xlabel='Peak difference (x 1000)')
 save(14)
 fig,axes=plt.subplots(1,2,figsize=(13,5),layout='constrained')
 a=pd.read_csv('matched.csv')
 for j,(ax,key) in enumerate(zip(axes,['weak','strong'])):
  letter(ax,j)
  for name,color,marker in zip(names,[teal,clay,'#3b4a64','#857849'],['o','s','^','D']):
   y=a[(a.pair==name)&(a['mode']==key)]
   ax.plot(y['count'],y.percentile,marker+'-',color=color,label=name,ms=9)
  ax.set(xlabel='Surrogates per field',ylabel='Percentile',ylim=(0,102),xticks=[10,25,50,75,100])
 fig.legend(*axes[0].get_legend_handles_labels(),loc='outside lower center',ncol=4)
 save(12+90)
def boundary():
 a=pd.read_csv('extra_curves.csv');b=a[(a.B==0)&(a.id=='4-1')&(a.sign==-1)]
 fig,ax=plt.subplots(2,3,figsize=(13,8),layout='constrained')
 for j,(m,path) in enumerate(zip(modes,['states/4-1_33_0_-1_0_30.npz','states/4-1_33_0_-1_1_30.npz','extra/strip_4-1_0_-1_3.npz'])):
  z=np.load(path);P=z['history'][:,1];k=P.argmax()
  for i,t in enumerate([k,k+1]):
   x=ax[i,j];letter(x,3*i+j)
   im=x.imshow(z['x'][t,2].reshape(33,33)/.035,origin='lower',vmin=0,vmax=1,cmap='cividis',interpolation='nearest')
   x.set(xticks=[],yticks=[])
 fig.colorbar(im,ax=ax,shrink=.8,aspect=28,pad=.02)
 save(15)
 if len(list(Path('extra').glob('adapt*')))<8:return
 fig,ax=plt.subplots(1,2,figsize=(13,5.6),layout='constrained')
 for m,col,mark,lab in zip(modes+['adapt'],[teal,clay,'#494961','#837341'],['o','s','^','D'],['Natural','Edge','Strip','Adaptive']):
  v=b[b['mode']==m]
  for j,key in enumerate(['reaction','gapFraction']):
   ax[j].plot(v.U,v[key]*(100 if j else 1),mark+'-',color=col,ms=7,mfc='white',mew=2,label=lab)
 for j,x in enumerate(ax):
  letter(x,j);x.set_xlabel('Extension');x.set_ylabel(['Reaction','Relative work gap (%)'][j]);x.set_xlim(.07,.14);x.set_xticks([.08,.1,.12,.14])
 fig.legend(*ax[0].get_legend_handles_labels(),loc='outside lower center',ncol=4)
 save(103)
def full():
 c=pd.read_csv('components.csv').query('component=="rotation*sign"')
 v=pd.read_csv('byview.csv').query('n<81')
 if len(c)!=4:return
 fig,axes=plt.subplots(1,2,figsize=(13,6),layout='constrained')
 for i,(name,col,mark) in enumerate(zip(names,[teal,clay,'#474662','#837341'],['o','s','^','D'])):
  for j,y in enumerate([v[v.pair==name].reversals,100*c[name]]):
   axes[j].plot(np.arange(4)+(i-1.5)*.045,y,marker=mark,color=col,label=name,ms=10,mec='white',lw=2.5)
 for j,x in enumerate(axes):
  letter(x,j);x.set_xticks(range(4),['41/28','41/56','61/28','61/56']);x.set_xlim(-.3,3.3)
  x.set_xlabel('Nodes per side / intervals');x.set_ylabel(['Reversals out of 72','Interaction share (%)'][j]);x.set_ylim([0,76] if j==0 else [0,100])
 fig.legend(*axes[0].get_legend_handles_labels(),loc='outside lower center',ncol=4)
 save(13)
if __name__=='__main__':paired();boundary();full()
