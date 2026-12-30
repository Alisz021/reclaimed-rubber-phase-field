from pathlib import Path
import numpy as np,csv
with open('localization.csv','w') as f:
 w=csv.writer(f);w.writerow(['case','row','edge'])
 for file in sorted(Path('states').glob('*_33_*_0_30.npz')):
  z=np.load(file);i=z['history'][:,1].argmax()
  a=np.diff(z['x'][i:i+2,2,:],axis=0).reshape(33,33)/.035
  r=a.mean(1).argmax();w.writerow([file.stem,r,int(r in [0,32])])
