import os,numpy as np,pandas as pd,glob
from matplotlib import pyplot as plt,font_manager as fm
fonts=[]
for f in ([os.environ['TNR']] if 'TNR' in os.environ else []):
 fm.fontManager.addfont(f);fonts.append(fm.FontProperties(fname=f).get_name())
plt.rcParams.update({'font.family':fonts+['Liberation Serif'],'font.size':20,'font.weight':'bold','axes.labelweight':'bold','axes.linewidth':2.5,'lines.linewidth':2.5,'legend.frameon':False,'xtick.major.width':2,'ytick.major.width':2,'pdf.fonttype':42})
def save(i):
 for ext in ['png','svg','pdf']:plt.savefig('Fig%d.'%i+ext,dpi=330,bbox_inches='tight',pad_inches=.08)
 plt.close()
teal,clay='#155967','#a4492b'
def letter(ax,j):ax.text(.01,1.04,'('+chr(97+j)+')',transform=ax.transAxes)
