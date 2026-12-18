import sys
sys.dont_write_bytecode=True
from pipeline.study import run,loss,swap,matrix
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

tables=run()
for name,t in tables.items():
    t.to_csv('data/'+name+'.csv',index=False)
m=tables['matched']
w=m.w.values
y=matrix(m,'y')
fig,(a,b)=plt.subplots(1,2,figsize=(9,3.45),layout='constrained')
for ax in (a,b):
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.18)
    ax.set_axisbelow(True)
for r,color in [(1,'#007976'),(2,'#ae4b22')]:
    gain=(loss(y,swap(w),r)-loss(y,w,r)).reshape(-1,2).mean(1)
    a.step(np.sort(gain),np.arange(1,len(gain)+1)/len(gain),where='post',
           color=color,label=['Absolute','Squared'][r-1],lw=1.7)
a.axvline(0,color='#57606a',ls=':')
a.set(xlabel='Swapped loss minus own loss',ylabel='Cumulative fraction of pairs',title='Observed pair differences')
a.legend(frameon=False)
s=tables['recovery']
b.errorbar(s.f,s.power,yerr=[s.power-s.lo,s.hi-s.power],color='#174d76',fmt='o-',capsize=4)
b.axhline(.05,ls=':',color='#57606a')
b.set(xlabel='Injection probability per pair',ylabel='Fraction rejecting either null',title='Catalog injection sensitivity',ylim=(0,1),xticks=s.f)
fig.savefig('paper/diagnostic.png',dpi=240)
g=tables['grid']
full=g[g.f==1]
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.6),layout='constrained')
for ax,col,title in [(a,'power','Recovery of either loss test'),(b,'p_lower','Lower tail for observed wins')]:
    mat=g.pivot(index='sigma',columns='f',values=col)
    im=ax.imshow(mat,aspect='auto',cmap='Blues' if col=='power' else 'Oranges_r',
                 vmin=0,vmax=1 if col=='power' else .60)
    ax.set_xticks(range(5),['0','0.25','0.50','0.75','1'])
    ax.set_yticks(range(len(mat)),[f'{v:g}°' for v in mat.index])
    ax.set(xlabel='Pair replacement probability',ylabel='Tilt scale',title=title)
    for (i,j),value in np.ndenumerate(mat.to_numpy()):
        dark=value>.55 if col=='power' else value<.29
        ax.text(j,i,f'{value:.3f}',ha='center',va='center',color='white' if dark else '#172b41',fontsize=9)
        if col=='p_lower' and value<=.05:
            ax.add_patch(plt.Rectangle((j-.47,i-.46),.94,.92,fill=False,edgecolor='#ffd456',lw=2))
fig.savefig('paper/grid.png',dpi=220)
with open('paper/gridrows.tex','w') as out:
    for row in full.itertuples():
        print(f'{row.sigma:.2f} & {row.mean_win:.4f} & {row.power:.4f} & {row.lo:.4f}--{row.hi:.4f} & {row.p_lower:.4f}'+r' \\',file=out)
