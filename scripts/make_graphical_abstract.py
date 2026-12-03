"""Graphical abstract: DDE solutions of families S, O and I on SN-C-n200-01, 10% budget.
Run from the repository root:  python3 scripts/make_graphical_abstract.py
Needs numpy, matplotlib and the Inter font (falls back to the default font)."""
import os, sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
from matplotlib import font_manager
if any('Inter' in f.name for f in font_manager.fontManager.ttflist):
    plt.rcParams['font.family']='Inter'
sys.path.insert(0,'.'); import sensor_qkp_gen as g
meta,geo,A,q,Qf=g.load_meta_and_rebuild('sensor_qkp_instances/meta/SN-C-n200-01.json')
L=meta['field_side']; v=geo['values']; I=-(Qf['I']-Qf['O'])
# Best DDE solutions (1-based sensor indices, from the DDE log)
sol={'S':"19 29 32 62 64 75 77 87 101 104 141 151 154 165 174 178 182 187 193",
     'O':"20 27 34 37 42 43 44 63 73 75 76 77 90 124 127 148 169",
     'I':"15 20 27 37 42 43 44 63 73 75 76 77 90 124 135 148"}
titles={'S':'Fusion model\n(earlier work)','O':'Overlap model\n(ours)','I':'Overlap + interference\n(ours)'}
BROWN='#9a3412'; BLUE='#1d4ed8'; RED='#d62728'; ORANGE='#f59e0b'
fig=plt.figure(figsize=(9,6.75),dpi=200)
fig.text(0.5,0.955,'Which deployed sensors to switch on under a budget?',ha='center',fontsize=19,weight='bold')
fig.text(0.5,0.905,'Example instance: 200 candidate sensors, clustered layout, budget 10% of total cost',ha='center',fontsize=12,color='0.3')
res={}
for f,s in sol.items():
    S=np.array(list(map(int,s.split())))-1; cnt=A[S].sum(0)
    res[f]=(S,cnt,round(100*v[cnt>=1].sum()/v.sum()),int(np.triu(I[np.ix_(S,S)],1).sum()))
I_O=res['O'][3]
lab={'S':('clustered',BROWN),'O':('spread out',BLUE),'I':(f"{round(100*(I_O-res['I'][3])/I_O)}% less interference",BLUE)}
xs=[0.035,0.36,0.685]
for x,f in zip(xs,'SOI'):
    S,cnt,cov,itf=res[f]
    ax=fig.add_axes([x,0.36,0.30,0.40])
    t=geo['targets']; sx=geo['sensors']
    ax.scatter(*t[cnt==0].T,s=2,c='0.75',lw=0)
    ax.scatter(*sx.T,s=9,facecolors='none',edgecolors='0.55',lw=0.5)
    for a in range(len(S)):
        for b in range(a+1,len(S)):
            i,j=S[a],S[b]
            if I[i,j]>0:
                ax.plot(*zip(sx[i],sx[j]),color=ORANGE,lw=0.6 if I[i,j]==1 else 1.3,alpha=0.85,zorder=2)
    ax.scatter(*t[cnt>=1].T,s=2.5,c='#1f77b4',lw=0,zorder=3)
    for i in S: ax.add_patch(Circle(sx[i],geo['radii'][i],fill=False,ec=RED,lw=0.8,zorder=4))
    ax.scatter(*sx[S].T,s=14,c=RED,lw=0,zorder=5)
    ax.set_xlim(0,L); ax.set_ylim(0,L); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_linewidth(1.3)
    ax.set_title(titles[f],fontsize=14,pad=6)
    word,col=lab[f]
    fig.text(x+0.15,0.305,f'{cov}% weighted coverage',ha='center',fontsize=13.5,weight='bold',color=col)
    fig.text(x+0.15,0.262,f'interference {itf}',ha='center',fontsize=13,weight='bold',color=col)
    fig.text(x+0.15,0.219,word,ha='center',fontsize=15,weight='bold',color=col)
h=[Line2D([],[],marker='o',ls='',color=RED,ms=8),
   Line2D([],[],marker='o',ls='',mfc='none',mec='0.55',ms=6,mew=0.8),
   Line2D([],[],marker='o',ls='',mfc='none',mec=RED,ms=12,mew=1.3),
   Line2D([],[],color=ORANGE,lw=1.6),
   Line2D([],[],marker='o',ls='',color='#1f77b4',ms=4),
   Line2D([],[],marker='o',ls='',color='0.75',ms=4)]
fig.legend(h,['active sensor','inactive sensor','sensing range','interfering pair','covered target','uncovered target'],
           loc='center',bbox_to_anchor=(0.5,0.135),ncol=6,frameon=False,fontsize=10.5,handletextpad=0.25,columnspacing=0.9)
fig.text(0.5,0.055,'DDE: 400/409 proven optima; never worse than BRKGA, BRKGA-DM-RL',ha='center',fontsize=14.5,weight='bold')
fig.savefig('graphical_abstract.png',dpi=200)
print({k:(r[2],r[3]) for k,r in res.items()})
