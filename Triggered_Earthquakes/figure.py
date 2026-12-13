"""Draw the optional two-panel figure from the saved pilot outputs."""
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
j = json.loads((ROOT/'evidence/checks.json').read_text())
_,beta,delta=j['common_parameters']
score=j['scores']['primary']
widths=[v for v in j['order'] if v[0].isdigit()]
idx=[j['order'].index(v) for v in widths]
est=np.array(score['total_gains'])[idx]
rad=np.array(score['pointwise_radii'])[idx]
ink,sub,teal,rust,grid='#142d40','#425d6d','#00776e','#AD4825','#dae3e9'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
                     'axes.labelcolor':sub,'axes.edgecolor':grid,
                     'xtick.color':sub,'ytick.color':sub,'text.color':ink,
                     'axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(12.6,5.4),facecolor='white')
fig.text(.055,.922,'How sharply do triggered earthquake counts fall?',weight='bold',fontsize=18)
fig.text(.055,.858,'Southern California    /    8,727 earthquakes    /    2019–2022',color=sub,fontsize=11)
left=fig.add_axes([.079,.258,.37,.42])
right=fig.add_axes([.585,.258,.368,.42])
fig.text(.055,.751,'A     A magnitude 3 trigger',fontsize=13,weight='bold')
fig.text(.535,.751,'B     Sharp model minus gradual model',fontsize=13,weight='bold')
x=np.linspace(2.48,3.52,1001)
left.grid(axis='y',color=grid,linewidth=.7)
left.axvspan(2.9,3.1,color=teal,alpha=.06,zorder=0)
left.plot([2.48,3,3,3.52],[beta-delta,beta-delta,beta+delta,beta+delta],color=ink,
          lw=2.8,label='Sharp',zorder=2)
for wid,c,ls in [(.20,teal,'-'),(.80,rust,'--')]:
    left.plot(x,beta+delta*np.clip(2*(x-3)/wid,-1,1),lw=2.15,color=c,
              ls=ls,label=f'Width {wid:.2f}',zorder=3)
left.set_xlim(2.48,3.52)
left.set_xticks(np.arange(2.5,3.51,.2).tolist()+[3.0])
left.set_ylim(1.58,2.71)
left.set_yticks([1.7,1.9,2.1,2.3,2.5])
left.set_ylabel('Rate of decline in log frequency',fontsize=10,labelpad=8)
left.set_xlabel('Magnitude of the triggered event',labelpad=7)
left.legend(frameon=False,ncol=3,loc='lower left',bbox_to_anchor=(-.03,1.0),fontsize=9,
            handlelength=2.1,columnspacing=1.25)
yy=np.arange(len(widths))
right.set_axisbelow(True)
right.grid(axis='x',color=grid,linewidth=.8)
right.axvline(0,color=ink,linewidth=1.35,ls=(0,(3,2)))
for i in yy:
    col=teal if i==2 else sub
    right.errorbar(est[i],i,xerr=rad[i],marker='o',ms=7 if i==2 else 5.8,
                   lw=2.25 if i==2 else 1.45,capsize=3,color=col)
    right.text(3.89,i,f'{est[i]:+.2f}',fontsize=10,ha='left',va='center',
               weight='bold' if i==2 else 'normal',color=col)
right.set_yticks(yy,labels=widths)
right.set_ylabel('Transition width',labelpad=8)
right.set_ylim(len(widths)-.6,-.4)
right.set_xlim(-1.55,4.65)
right.set_xticks([-1,0,1,2,3])
right.set_xlabel('Difference in total log score (nats)',labelpad=7)
right.text(.0,1.069,'Positive values favor the sharp model',fontsize=9.7,
           color=sub,transform=right.transAxes)
for ax in [left,right]:
    ax.tick_params(axis='both',length=0,pad=5)
    ax.spines['left'].set_visible(False)
fig.text(.055,.087,'A  The curves share the same outer slopes. A larger value means a steeper decline.',color=sub,fontsize=9.6)
fig.text(.055,.04,'B  Bars show pointwise 95% resampling ranges from 16 calendar quarters. They describe variability with fixed fits.',color=sub,fontsize=9.6)
fig.savefig(ROOT/'evidence/transition.png',dpi=165,facecolor='white')
