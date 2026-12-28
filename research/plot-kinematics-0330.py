from pathlib import Path
import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
W=Path('recovery1229-0330');pas=json.loads((W/'robo-compare/receipt.json').read_text());act=json.loads((W/'active-compare/receipt.json').read_text())
fig,axs=plt.subplots(1,2,figsize=(11,5.5),constrained_layout=True)
pairs=['50-55','55-90','50-90'];colors=['#868ea3','#308a86'];labels=['Passive robotic (5 shoulders)','Active elevation (19 people)']
for ax,k,title in zip(axs,['ST','GH'],['Scapula relative to thorax','Humerus relative to scapula']):
 for i,p in enumerate(pairs):
  for j,(src,off) in enumerate([(pas,-.14),(act,.14)]):
   q=src['aggregate']['FE'][p][k];y=i+off
   ax.hlines(y,q['min'],q['max'],color=colors[j],linewidth=4,alpha=.8,label=labels[j]if i==0 else None)
   ax.scatter(q['median'],y,s=45,c=colors[j],edgecolors='white',zorder=4)
  model=act['modelNominalRelativeRotationDegrees'][p][k]
  ax.scatter(model,i,marker='D',s=80,c='#d95b43',edgecolors='black',linewidths=.5,zorder=5,label='Lab model (right p90)'if i==0 else None)
  ax.annotate(f'{model:.2f}°',(model,i),xytext=(6,-11),textcoords='offset points',fontsize=9)
 ax.set_title(title);ax.set_yticks(range(3),[p+'°'for p in pairs]);ax.invert_yaxis();ax.set_xlabel('Relative orientation change (degrees)');ax.grid(axis='x',alpha=.2);ax.set_xlim(left=0)
 ax.legend(loc='lower right',fontsize=8)
fig.suptitle('Independent shoulder-motion comparisons — forward elevation',fontsize=15)
fig.text(.5,-.025,'Lines = observed min–max, dots = medians; not normal limits. Model control angles are nominal. Different specimens/protocols; no clinical validation.',ha='center',fontsize=9)
fig.savefig(W/'active-passive-rig-review.jpg',dpi=145,bbox_inches='tight',pad_inches=.2)
