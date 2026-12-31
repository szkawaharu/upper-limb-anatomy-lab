from pathlib import Path
s=Path('research/20261231-1730/yaw-layer-attribution1730.py').read_text().split("mg='major-rigid")[0];exec(compile(s,'layer-source','exec'))
U=D/'trap-intermediate-105-1500-rayfit1530-part';pa=np.fromfile(U/'trap-parents.bin','<u4');ids=[]
for ix,yaw in enumerate([315,270,225,180,135,90,45,0]):
 a,b=rr['frames'][2*ix:2*ix+2];c=a['camera']
 AA,BB=[np.array(Image.open(out/f'trap-compare-{j}.png').convert('RGBA')) for j in (2*ix,2*ix+1)]
 diff=np.any(AA!=BB,axis=2);yy,xx=np.where(diff);roi=(max(0,int(xx.min())-24),max(0,int(yy.min())-24),min(AA.shape[1],int(xx.max())+25),min(AA.shape[0],int(yy.max())+25))
 Z=[];idx=None
 for k in names:
  fi,dep,_=fast(*(P[k]if k in P else base[k]),roi,c);Z.append(dep)
  if k=='v59TrapUpper':idx=fi
 z=np.stack(Z);keep=(z.argmax(0)==names.index('v59TrapUpper'))&np.isfinite(z.max(0));assert (idx[keep]>=0).all();ids.extend(pa[idx[keep]].tolist())
np.unique(ids).astype('<u4').tofile('../grid1730/visible-upper-parent1730.u32');print('visible original upper parents',len(np.unique(ids)))
