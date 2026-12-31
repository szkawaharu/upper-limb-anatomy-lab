"""Diagnostic original atlas shoulder point projection, not a new owner
mask, anatomical annotation or clinical measurement. Original source
vertices and inherited weights retained. Illustrate existing geometric
proximity; coordinate axes are model world mm."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util
import vtk
from vtk.util.numpy_support import vtk_to_numpy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path('../grid1500');P=D/'deltoid-raw';M=Path('../grid1400/neighbor-raw1430');R=Path('/tmp/stock-component1000');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={x['id']:x for x in atlas['verified']}
def bone(id):
 p=Path('/tmp/atlas0530')/(id+'.stl');assert H(p.read_bytes())==idx[id]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();b=rd.GetOutput();V=vtk_to_numpy(b.GetPoints().GetData()).astype(float);V=np.c_[-(V[:,0]+14),1.70/S+V[:,2]-1341,V[:,1]+72+.08/S];F=vtk_to_numpy(b.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');return V,F
B={k:bone(v)for k,v in [('clavicle','FMA13322'),('scapula','FMA13395'),('humerus','FMA23130')]}
def pins(k,p,v):
 w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');par=np.fromfile(p/f'{k}-parent.bin','<u4');x=np.fromfile(p/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;return x[w[par]==v],np.flatnonzero(w[par]==v)
X,i=pins('v60DeltAnt',P,0);Y,j=pins('v59TrapMiddle',M,1)
with nd.Mesh(*B['clavicle'])as m:
 dx,f,bc,flag,wind=m.query(X);dy,fy,bcy,fl,wi=m.query(Y);assert not(((flag!=0)&(abs(dx)>1e-6)).any());near=np.einsum('ij,ijk->ik',bc,B['clavicle'][0][B['clavicle'][1][f]])
with nd.Mesh(*B['scapula'])as m:ds,_,_,fl,_=m.query(Y)
r=json.load(open(R/'receipt.json'));rig=next(a['meta']['bones']for a in r['poses']if a['angle']==0);SC=np.asarray(rig['clavicle']['rest'])/S;AC=np.asarray(rig['scapula']['rest'])/S
t=(near-SC)@(AC-SC)/np.dot(AC-SC,AC-SC);classes=np.digitize(abs(dx),[2,5,10],right=True);mid=np.where(abs(dy)<abs(ds),0,1)
row={'scope':__doc__,'deltoid':{'count':len(X),'classes':{n:int((classes==z).sum())for z,n in enumerate(['0–2','2–5','5–10','over10'])},'nearestClavicleSurfaceChordFractionFromSCQuantiles':np.quantile(t,[0,.1,.25,.5,.75,.9,1]).tolist(),'nearestSurfaceWithinLateralThirdChord':int((t>=2/3).sum()),'within2MmAndLateralThirdChord':int(((abs(dx)<=2)&(t>=2/3)).sum()),'clavicleChordMm':float(np.linalg.norm(AC-SC))},'middle':{'count':len(Y),'closestClavicleSurface':int((mid==0).sum()),'closestScapulaSurface':int((mid==1).sum()),'insideClavicleOver01':int((dy<-.1).sum())},'releaseReady':False}
(D/'owner-provenance-plot1500.json').write_text(json.dumps(row,indent=2));print(row,flush=True)
fig,axs=plt.subplots(2,3,figsize=(13,8),dpi=140,layout='constrained');colors=['#1677a6','#71b8cc','#e3b04b','#c44949'];bonecol={'clavicle':'#aaa18f','scapula':'#b9c3bd','humerus':'#d0cec6'}
for ir,(A,C,title)in enumerate([(X,classes,'Anterior deltoid: current clavicle-weight 1'),(Y,mid,'Middle trapezius: current scapula-weight 1')]):
 lo=A.min(0)-14;hi=A.max(0)+14
 for ix,(a,b)in enumerate([(0,1),(0,2),(2,1)]):
  ax=axs[ir,ix]
  for name,(v,f)in B.items():
   sel=np.all((v>=lo-12)&(v<=hi+12),axis=1);p=v[sel];ax.scatter(p[::max(1,len(p)//14000),a],p[::max(1,len(p)//14000),b],s=.5,c=bonecol[name],alpha=.26,linewidths=0)
  if ir==0:
   for j0,n in enumerate(['≤2 mm','2–5 mm','5–10 mm','>10 mm']):
    sel=C==j0;ax.scatter(A[sel,a],A[sel,b],s=6,c=colors[j0],label=f'{n} ({sel.sum()})',alpha=.82,linewidths=0)
  else:
   for j0,n in enumerate(['closer to clavicle','closer to scapula']):
    sel=C==j0;ax.scatter(A[sel,a],A[sel,b],s=13,c=[colors[3],colors[0]][j0],label=f'{n} ({sel.sum()})',alpha=.85,linewidths=0)
  ax.set_xlim(lo[a],hi[a]);ax.set_ylim(lo[b],hi[b]);ax.set_aspect('equal');ax.set_xlabel('xyz'[a]+' model mm');ax.set_ylabel('xyz'[b]+' model mm');ax.set_title((title if ix==0 else '')+' · '+['xy','xz','zy'][ix],fontsize=9);ax.grid(alpha=.14)
  if ix==2:ax.legend(loc='best',fontsize=7,framealpha=.94)
fig.suptitle('Source geometry — inherited rigid-weight provenance (not an attachment map)',fontsize=14)
fig.savefig(D/'owner-provenance-plot1500.jpg',dpi=140,bbox_inches='tight');plt.close(fig)
