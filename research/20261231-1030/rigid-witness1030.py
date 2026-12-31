"""Check local SAT proposals and tangent plane witnesses for pins that make
a proposed separation impossible, independent of solver/weights. A fixed-axis
failure does not prove all orientations infeasible, or justify moving pins."""
import importlib.util,sys
from pathlib import Path
import numpy as np,json
s=importlib.util.spec_from_file_location('joint',Path(__file__).with_name('coupled-contact1030.py'));m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
def nullnorm(ch,j,w):
 idx=np.searchsorted(ch.support,j);ok=idx<len(ch.support);ok&=ch.support[np.minimum(idx,len(ch.support)-1)]==j
 coeff=np.zeros((len(j),len(ch.V)))
 for k in range(4):
  z=ok[:,k]
  coeff[z]+=w[z,k,None]*ch.V[:,idx[z,k]].T
 norm2=np.sum(w*w,1)-np.sum(coeff*coeff,1)
 assert norm2.min()>-1e-10
 return np.sqrt(np.maximum(norm2,0))
Y={c:ch.Y0 for c,ch in m.charts.items()};W=m.Xw.copy();WP=m.g.X[m.pi].copy()
Vn=np.zeros(len(m.u));Pn=np.zeros(len(m.pi))
for c,ch in m.charts.items():
 s,j,w,t,pj,pw=m.maps[c];W[s]=np.einsum('ij,ijk->ik',w,Y[c][j]);WP[t]=np.einsum('ij,ijk->ik',pw,Y[c][pj]);Vn[s]=nullnorm(ch,j,w);Pn[t]=nullnorm(ch,pj,pw)
val=np.einsum('ijkd,id->ijk',W[m.pair],m.axis)
gap=val[:,0,:,None]-val[:,1,None,:]+.02
# near-zero row space residual for both vertices. Independent charts.
fixed=(Vn[m.pair[:,0,:,None]]<1e-7)&(Vn[m.pair[:,1,None,:]]<1e-7)
bad=fixed&(gap>1e-5)
bonegap=m.pr-np.einsum('ij,ij->i',m.pn,WP);bonebad=(Pn<1e-7)&(bonegap>1e-5)
# Recheck exact owner point equations and quantify opposing proposals by parent.
from collections import defaultdict
d=defaultdict(list)
for i,pr in enumerate(m.parents):d[tuple(sorted(map(int,pr)))].append(i)
opposed=[]
for key,idx in d.items():
 if len(idx)<2:continue
 i,j=idx[:2];n=m.axis[i]*(1 if m.parents[i,0]==key[0] else -1);nn=m.axis[j]*(1 if m.parents[j,0]==key[0] else -1);dot=float(n@nn)
 if dot<-.8:opposed.append({'parents':key,'index':[i,j],'dot':dot})
rows=[{'witness':int(i),'parent':m.parents[i].tolist(),'currentGapMm':float(gap[i,j,k]),'childVertexIds':[int(m.ids[i,0,j]),int(m.ids[i,1,k])],'nullNorm':[float(Vn[m.pair[i,0,j]]),float(Vn[m.pair[i,1,k]])]}for i,j,k in zip(*np.nonzero(bad))]
bone=[{'plane':int(i),'sourceVertex':int(m.pi[i]),'bone':str(m.planes['bone'][i]),'gapMm':float(bonegap[i]),'nullNorm':float(Pn[i])}for i in np.flatnonzero(bonebad)]
rep={'scope':__doc__,'satRows':len(gap),'satUniqueParents':len(d),'bothVertexFixedComparisonCount':int(fixed.sum()),'fixedProposalDeficitComparisons':len(rows),'fixedProposalDeficitWitnesses':int(bad.any((1,2)).sum()),'fixedMaxGapMm':float(gap[bad].max(initial=0)),'fixedBonePlanes':int((Pn<1e-7).sum()),'fixedBoneDeficitPlanes':len(bone),'fixedBoneMaxGapMm':float(bonegap[bonebad].max(initial=0)),'sameParentOpposingAxes':len(opposed),'satWitnessDetails':rows,'boneWitnessDetails':bone,'opposingAxes':opposed,'releaseReady':False}
(m.O/'rigid-witness1030.json').write_text(json.dumps(rep,indent=2));print({k:v for k,v in rep.items()if not isinstance(v,list)})
