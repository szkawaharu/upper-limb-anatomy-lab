"""Numerical necessary screening: determine whether selected bone
witnesses in the H6 true-pin row-space are already forced by exact
owner constraints, independent of optimizer. A forced violating
witness would justify a different chart, not moving owners or
relaxing signed depth. Residual thresholds here are numerical screens,
not exact linear-infeasibility proof; no anatomy/release claim."""
from pathlib import Path
import numpy as np,json,hashlib,sys,os,importlib.util
from scipy.spatial.transform import Rotation
def load(name,p):
 s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
m=load('mat','research/20261231-1000/component-material1000.py');p=m.p;g=p.g;bg=load('bg','research/20270101-0700/lat135-bone-guard0700.py')
out=[]
for mode in ['fixed','slide']:
 c=7;lo,n,node,ix,pin,po,support,V,d1,info=p.constraint(c,mode,6,(1,1,0),135);assert info['targetResidualMm']<5e-8
 # Complete local support row, including non-owner-control columns.
 N=len(node);forcedNode=np.zeros(N,bool);res=np.maximum(0,1-(V*V).sum(0));forcedNode[support]=res<1e-11
 base=np.zeros((N,3));base[support]=V.T@d1
 os.environ['QA_BONE_GROUP']='7';guard=bg.BoneGuard(g,lo,n,6)
 rows=[]
 for row in guard.rows:
  pj,pw=row['pj'],row['pw'];B=np.zeros((len(pj),len(support)));outside=np.zeros(len(pj))
  for k in range(4):
   j=pj[:,k];w=pw[:,k];idx=np.searchsorted(support,j);inside=(idx<len(support))&(support[np.minimum(idx,len(support)-1)]==j)
   np.add.at(B,(np.flatnonzero(inside),idx[inside]),w[inside]);outside[~inside]+=w[~inside]**2
  R=B-(B@V.T)@V;norm=np.sqrt(np.sum(R*R,axis=1)+outside);sel=norm<1e-10
  pos=np.einsum('ij,ijk->ik',pw,base[pj]);rot=Rotation.from_rotvec(row['rv']);Z=rot.inv().apply(pos-row['b'])+row['a']
  if sel.any():
   d,_,_,fl,_=row['mesh'].query(Z[sel],threads=1);viol=(d<row['target'][sel]-1e-4);av=np.maximum(-d,0)-row['sourceReserve'][sel]
  else:d=np.array([]);viol=np.array([],bool);fl=np.array([]);av=np.array([])
  # Additional lower bound using any forced tetra node and material
  # max singular 2. Straight node-to-witness segment lies in same
  # source tetra if that tetra is surface-covered.
  r=dict(bone=row['bone'],witnesses=len(pj),forcedRowNormBelow1e10=int(sel.sum()),forcedAdverse085=int(viol.sum()),forcedAdverse010=int((av>.1+1e-6).sum()),forcedMaxAddedDepthMm=float(av.max(initial=0)),forcedUncertain=int(((fl!=0)&(abs(d)>1e-6)).sum()),minNonforcedRowResidual=float(norm[~sel].min(initial=1)))
  rows.append(r);print(mode,r,flush=True)
 out.append(dict(mode=mode,knownControlNodes=int(forcedNode.sum()),rows=rows))
q=dict(scope=__doc__,angle=135,group=7,rows=out,releaseReady=False);Path('research/20270101-0730/lat135-forced-bone-witness0730.json').write_text(json.dumps(q,indent=2))
