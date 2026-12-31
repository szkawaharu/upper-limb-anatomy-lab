"""Independently verify reduced subdivided surface introduces no new source
coordinates or moved encoded vertices within group. Compare recomputed
normal angle from original vs retriangulated weighting (display only).
"""
from pathlib import Path
import numpy as np,json,gzip,sys,hashlib
P=Path('../grid1100');h,phase=sys.argv[1:];B=P/f'mixed-h{h}-p{phase}';C=P/f'mixed-ear-h{h}-p{phase}'
b=np.load(B/'mixed.npz');c=np.load(C/'mixed.npz')
a=np.load('research/20261229-2330/native-lat-source2330.npz');grp=np.where(a['labels']==9,0,a['labels']);n0=len(grp)
def vg(z):
 fg=grp[a['F'][z['parent'],0]];v=np.full(len(z['source']),-1,int);v[:n0]=grp
 for j in range(3):np.maximum.at(v,z['faces'][:,j],fg)
 assert np.all(v[z['faces']]==fg[:,None]);return v
bg=vg(b);cg=vg(c);bq=json.load(gzip.open(B/'mixed-exact.json.gz'));cq=json.load(gzip.open(C/'mixed-exact.json.gz'))
d={}
for i,q in enumerate(bq):d.setdefault((int(bg[n0+i]),tuple(q)),[]).append(n0+i)
mapping=np.r_[np.arange(n0),np.array([d[(int(cg[n0+i]),tuple(q))][0]for i,q in enumerate(cq)])]
assert np.array_equal(c['source'],b['source'][mapping]);rows=[]
def normals(x,f):
 n=np.cross(x[f[:,1]]-x[f[:,0]],x[f[:,2]]-x[f[:,0]]);a0=np.zeros_like(x)
 for j in range(3):np.add.at(a0,f[:,j],n)
 l=np.linalg.norm(a0,axis=1);return a0/np.maximum(l[:,None],1e-300)
for m in ['fixed','slide']:
 base=P/f'local-{m}-h{h}-p{phase}-part';ear=P/f'local-ear-{m}-h{h}-p{phase}-part'
 x=np.fromfile(base/f'{m}-decoded.bin','<f8').reshape(-1,3);y=np.fromfile(ear/f'{m}-decoded.bin','<f8').reshape(-1,3);assert np.array_equal(y,x[mapping])
 for suf in ['hi','lo']:
  v=np.fromfile(base/f'{m}-{suf}.bin','<f4').reshape(-1,3);w=np.fromfile(ear/f'{m}-{suf}.bin','<f4').reshape(-1,3);assert np.array_equal(w,v[mapping])
 na=normals(x,b['faces'])[mapping];nb=normals(y,c['faces']);d=np.degrees(np.arccos(np.clip(np.einsum('ij,ij->i',na,nb),-1,1)))
 rows.append({'mode':m,'retainedVertexSplitExact':True,'retainedVertices':len(mapping),'normalAngleMedianDeg':float(np.median(d)),'normalAngleP95Deg':float(np.quantile(d,.95)),'normalAngleMaxDeg':float(d.max()),'normalAngleOver5Deg':int((d>5).sum()),'sameFaceGeometryInExactSourceTetra':True})
q={'scope':__doc__,'h':h,'phase':phase,'rows':rows,'releaseReady':False};(P/f'ear-retained-{h}.json').write_text(json.dumps(q,indent=2));print(q)
