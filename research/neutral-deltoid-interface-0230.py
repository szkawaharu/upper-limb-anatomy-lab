"""Neutral-only atlas interface evidence for the three BodyParts3D deltoid
subdivisions. Original geometry, rest weights, and source anchors are not
modified. Near/intersection samples and PCA regions are diagnostic, NOT
anatomical footprint labels or proposed fixed pins. Exact current source
and pose artifact receipts are checked before any measurements."""
from pathlib import Path as P
import json,hashlib,collections
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
# Reuse exact source artifact recovery and original conservative intersection function.
code=P('research/contact-context-0130.py').read_text();exec(compile(code[:code.index("for n,m in [('v58Levator'")],"exact 90 source recovery","exec"))
W=P('test-results/v077-neutral-deltoid-interface-0230');W.mkdir(parents=True,exist_ok=True);AT=P('/tmp/upper-limb-atlas')
def bone(k,fn):
 reader=vtk.vtkSTLReader();reader.SetFileName(str(AT/fn));reader.Update();poly=vtk.vtkPolyData();poly.DeepCopy(reader.GetOutput());xyz=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(xyz[:,0]+14),1.70/s+xyz[:,2]-1341,xyz[:,1]+72+.08/s];pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(v,deep=True));poly.SetPoints(pts)
 f=vtk_to_numpy(poly.GetPolys().GetData()).reshape(-1,4)[:,1:].astype(int);assert len(f) and f.max()<len(v)
 loc=vtk.vtkStaticCellLocator();loc.SetDataSet(poly);loc.BuildLocator();implicit=vtk.vtkImplicitPolyDataDistance();implicit.SetInput(poly)
 # Directional geometry diagnostic: horizontal clavicle lateral direction,
 # long humeral shaft axis directed proximally, not clinical landmark labels.
 cen=v.mean(0);_,_,vh=np.linalg.svd(v-cen,full_matrices=False);axis=vh[0]
 if k=='clavicle' and axis[0]<0:axis=-axis
 if k=='humerus' and axis[1]<0:axis=-axis
 proj=(v-cen)@axis;lo=float(proj.min());hi=float(proj.max())
 return dict(id=k,v=v,f=f,poly=poly,loc=loc,implicit=implicit,axis=axis,center=cen,lo=lo,hi=hi,sha=H((AT/fn).read_bytes()))
bones={k:bone(k,fn)for k,fn in [('clavicle','FMA13322.stl'),('scapula','FMA13395.stl'),('humerus','FMA23130.stl')]}
def closest(b,p):
 d=np.empty(len(p));near=np.empty_like(p);ci=np.empty(len(p),int)
 for j,x in enumerate(p):
  q=[0.,0.,0.];c=vtk.reference(0);i=vtk.reference(0);dd=vtk.reference(0.);b['loc'].FindClosestPoint(x,q,c,i,dd);d[j]=float(float(dd)**.5);near[j]=q;ci[j]=int(c)
 return d,near,ci
def qa(x):return [float(x.min()),float(np.quantile(x,.05)),float(np.median(x)),float(np.quantile(x,.95)),float(x.max())] if len(x)else None
def bounds(x):return [x.min(0).tolist(),x.max(0).tolist()] if len(x)else None
def component_rows(mask,vertices,edges,faces,areas,dist):
 ids=np.flatnonzero(mask);m=np.full(len(vertices),-1,int);m[ids]=np.arange(len(ids));e=edges[mask[edges].all(1)];cut=m[e];graph=coo_matrix((np.ones(len(cut)*2),(np.r_[cut[:,0],cut[:,1]],np.r_[cut[:,1],cut[:,0]])),shape=(len(ids),len(ids))).tocsr()
 if not len(ids):return []
 n,labels=connected_components(graph,directed=False);rows=[]
 for i in range(n):
  q=ids[labels==i];yes=np.zeros(len(vertices),bool);yes[q]=True;af=np.flatnonzero(yes[faces].all(1))
  rows.append(dict(vertices=len(q),allNearFaces=len(af),sourceFaceAreaMm2=float(areas[af].sum()),boundsMm=bounds(vertices[q]),medianDistanceMm=float(np.median(dist[q]))))
 return sorted(rows,key=lambda x:(-x['vertices'],-x['sourceFaceAreaMm2']))
rows=[];raw={}
ac=np.array([-(-147.16389+14),1.70/s+1357.28268-1341,-62.15942+72+.08/s])
labels={'v60DeltAnt':'FMA34680 clavicular part of right deltoid','v60DeltMid':'FMA34682 acromial part of right deltoid','v60DeltPost':'FMA34684 spinal part of right deltoid'}
for id,label in labels.items():
 X,F,Y,C=stock[id];rr=next(x for x in pose['rows']if x['id']==id);w=np.frombuffer((A/rr['weights']['file']).read_bytes(),'<f4');assert H(w.tobytes())==rr['weights']['sha'];assert np.array_equal(C,(w==0)|(w==1));E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);ar=area(X,F)
 hu=bones['humerus'];press=(X-hu['center'])@hu['axis'];low=press<=np.quantile(press,.1);high=press>=np.quantile(press,.9)
 rec={'id':id,'label':label,'sourceRestSHA':rr['rest']['sha'],'sourceFacesSHA':rr['faces']['sha'],'weightsSHA':rr['weights']['sha'],'vertices':len(X),'faces':len(F),'pin0':int((w==0).sum()),'pin1':int((w==1).sum()),'sourceBoundsMm':bounds(X),'longitudinalDistal10pct':int(low.sum()),'bones':[]};raw[id]={'X':X,'F':F,'w':w,'dist':{},'near':{}}
 for k,b in bones.items():
  ds,nearest,ci=closest(b,X);raw[id]['dist'][k]=ds;raw[id]['near'][k]=nearest
  v=b['v'];f=b['f'];hits,unknown,pairs=intersection(X,F,v,f);ia=np.unique([i for i,j in hits]).astype(int);ib=np.unique([j for i,j in hits]).astype(int);iv=np.unique(F[ia]) if len(ia)else np.array([],int)
  norm=(nearest-b['center'])@b['axis'];norm=(norm-b['lo'])/(b['hi']-b['lo'])
  rr2={'bone':k,'boneSha':b['sha'],'distanceQuantilesMm':qa(ds),'pin0DistanceQuantilesMm':qa(ds[w==0]),'pin1DistanceQuantilesMm':qa(ds[w==1]),'distal10pctDistanceQuantilesMm':qa(ds[low]),'proximal10pctDistanceQuantilesMm':qa(ds[high]),'sourceTriangleIntersections':len(hits),'unresolved':len(unknown),'broadPairs':pairs,'intersectMuscleFaces':len(ia),'intersectBoneFaces':len(ib),'intersectMuscleAreaMm2':float(ar[ia].sum()),'intersectMuscleBoundsMm':bounds(X[iv]),'intersectMusclePinned0':int((w[iv]==0).sum()),'intersectMusclePinned1':int((w[iv]==1).sum()),'proximityBands':[]}
  for t in [.5,1.,2.,5.]:
   ok=ds<=t;near=nearest[ok];af=np.flatnonzero(ok[F].all(1));q={'distanceMm':t,'vertices':int(ok.sum()),'pin0':int((ok&(w==0)).sum()),'pin1':int((ok&(w==1)).sum()),'free':int((ok&~C).sum()),'distal10pctVertices':int((ok&low).sum()),'proximal10pctVertices':int((ok&high).sum()),'allNearFaces':len(af),'sourceFaceAreaMm2':float(ar[af].sum()),'muscleBoundsMm':bounds(X[ok]),'nearestBoneBoundsMm':bounds(near),'boneAxisFractionQuantiles':qa(norm[ok]),'nearACDistanceQuantilesMm':qa(N(near-ac))}
   if k=='clavicle':q['nearestLateralThirdPCAcount']=int((ok&(norm>=2/3)).sum())
   if t==1.:q['largestConnectedSourcePatches']=component_rows(ok,X,E,F,ar,ds)[:8]
   rr2['proximityBands'].append(q)
  rec['bones'].append(rr2);print('INTERFACE',id,k,json.dumps({z:rr2[z]for z in ('sourceTriangleIntersections','unresolved','intersectMuscleFaces','intersectMusclePinned0','intersectMusclePinned1','proximityBands')},separators=(',',':')),flush=True)
 rows.append(rec)
out={'scope':__doc__,'actualSourceArtifact':18059720821,'sourceReceiptSHA':H((A/'receipt.json').read_bytes()),'sourceLabels':'https://dbarchive.biosciencedbc.jp/data/bodyparts3d/LATEST/isa_parts_list_e.txt','sourceAnatomy':'https://pmc.ncbi.nlm.nih.gov/articles/PMC2666142/','ACAtlasLandmarkMm':ac.tolist(),'boneAxes':{k:{z:(b[z].tolist()if isinstance(b[z],np.ndarray)else b[z])for z in ('axis','center','lo','hi','sha')}for k,b in bones.items()},'rows':rows,'complete':True,'releaseReady':False}
(W/'receipt.json').write_text(json.dumps(out,indent=2))
# Orthographic neutral source geometry diagnostic. Bone distances, not clinical labels.
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,axs=plt.subplots(3,3,figsize=(13,12),constrained_layout=True)
for ri,(id,r)in enumerate(raw.items()):
 X=r['X'];w=r['w'];D=np.column_stack([r['dist'][k]for k in bones]);near=(D.min(1)<=1.);which=D.argmin(1)
 for ci,(i,j)in enumerate([(0,1),(2,1),(0,2)]):
  ax=axs[ri,ci];lo=X.min(0)-7.;hi=X.max(0)+7.
  for k,b in bones.items():
   Y=b['v'];m=((Y>=lo)&(Y<=hi)).all(1);ax.scatter(Y[m,i],Y[m,j],s=.55,alpha=.15,c='gray',rasterized=True)
  ax.scatter(X[:,i],X[:,j],s=.8,c='#a8b1bd',alpha=.42,rasterized=True)
  ax.scatter(X[w==0,i],X[w==0,j],s=2,c='#e87c36',alpha=.65,label='old origin pin')
  ax.scatter(X[w==1,i],X[w==1,j],s=2,c='#8748cb',alpha=.65,label='old insertion pin')
  for l,k in enumerate(bones):
   q=near&(which==l);ax.scatter(X[q,i],X[q,j],s=3,c=['#159aa0','#38a56d','#2462c6'][l],label=k+' <=1mm')
  ax.set_aspect('equal');ax.set_xlim(lo[i],hi[i]);ax.set_ylim(lo[j],hi[j]);ax.set_title(id+' / '+['XY','ZY','XZ'][ci],fontsize=9)
  if ri==0 and ci==0:ax.legend(fontsize=7,loc='lower left')
fig.suptitle('Neutral atlas evidence: legacy pins versus nearest bone <=1mm (not attachment labels)',fontsize=13)
fig.savefig(W/'neutral-interface-review.png',dpi=135);plt.close(fig)
print('NEUTRAL_INTERFACE_COMPLETE',len(rows),flush=True)
