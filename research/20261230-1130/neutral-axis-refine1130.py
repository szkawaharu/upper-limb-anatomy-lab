"""Conforming adaptive subdivision of exact original source triangles
only in a separate analytic-axis diagnostic. Original vertices, source
face planes, owner locations and coincident seam coordinates retained.
New runtime Float32 samples approximate a common nonlinear flow; exact
parent-face intersection audit required; not clinical/release evidence."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
D=Path('../../work1130/results');R=Path('research');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(np.float64);F=rd('faces').astype(int);lab=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];Y=np.fromfile(D/'axis-fixed-25-margin1130.f32','<f4').reshape(-1,3);q=json.load(open(D/'axis-fixed-25-margin1130-self-sheet1130.json'));assert q['candidateSHA']==H(Y.tobytes());cfg=next(r for r in json.load(open(D/'neutral-axis-field1130.json'))['rows']if r['file']=='axis-fixed-25-margin1130.f32');q0=np.load(D/'neutral-axis-coordinates1130.npz');axis=q0['axis'];ctr=q0['center'];theta=float(q0['theta'])
def map0(X):
 y=X/S-ctr;z=y@axis;r=N(y-z[:,None]*axis);g=np.c_[r,z]@np.asarray(cfg['direction']);t=np.clip((g-cfg['low'])/(cfg['high']-cfg['low']),0,1);w=t*t*(3-2*t);a=theta*w;v=y*np.cos(a[:,None])+np.cross(axis,y)*np.sin(a[:,None])+z[:,None]*axis*(1-np.cos(a[:,None]))+ctr;return (v*S).astype('<f4')
assert np.array_equal(map0(X),Y)
def metric(x,y,f):
 a=x[f].astype(float);b=y[f].astype(float);ed=N(a-a[:,[1,2,0]]);er=N(b-b[:,[1,2,0]])/ed;v=a[:,1]-a[:,0];l=N(v);u=v/l[:,None];w=a[:,2]-a[:,0];d=(w*u).sum(1);h=N(np.cross(v,w))/l;A=N(np.cross(b[:,1]-b[:,0],b[:,2]-b[:,0]))/(l*h);J=np.stack([(b[:,1]-b[:,0])/l[:,None],(b[:,2]-b[:,0]-d[:,None]*(b[:,1]-b[:,0])/l[:,None])/h[:,None]],2);s=np.linalg.svd(J,compute_uv=False);bad=((er<.5)|(er>2)).any(1)|(A<.5)|(A>2)|(s[:,0]>2)|(s[:,1]<.5);return {'edgeBad':int(((er<.5)|(er>2)).sum()),'areaBad':int(((A<.5)|(A>2)).sum()),'directionBad':int(((s[:,0]>2)|(s[:,1]<.5)).sum()),'maxSingular':float(s[:,0].max()),'minSingular':float(s[:,1].min())},bad
before,bad=metric(X,Y,F);partMap={str(k):np.flatnonzero((lab[F]==k).all(1))for k in np.unique(lab)};marked=bad.copy()
for row in q['rows']:
 if 'pair' in row:
  a,b=row['pair'];pp=np.array(row['addedPairs'],int).reshape(-1,2);marked[partMap[a][pp[:,0]]]=True;marked[partMap[b][pp[:,1]]]=True
 elif 'part'in row:
  k=row['part'];pp=np.array(row['nonadjacent']['addedPairs']+row['shared']['addedPairs'],int).reshape(-1,2);marked[partMap[k][pp.ravel()]]=True
print('marked source faces',marked.sum(),'before',before,flush=True)
# Split matching edges in the whole source, including geometrically
# coincident edges across independent sheets. Shared midpoint coordinates
# computed once from exact F64 dyadic source endpoints, no source shift.
origN=len(X);parents=np.arange(len(F));parts=lab[F[:,0]]
for iteration in [1,2]:
 # Refinement marked faces: red (three midpoints), neighboring faces:
 # fan triangulation from boundary with exact centroid, or standard
 # templates with one or two marked edges. Mark *coordinate* edge keys
 # to keep distinct sheets coincident, but retain separate vertex IDs.
 edges=np.sort(F[:,[[0,1],[1,2],[2,0]]],axis=2);ids=edges.reshape(-1,2)
 unique,inv=np.unique(ids,axis=0,return_inverse=True);edgeID=inv.reshape(-1,3);eMark=np.zeros(len(unique),bool);eMark[edgeID[marked].ravel()]=True
 # coordinate duplicates may exist between independent sheets; find exact
 # canonical coordinate index for every source vertex, then edge key.
 _,coordID=np.unique(X,axis=0,return_inverse=True);keys=np.sort(coordID[unique],axis=1);_,kID=np.unique(keys,axis=0,return_inverse=True);selected=np.unique(kID[eMark]);eMark|=np.isin(kID,selected)
 mid=np.full(len(unique),-1,int);mid[eMark]=np.arange(len(X),len(X)+eMark.sum());New=(X[unique[eMark,0]]+X[unique[eMark,1]])/2
 X=np.r_[X,New];tri=[];parent=[];pLab=[];newMarked=[]
 # Source orientation maintained by vertex order. Only split where
 # necessary; no face vertex relocation or triangle replacement.
 for i,f in enumerate(F):
  a,b,c=map(int,f);m0,m1,m2=map(int,mid[edgeID[i]]);k0=m0>=0;k1=m1>=0;k2=m2>=0;ct=k0+k1+k2
  if ct==0:t=[(a,b,c)]
  elif ct==1:
   if k0:t=[(a,m0,c),(m0,b,c)]
   elif k1:t=[(b,m1,a),(m1,c,a)]
   else:t=[(c,m2,b),(m2,a,b)]
  elif ct==2:
   # cyclic reorder: first two edges marked, opposite one unmarked.
   if not k0:a,b,c=b,c,a;m0,m1=m1,m2
   elif not k1:a,b,c=c,a,b;m0,m1=m2,m0
   # small corner plus quad. choose shorter source diagonal.
   tq=(m0,b,m1);u=N(X[a]-X[m1]);v=N(X[c]-X[m0])
   t=[tq,(a,m0,m1),(a,m1,c)] if u<=v else [tq,(a,m0,c),(m0,m1,c)]
  else:t=[(a,m0,m2),(m0,b,m1),(m2,m1,c),(m0,m1,m2)]
  tri.extend(t);parent.extend([parents[i]]*len(t));pLab.extend([parts[i]]*len(t));newMarked.extend([marked[i]]*len(t))
 F=np.array(tri,int);parents=np.array(parent,int);parts=np.array(pLab,int)
 Y0=map0(X);m0,bad=metric(X,Y0,F);print('level',iteration,'vertices',len(X),'faces',len(F),'shape',m0,flush=True)
 # exact original positions retained; geometric barycentres remain on
 # source face. Second iteration addresses remaining bad faces, plus
 # source contact descendants (marked); avoid blindly subdividing all.
 assert np.array_equal(X[:origN],rd('sourceFloat32').astype(float))and np.array_equal(Y0[:origN],Y)
 np.savez_compressed(D/f'axis-refine-{iteration}1130.npz',source=X,position=Y0,faces=F.astype('<u4'),parent=parents.astype('<u4'),part=parts.astype('<i4'))
 marked=bad|np.array(newMarked,bool)
 row={'level':iteration,'vertices':len(X),'faces':len(F),'shape':m0,'sha':H((D/f'axis-refine-{iteration}1130.npz').read_bytes()),'sourceParentsExact':True,'originalVerticesExact':True}
 if iteration==1:rows=[row]
 else:rows.append(row)
 (D/'neutral-axis-refine1130.json').write_text(json.dumps({'scope':__doc__,'unrefined':before,'rows':rows,'releaseReady':False},indent=2))
