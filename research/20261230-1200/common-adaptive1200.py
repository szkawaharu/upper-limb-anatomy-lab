"""Source-preserving dyadic adaptive renderer approximation of the
certified common PL map. Avoids tiny grid-cut slivers; exact reference
partition remains authoritative. Mark same topology for both modes;
original owner and seam positions unchanged. Sampled approximation
error and actual F32 contact are separate from exact continuum proof."""
from pathlib import Path
import numpy as np,json,hashlib,sys
D=Path('../../work1200/results');R=Path('research');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(np.float64);F=rd('faces').astype(int);lab=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];modes=['fixed','slide'];grids={mode:np.load(D/f'constrained-witness-{mode}-8-0.2-300-0.49-0.171200.npz')for mode in modes};orig={mode:grids[mode]['position']for mode in modes}
def map0(x,mode,raw=True):
 g=grids[mode];W=g['mapped'];h=float(g['step']);lo=g['origin'];n=g['sourceShape'];Y=x.astype(float)/S
 t=(Y-lo)/h;i=np.floor(t).astype(int);ok=((i>=0)&(i<n-1)).all(1);j=i[ok];u=t[ok]-j;order=np.argsort(-u,axis=1);uu=np.take_along_axis(u,order,1);w=np.c_[1-uu[:,0],uu[:,0]-uu[:,1],uu[:,1]-uu[:,2],uu[:,2]];j1=j.copy();j1[np.arange(len(j)),order[:,0]]+=1;j2=j1.copy();j2[np.arange(len(j)),order[:,1]]+=1
 V=np.stack([W[a[:,0],a[:,1],a[:,2]]for a in [j,j1,j2,j+1]],axis=1);Y[ok]=np.einsum('ij,ijk->ik',w,V)
 y=Y*S
 return y.astype('<f4')if raw else y
for mode in modes:assert np.array_equal(map0(X,mode),orig[mode])
def metric(x,y,f):
 a=x[f].astype(float);b=y[f].astype(float);ed=N(a-a[:,[1,2,0]]);er=N(b-b[:,[1,2,0]])/ed;v=a[:,1]-a[:,0];l=N(v);u=v/l[:,None];w=a[:,2]-a[:,0];d=(w*u).sum(1);h=N(np.cross(v,w))/l;A=N(np.cross(b[:,1]-b[:,0],b[:,2]-b[:,0]))/(l*h);J=np.stack([(b[:,1]-b[:,0])/l[:,None],(b[:,2]-b[:,0]-d[:,None]*(b[:,1]-b[:,0])/l[:,None])/h[:,None]],2);s=np.linalg.svd(J,compute_uv=False);bad=((er<.5)|(er>2)).any(1)|(A<.5)|(A>2)|(s[:,0]>2)|(s[:,1]<.5);return {'edgeBad':int(((er<.5)|(er>2)).sum()),'areaBad':int(((A<.5)|(A>2)).sum()),'directionBad':int(((s[:,0]>2)|(s[:,1]<.5)).sum()),'maxSingular':float(s[:,0].max()),'minSingular':float(s[:,1].min())},bad

def sampled(x,y,f,mode):
 t=x[f];pts=np.stack([(t[:,0]+t[:,1])/2,(t[:,1]+t[:,2])/2,(t[:,2]+t[:,0])/2,t.mean(1)],1);u=y[f].astype(float);pred=np.stack([(u[:,0]+u[:,1])/2,(u[:,1]+u[:,2])/2,(u[:,2]+u[:,0])/2,u.mean(1)],1);actual=map0(pts.reshape(-1,3),mode,False).reshape(-1,4,3);return N(actual-pred).max(1)/S
er=np.load(D/'parent-chord-error1200.npz');marked=(np.maximum(er['fixed'],er['slide'])>.08);before={}
for mode in modes:
 r,bad=metric(X,orig[mode],F);before[mode]=r;marked|=bad
origN=len(X);parents=np.arange(len(F));parts=lab[F[:,0]];rows=[];print('initial marked',int(marked.sum()),flush=True)
for iteration in [1,2,3]:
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

 shape={};newMark=np.zeros(len(F),bool)
 for mode in modes:
  Y0=map0(X,mode);r,bad=metric(X,Y0,F);assert np.array_equal(X[:origN],rd('sourceFloat32').astype(float))and np.array_equal(Y0[:origN],orig[mode]);err=sampled(X,Y0,F,mode);newMark|=bad|(err>.04);r['sampledChordErrorMaxMm']=float(err.max());r['sampledChordErrorAbove04']=int((err>.04).sum());r['maxSourceRoundoffMm']=float(N(X-X.astype('<f4').astype(float)).max()/S);shape[mode]=r
  stem=f'common-adaptive-{mode}-{iteration}1200';np.savez_compressed(D/(stem+'.npz'),source=X,position=Y0,faces=F.astype('<u4'),parent=parents.astype('<u4'),part=parts.astype('<i4'));(D/(stem+'.f32')).write_bytes(Y0.tobytes())
 row={'level':iteration,'vertices':len(X),'faces':len(F),'shape':shape,'nextMarked':int(newMark.sum()),'sourceParentsExact':True,'originalVerticesExact':True};rows.append(row);print(row,flush=True);marked=newMark;(D/'common-adaptive1200.json').write_text(json.dumps({'scope':__doc__,'unrefined':before,'rows':rows,'releaseReady':False},indent=2))
 if not marked.any():break
