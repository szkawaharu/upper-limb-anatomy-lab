"""Alternative interior tetra mesh of actual abdominal pectoralis, preserving
all source surface triangles and pins exactly. Compare same stored boundary
poses and same common-field integration on new interior points. No release
claim or relaxation of previous material/contact checks."""
from pathlib import Path as P
import numpy as np,json,time
R=P('research')
field=(R/'pec_three_early_stage1200.py').read_text()
exec(compile(field[:field.index("src=(R/")],'exact original spatial field','exec'))
exec(compile(field[field.index('def advance('):field.index('def combine(')],'original integration','exec'))
src=(R/'pec_three_early_contact2_1200.py').read_text();exec(compile(src[:src.index('src=(R/')],'material source','exec'))
O=P('test-results/v077-abd-seeded-material1230');O.mkdir(parents=True,exist_ok=True)
# Use same source tetra generator and verified boundary/closed volume checks,
# only supply interior seeds. This cannot alter the visible surface.
tg=(R/'pec_stern_constrained_tets1130.py').read_text()
tg=tg[:tg.index('delta=json.loads')].replace('seeds=np.empty((0,3),float)','seeds=seed_points')
exec(compile(tg,'source tetra generator','exec'))
O=P('test-results/v077-abd-seeded-material1230');O.mkdir(parents=True,exist_ok=True)
from determinant_guard0930 import determinant_coefficients,positive_segment
k='v60PecAbd';i=names.index(k);m=mats[k];W0=m['W'];E0=m['E'];I0=m['I'];V=raw[k]['V'];F=raw[k]['F'];assert np.array_equal(W0[I0],V)
saved={}
for a in [.02,.12]:
 z=np.load(EARLY_DIR/f'diagnostic-a{a:g}.npz');assert np.array_equal(z['offset'],off);X=z['coordinatesMm'][off[i+3]:off[i+4]];surf=z['coordinatesMm'][off[i]:off[i+1]];assert np.array_equal(X[I0],surf)
 J0=np.linalg.det(np.stack([X[E0[:,j]]-X[E0[:,0]]for j in (1,2,3)],axis=2)@m['inv']);saved[a]=(X,surf,J0)
bad=np.flatnonzero((saved[.12][2]<.5)|(saved[.12][2]>2));neg=np.flatnonzero(saved[.12][2]<=0)
baseSeed=W0[E0[bad]].mean(1);negNode=np.unique(E0[neg]);ring=np.flatnonzero(np.isin(E0,negNode).any(1));ringSeed=W0[E0[ring]].mean(1)
# Seeds are strict interior convex combinations of source tets. No boundary
# vertex is added, moved, or converted to a different attachment.
schedule=[.00025,.000625,.00125,.0025,.005,.01,.02,.04,.08,.12]
out=[]
for kind,seed_points,opt in [('quality',np.empty((0,3)),'-pYq1.4Q'),('badSeeds',np.unique(baseSeed,axis=0),'-pYq1.4Q'),('ringSeeds',np.unique(np.vstack([baseSeed,ringSeed]),axis=0),'-pYq1.4Q')]:
 D=O/kind;D.mkdir(exist_ok=True);rec,dat=check_mesh(V,F,D,kind,opt);print('SEEDED_MESH',kind,json.dumps(rec),flush=True)
 row={'kind':kind,'mesh':rec,'poses':[]};out.append(row)
 if dat is None:
  (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2));continue
 W,E,I,de,_,vol=dat;E[de<0]=E[de<0][:,[1,0,2,3]];de0,D0=det(W,E);assert (de0>0).all()
 assert np.array_equal(W[I],V),'original boundary coordinates not exact'
 inv=np.linalg.inv(D0);inside=np.setdiff1d(np.arange(len(W)),I);U=W[inside].copy()
 newDist,mapOld=cKDTree(W0).query(W[inside]);oldExact=np.array_equal(W[inside][newDist==0],W0[mapOld[newDist==0]]);assert oldExact
 f=D/'rest.npz';np.savez_compressed(f,nodesMm=W,elements=E,boundaryIndices=I,restVolume=de0/6,rawMajorIndices=np.arange(len(V)));row['restSHA']=H(f.read_bytes())
 last=0.
 for a in schedule:
  n=max(1,int(np.ceil((a-last)/.0025)));fine=advance(U,last,a,2*n);U=fine;last=a
  if a not in saved:continue
  X0,S,Jold=saved[a];X=np.empty_like(W);X[I]=S;X[inside]=U;assert np.array_equal(X[I],S)
  same=newDist==0;maxDiff=float(np.linalg.norm(U[same]-X0[mapOld[same]],axis=1).max())if same.any()else 0.
  Dp=np.stack([X[E[:,j]]-X[E[:,0]]for j in (1,2,3)],axis=2)@inv;Jmat=np.linalg.det(Dp);d=Dp-np.eye(3);band=(Jmat<.5)|(Jmat>2);bad0=Jmat<=0;surface=np.zeros(len(W),bool);surface[I]=True;numInterior=(~surface[E]).sum(1)
  res={'a':a,'oldElements':len(Jold),'oldNonpositive':int((Jold<=0).sum()),'oldBandOut':int(((Jold<.5)|(Jold>2)).sum()),'newElements':len(Jmat),'newNonpositive':int(bad0.sum()),'newBandOut':int(band.sum()),'negativeRestVolumeMm3':float((de0[bad0]/6).sum()),'bandOutRestVolumeMm3':float((de0[band]/6).sum()),'minJ':float(Jmat.min()),'maxJ':float(Jmat.max()),'negativeInteriorHistogram':np.bincount(numInterior[bad0],minlength=5).tolist(),'positiveStraightFromRest':bool(positive_segment(determinant_coefficients(np.broadcast_to(np.eye(3),Dp.shape),d),1.)),'boundaryPoseExact':True,'identicalInteriorSourceVertices':int(same.sum()),'matchingOldInteriorMaxMm':maxDiff}
  row['poses'].append(res);print('SEEDED_MATERIAL',kind,json.dumps(res),flush=True)
  f=D/f'pose-a{a:g}.npz';np.savez_compressed(f,nodesMm=X);res['poseSHA']=H(f.read_bytes())
  (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
 (O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
