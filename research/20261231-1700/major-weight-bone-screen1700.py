"""Source raw rhomboid-major bone-depth screen on corresponding vertices,
edge midpoints and centroids for candidate charts. Not decoded surface
or release proof. Compare guide and immutable original source reserve."""
from pathlib import Path
import numpy as np,json,sys
s=Path('research/20261231-1630/dense-local-h2-bone1630.py').read_text()
s0=s[:s.index("seed='middle-a105")]+s[s.index("sr=json.load(open(R/'receipt.json'))"):s.index("out=[];summary=")]
exec(compile(s0,'bone-reader','exec'))
G=Path('../grid1700');P=D/'neighbor-raw1430';k='v58RhomboidMajor';p=next(x for x in sr['source']if x['id']==k);pose=next(x for x in sr['poses']if x['angle']==105)
X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);par=np.fromfile(P/f'{k}-parent.bin','<u4')
c=np.fromfile(R/'reference'/p['files']['rest']['name'],'<f4').reshape(-1,3)/S;q=np.fromfile(R/pose['files'][k]['name'],'<f4').reshape(-1,3)/S
guide=X+q[par]-c[par];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda x:np.r_[x,x[E].mean(1),x[F].mean(1)];X0=sample(X);N=len(X0);Y={'guide':sample(guide)}
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
for tag in sys.argv[1:]:
 z=np.load(D/(tag+'.npz'));j,w=weights(X0,z['lo'],z['n'],float(z['step']));Y[tag]=np.einsum('ij,ijk->ik',w,z['field'][j]);del j,w
out=[];summary={k:{'bad':0,'unresolved':0,'newVsGuide':0,'worseVsGuide':0,'maxExtraMm':0.}for k in Y};wit=[];checked=0
for bone,fn in bones.items():
 V,Fb=mesh(fn);lo=V.min(0);hi=V.max(0);rot=Rotation.from_quat(rig[bone]['q'])if bone in rig else Rotation.identity();p=np.array(rig[bone]['p'])/S if bone in rig else np.zeros(3);rest=np.array(rig[bone]['rest'])/S if bone in rig else np.zeros(3);posed={k:rot.inv().apply(y-p)+rest for k,y in Y.items()};checked+=1
 if not any(np.any(np.all((q>=lo)&(q<=hi),axis=1))for q in posed.values()):continue
 with nd.Mesh(V,Fb)as m:
  d0,u0=depth(m,X0,lo,hi);base=None
  for mode,y in posed.items():
   d,u=depth(m,y,lo,hi);delta=d-d0;bad=delta>.1
   if base is None:base=delta
   new=bad&(base<=.1);worse=delta>np.maximum(base,.1)+1e-6
   rec=dict(bone=bone,mode=mode,bad=int(bad.sum()),unresolved=int((u|u0).sum()),newVsGuide=int(new.sum()),worseVsGuide=int(worse.sum()),maxExtraMm=float(delta.max(initial=0)))
   out.append(rec);v=summary[mode]
   for k in ['bad','unresolved','newVsGuide','worseVsGuide']:v[k]+=rec[k]
   v['maxExtraMm']=max(v['maxExtraMm'],rec['maxExtraMm'])
   if bad.any():
    ids=np.flatnonzero(bad);top=ids[np.argsort(-delta[ids])[:10]]
    for i in top:wit.append(dict(bone=bone,mode=mode,index=int(i),sourceMm=X0[i].tolist(),sourceReserveMm=float(d0[i]),posedDepthMm=float(d[i]),additionalMm=float(delta[i])))
    np.savez_compressed(G/('major-'+bone+'-'+mode+'.npz'),adverse=ids.astype('<u4'),extraMm=delta[ids],sourceMm=X0[ids])
 print(bone,[v for v in out if v['bone']==bone],flush=True)
assert checked==82
rec=dict(scope=__doc__,angle=105,samples=N,checkedBones=checked,summary=summary,rows=out,topWitnesses=wit,seconds=time.time()-ts,releaseReady=False);(G/'major-weight-bone-screen1700.json').write_text(json.dumps(rec,indent=2));print(summary,flush=True)
