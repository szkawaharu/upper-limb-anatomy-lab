"""Independent whole-mesh Float32 shape scan at all actual sampled knots of
the shared parametric field + fixed time-linear velocity correction.
Exact source supports, shared coordinates and return checked. Sampled only."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
r=Path(__file__).parent;prev=r.parent/'recover0100';old=r.parent/'recover0030';S=.00555;N=lambda z:np.linalg.norm(z,axis=-1);f32=lambda z:(z*S).astype('<f4').astype(float)/S;H=lambda b:hashlib.sha256(b).hexdigest()
p=np.load(old/'start0030.npz');w=np.load(old/'parametric-pose90-linear-basis0030.npz');W=w['W'];fi=w['fixed'];v=np.load(old/'continuous-velocity0030.npz');rigs={a['elev']:a['bones']for a in json.load(open(old/'rig/p87-90-native0030.json'))['rows']};d=json.load(open(r.parent/'recover2330/native-source-supports2330.json'));G={};X=[];Y=[];owners=[];off=0;fixed=[]
for k in (0,7,8,9):
 q=np.load(r.parent/f'recover2030/lat90-sheet{k}-recovered2030.npz');a=q['X'];b=p[f'positions{k}'];f=q['F'];e=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);x=f32(a);L=N(x[e[:,1]]-x[e[:,0]]);A=N(np.cross(x[f[:,1]]-x[f[:,0]],x[f[:,2]]-x[f[:,0]]));z=x[f]-x.mean(0);vol=float(np.einsum('ij,ij->i',z[:,0],np.cross(z[:,1],z[:,2])).sum()/6);G[k]=(off,len(a),f,e,L,A,vol);X.append(a);Y.append(b);s=d['sheet'][str(k)];owners.extend(s['owners']);fixed.extend(np.asarray(s['fixed'],int)+off);off+=len(a)
X=np.concatenate(X);Y=np.concatenate(Y);D=np.zeros_like(Y);D[v['index']]=v['velocity'];reserve=np.load(old/'reserve3-correction0030.npz');U=np.zeros_like(Y);U[reserve['index']]=reserve['static'];V=np.zeros_like(Y);V[reserve['index']]=reserve['velocity'];ow=np.asarray(owners);assert np.array_equal(fi,np.asarray(fixed));i0=np.array(d['coincidentSourceCoordinates']['0']);i9=np.array(d['coincidentSourceCoordinates']['9'])+G[9][0];assert (D[fi]==0).all()and (D[i0]==0).all()and (D[i9]==0).all();rows=[]
ex=np.load(old/'extension2-quadratic0030.npz');E2=np.zeros_like(Y);E2[ex['index']]=ex['velocity'];ex3=np.load(old/'extension3-delta-quadratic0030.npz');E3=np.zeros_like(Y);E3[ex3['index']]=ex3['velocity'];assert (E2[fi]==0).all()and(E2[i0]==0).all()and(E2[i9]==0).all()
new=np.load(prev/'reserve4-linear-delta0100.npz');V4=np.zeros_like(Y);V4[new['index']]=new['velocity'];assert (V4[fi]==0).all()and(V4[i0]==0).all()and(V4[i9]==0).all()
bulk=np.zeros_like(Y);seed=np.load(prev/'sheet7-volume-seed87_0100.npz');o=G[7][0];bulk[o:o+G[7][1]]=seed['velocity'];ex4=np.load(prev/'extension87-local-ramp0100.npz');V5=np.zeros_like(Y);V5[ex4['index']]=ex4['velocity'];assert (bulk[fi]==0).all()and(V5[fi]==0).all()and(V5[i0]==0).all()and(V5[i9]==0).all();tau=.0625
def ramp(a):
 t=max(0.,88-a);return t*t/(2*tau) if t<=tau else t-tau/2
new=np.load(r/'reserve5-ramp-delta0130.npz');V6=np.zeros_like(Y);V6[new['index']]=new['velocity'];assert (V6[fi]==0).all()and(V6[i0]==0).all()and(V6[i9]==0).all()
new2=np.load(r/'reserve6-local-delta0130.npz');V7=np.zeros_like(Y);V7[new2['index']]=new2['velocity'];assert (V7[fi]==0).all()and(V7[i0]==0).all()and(V7[i9]==0).all()
new3=np.load(r/'reserve8-bone-ramp-delta0130.npz');V8=np.zeros_like(Y);V8[new3['index']]=new3['velocity'];assert (V8[fi]==0).all();
def local(a):return max(0.,87.5-a)**2*4
for a in sorted([a for a in rigs if a>=87],reverse=True):
 C=np.zeros((8,3));T=X[fi].copy()
 for j,n in enumerate(('scapula','humerus')):
  b=rigs[a][n];b0=rigs[90][n];center=np.asarray(b0['rest'])/S;Ra=Rotation.from_quat(b['q']).as_matrix();R0=Rotation.from_quat(b0['q']).as_matrix();rest=np.asarray(b['rest'])/S;pos=np.asarray(b['p'])/S;pos0=np.asarray(b0['p'])/S;C[4*j]=Ra@(center-rest)+pos-pos0;C[4*j+1:4*j+4]=(Ra-R0).T;m=ow==j+1;T[m]=Rotation.from_quat(b['q']).apply(X[fi[m]]-rest)+pos
 z=Y+W@C+(90-a)*D;z[fi]=T;z=z+U+(90-a)*V+max(0,89-a)**2*E2+max(0,89-a)**2*E3+(90-a)*V4+ramp(a)*bulk+ramp(a)*V5+ramp(a)*V6+local(a)*V7+ramp(a)*V8;assert np.array_equal(z[i0],z[i9]);assert np.array_equal(z[fi],T)
 if a==90:
  res=np.load(old/'reserve3-static0030.npz');assert all(np.array_equal(z[o:o+l],res[f'positions{k}'])for k,(o,l,*_)in G.items())
 if a==89.:
  end=np.load(prev/'reserve4-89-endpoint0100.npz');assert all(np.array_equal(z[o:o+l],end[f'positions{k}']) for k,(o,l,*_)in G.items())
 if a==87.:
  meta=json.load(open(r/'reserve8-87-recovery0130.json'));out={f'positions{k}':z[o:o+l]for k,(o,l,*_)in G.items()};assert all(H(v.tobytes())==meta['arrays'][k]for k,v in out.items());np.savez_compressed(r/'reserve8-87-restored0130.npz',**out);assert H((r/'reserve8-87-restored0130.npz').read_bytes())==meta['archiveSHA']
 if a==88.:
  end=np.load(prev/'reserve4-88-endpoint0100.npz');assert all(np.array_equal(z[o:o+l],end[f'positions{k}']) for k,(o,l,*_)in G.items())
 row=dict(angle=a,pins=877,seam=70,sheets=[])
 for k,(o,l,f,e,L,A,v0)in G.items():
  y=f32(z[o:o+l]);t=y[f];ar=N(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]))/A;er=N(y[e[:,1]]-y[e[:,0]])/L;tt=t-y.mean(0);vol=float(np.einsum('ij,ij->i',tt[:,0],np.cross(tt[:,1],tt[:,2])).sum()/6/v0);row['sheets'].append(dict(sheet=k,areaBad=int(((ar<.5)|(ar>2)).sum()),edgeBad=int(((er<.5)|(er>2)).sum()),minArea=float(ar.min()),maxArea=float(ar.max()),minEdge=float(er.min()),maxEdge=float(er.max()),volumeRatio=vol))
 rows.append(row);print('KNOT',a,[v['areaBad']+v['edgeBad']for v in row['sheets']],flush=True)
 (r/'verify-restore8_0130.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
assert len(rows)==97;print('SAMPLED ONLY, remaining bad occurrences',sum(x['areaBad']+x['edgeBad'] for row in rows for x in row['sheets']),sum(not .95<=x['volumeRatio']<=1.05 for row in rows for x in row['sheets']),flush=True)
