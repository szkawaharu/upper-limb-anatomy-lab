"""Feasibility of conforming tetra material for labelled principal pectoralis
union with every original principal hard support retained as a boundary or
interior point. Original minor components/labels remain untouched. A positive
rest material mesh alone is not physical pose acceptance.
"""
from pathlib import Path as P
import numpy as np,json,hashlib
from scipy.spatial import cKDTree
R=P('research');O=P('test-results/v077-pec-union-tets1330');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
A=folder('pecraw1130');U=folder('unionlabel1330');ref=U/'union-labelled-principal-diagnostic.npz';r=json.load(open(U/'receipt.json'));assert H(ref.read_bytes())==r['union']['labelledSHA'];q=np.load(ref);V=q['positionsMm'];F=q['faces'].astype(int);regions=q['region'];parent=q['originalFace']
names=['v60PecStern','v60PecAbd','v60PecClav'];allFixed=[];flags=[];sourceIDs=[]
for k in names:
 q0=np.load(A/k/'source-raw-and-lift.npz')
 if k=='v60PecAbd':major=np.arange(len(q0['positionsMm']))
 else:major=np.load(next(P('/tmp/'+('stern'if k=='v60PecStern'else'clav')+'-tets1130').rglob('quality-exact-tets.npz')))['rawMajorIndices']
 p0=q0['rawFixed0'][major];p1=q0['rawFixed1'][major];fix=p0|p1;allFixed.extend(q0['positionsMm'][major][fix]);flags.extend(np.where(p1[fix],1,0));sourceIDs.extend([(k,int(j))for j in major[fix]])
X=np.array(allFixed);flags=np.array(flags);T,first,inv=np.unique(X,axis=0,return_index=True,return_inverse=True);flag=flags[first];assert np.array_equal(flag[inv],flags)
tree=cKDTree(V);d,idx=tree.query(T);boundary=d==0;inside=T[~boundary]
tri=V[F]
def winding(p):
 a,b,c=(tri-p).transpose(1,0,2);na=np.linalg.norm(a,axis=1);nb=np.linalg.norm(b,axis=1);nc=np.linalg.norm(c,axis=1);num=np.einsum('ij,ij->i',a,np.cross(b,c));den=na*nb*nc+np.einsum('ij,ij->i',a,b)*nc+np.einsum('ij,ij->i',b,c)*na+np.einsum('ij,ij->i',c,a)*nb
 return float(np.arctan2(num,den).sum()/(2*np.pi))
wi=np.array([winding(p)for p in inside]);good=np.abs(wi-1)<1e-4
pinInfo={'totalPrincipalPinCopies':len(X),'unique':len(T),'exactBoundary':int(boundary.sum()),'nonBoundary':len(inside),'windingInside':int(good.sum()),'other':int((~good).sum())}
print('UNION_TET_PINS',json.dumps(pinInfo),flush=True)
if not good.all(): (O/'receipt.json').write_text(json.dumps({'pinInfo':pinInfo,'releaseReady':False},indent=2));raise SystemExit(0)
seed_points=inside
tg=(R/'pec_stern_constrained_tets1130.py').read_text();tg=tg[:tg.index('delta=json.loads')].replace('seeds=np.empty((0,3),float)','seeds=seed_points').replace('timeout=110','timeout=180')
exec(compile(tg,'original tetra generator','exec'))
O=P('test-results/v077-pec-union-tets1330');O.mkdir(parents=True,exist_ok=True)
out=[]
for opt,kind in [('-pYQ','plain'),('-pYq1.4Q','quality')]:
 D=O/kind;D.mkdir(exist_ok=True);rr,dat=check_mesh(V,F,D,kind,opt);print('UNION_TET_RESULT',json.dumps({'kind':kind,**rr}),flush=True)
 if dat is not None:
  W,E,I,de,_,vol0=dat;E[de<0]=E[de<0][:,[1,0,2,3]];de,_=det(W,E);assert (de>0).all()
  dd,ix=cKDTree(W).query(T);rr['pinAllExact']=bool(np.array_equal(W[ix],T));rr['outerBoundaryExact']=bool(np.array_equal(W[I],V));rr['maxPinErrorMm']=float(dd.max())
  if rr['pinAllExact']and rr['outerBoundaryExact']:
   f=D/'union-principal-material.npz';np.savez_compressed(f,nodesMm=W,elements=E,boundaryIndices=I,restVolume=de/6,unionFaces=F,region=regions,originalFace=parent,uniquePinIndices=ix,pinFlag=flag,originalPinMap=inv);rr['sha256']=H(f.read_bytes())
  print('UNION_TET_PIN_CHECK',json.dumps({'kind':kind,**rr}),flush=True)
 out.append({'kind':kind,**rr});(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'pinInfo':pinInfo,'options':out,'releaseReady':False},indent=2))
