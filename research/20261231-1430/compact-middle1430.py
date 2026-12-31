"""Preserve exact compact middle chart coefficients and recreate guard
field's raw high position from immutable source on demand."""
from pathlib import Path
import numpy as np,json,hashlib,sys,io
D=Path('../grid1400');P=D/'neighbor-raw1430';R=Path('research/20261231-1430');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;tag='middle-separate-a60-h16-1430-ray0.25-boneguard1430'
src=np.fromfile(P/'v59TrapMiddle-rest64.bin','<f8').reshape(-1,3);X=src/S;owner=np.fromfile(P/'v59TrapMiddle-parent.bin','<u4')
def weights(v,lo,n,h):
 t=(v-lo)/h;i=np.floor(t).astype(int);i=np.minimum(i,n-2);u=t-i;assert (i>=0).all()and(i<n-1).all()and(u>=-1e-10).all()and(u<=1+1e-10).all()
 o=np.argsort(-u,axis=1,kind='stable');q=np.take_along_axis(u,o,axis=1);w=np.c_[1-q[:,0],q[:,0]-q[:,1],q[:,1]-q[:,2],q[:,2]];i1=i.copy();i1[np.arange(len(i)),o[:,0]]+=1;i2=i1.copy();i2[np.arange(len(i)),o[:,1]]+=1;j=np.ravel_multi_index(np.stack([i,i1,i2,i+1],1).transpose(2,0,1),tuple(n));return j,w
def recreate(a):
 j,w=weights(X,a['lo'],a['n'],float(a['step']));p=(np.einsum('ij,ijk->ik',w,a['field'][j])*S).astype('<f4');b=io.BytesIO();np.savez_compressed(b,lo=a['lo'],n=a['n'],step=a['step'],field=a['field'],referenceRotation=a['referenceRotation'],position=p,pinScapula=a['pinScapula']);return b.getvalue()
p=R/(tag+'-coeff.npz');m=R/'middle-guard-recovery1430.json'
if sys.argv[1]=='pack':
 z=np.load(D/(tag+'.npz'));b=io.BytesIO();np.savez_compressed(b,**{k:z[k]for k in z.files if k!='position'});coeff=b.getvalue();p.write_bytes(coeff);actual=recreate(np.load(io.BytesIO(coeff)));want=(D/(tag+'.npz')).read_bytes();assert actual==want
 m.write_text(json.dumps({'scope':__doc__,'mode':tag,'rawSourceWorldSHA':H(src.tobytes()),'rawParentSHA':H(owner.tobytes()),'coeffSHA':H(coeff),'fullSHA':H(want),'bytes':len(coeff),'releaseReady':False},indent=2))
else:
 q=json.load(open(m));coeff=p.read_bytes();assert H(src.tobytes())==q['rawSourceWorldSHA']and H(owner.tobytes())==q['rawParentSHA']and H(coeff)==q['coeffSHA'];a=recreate(np.load(io.BytesIO(coeff)));assert H(a)==q['fullSHA'];(D/(tag+'.npz')).write_bytes(a)
print('middle compact exact',tag)
