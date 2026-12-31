"""Recover exact new trap ambient chart files from original source +
compact coefficient archive. Preserve full original source/owner and
position byte identities without storing duplicate raw surfaces."""
from pathlib import Path
import numpy as np,json,hashlib,io,zipfile,sys
from scipy.sparse import coo_matrix
D=Path('../grid1400');R=Path('research/20261231-1400');P=D/'trap';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'trap-compare-manifest.json'));X=np.fromfile(P/'trap-rest-mm.f64','<f8').reshape(-1,3);assert H(X.tobytes())==m['sourceRestSHA']
labels=['trap-ambient-h24-p001-w0','traphom-h16-p100','traphom-h12-p000','trap-ambient-h24-p001-w0-boneguard','trap-ambient-h24-p001-w0-boneguard-neighbor']
def weights(X,lo,n,h):
 t=(X-lo)/h;i=np.floor(t).astype(int);i=np.minimum(i,n-2);u=t-i;assert (i>=0).all()and(i<n-1).all()and(u>=-1e-10).all()and(u<=1+1e-10).all()
 o=np.argsort(-u,axis=1,kind='stable');z=np.take_along_axis(u,o,axis=1);w=np.c_[1-z[:,0],z[:,0]-z[:,1],z[:,1]-z[:,2],z[:,2]]
 i1=i.copy();i1[np.arange(len(i)),o[:,0]]+=1;i2=i1.copy();i2[np.arange(len(i)),o[:,1]]+=1;j=np.ravel_multi_index(np.stack([i,i1,i2,i+1],1).transpose(2,0,1),tuple(n));return j,w
def recreate(q,label):
 a={k:q[k]for k in ['lo','n','step','field','referenceRotation']};j,w=weights(X,a['lo'],a['n'],float(a['step']))
 if label=='trap-ambient-h24-p001-w0':
  W=coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),len(a['field']))).tocsr();v=W@a['field']
 else:v=np.einsum('ij,ijk->ik',w,a['field'][j])
 a['position']=(v*S).astype('<f4');a['pinTrunk']=q['pinTrunk'];a['pinClavicle']=q['pinClavicle'];b=io.BytesIO();np.savez_compressed(b,**a);return b.getvalue()
mp=R/'trap-ambient-recovery1400.json'
if sys.argv[1]=='pack':
 out=io.BytesIO();rec=[]
 with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
  for label in labels:
   p=D/(label+'.npz');q=np.load(p);r=json.load(open(D/(label+'.json')));assert H(p.read_bytes())==r['fileSHA']
   b=io.BytesIO();np.savez_compressed(b,**{k:q[k]for k in q.files if k!='position'});a=b.getvalue();full=recreate(np.load(io.BytesIO(a)),label);assert H(full)==r['fileSHA'],label
   fn=label+'-coeff.npz';z.writestr(fn,a);rec.append({'label':label,'fileSHA':r['fileSHA'],'fieldSHA':r['fieldSHA'],'positionSHA':r['positionSHA'],'coefficientFile':fn,'coeffSHA':H(a)})
 raw=out.getvalue();parts=[]
 for i in range(0,len(raw),60000):
  p=R/f'trap-ambient-recovery1400.part{i//60000:02d}';b=raw[i:i+60000];p.write_bytes(b);parts.append({'file':p.name,'sha256':H(b),'bytes':len(b)})
 mp.write_text(json.dumps({'scope':__doc__,'sourceSHA':m['sourceRestSHA'],'archiveSHA':H(raw),'bytes':len(raw),'parts':parts,'records':rec,'releaseReady':False},indent=2));print('packed',len(parts),len(raw))
else:
 q=json.load(open(mp));assert q['sourceSHA']==m['sourceRestSHA'];data=b''
 for r in q['parts']:
  b=(R/r['file']).read_bytes();assert H(b)==r['sha256']and len(b)==r['bytes'];data+=b
 assert H(data)==q['archiveSHA']and len(data)==q['bytes']
 with zipfile.ZipFile(io.BytesIO(data))as z:
  assert z.testzip()is None
  for r in q['records']:
   a=z.read(r['coefficientFile']);assert H(a)==r['coeffSHA'];full=recreate(np.load(io.BytesIO(a)),r['label']);assert H(full)==r['fileSHA'];(D/(r['label']+'.npz')).write_bytes(full)
 print('all five original source-bound trap charts reconstructed exact')
