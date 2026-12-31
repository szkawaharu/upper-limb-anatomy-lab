"""Actual matched dual-vs-broad WebKit comparison at previously identified
surface/material witness pairs. Fixed-screen and reprojected fixed-source
material sample results distinct; no clinical or physical-device claim."""
from pathlib import Path
import numpy as np,json,gzip,sys,hashlib
from PIL import Image
from scipy.ndimage import map_coordinates
A,P,Old=map(Path,sys.argv[1:4]);tag=sys.argv[4] if len(sys.argv)>4 else 'direct-broad-normal0000';base='direct-close-dual2330';R=Path('research/20270101-0000');H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(A/'receipt.json'));m=json.load(open(P/'manifest.json'));old=json.load(open(Old/'receipt.json'));assert r['complete'] and old['complete'] and len(r['frames'])==len(old['frames'])==15 and not r['errors']
for i,j in [(0,1),(2,3),(4,5),(6,7),(8,1),(11,12),(13,14)]:
 a,b=r['frames'][i],old['frames'][j];assert all(a[k]==b[k]for k in ['camera','bones','fullPose','visible'])
 # Identical frames expected; report exact identity rather than assuming.
 assert a['capture']['sha']==b['capture']['sha'],(i,j,a['capture']['sha'],b['capture']['sha'])
def mesh(kind,mode):
 q=next(q for q in m['rows']if q['kind']==kind and q['mode']==mode);a=(P/q['hi']).read_bytes();b=(P/q['lo']).read_bytes();c=(P/q['f']).read_bytes();assert H(a)==q['highSHA'] and H(b)==q['lowSHA'] and H(c)==q['facesSHA'];X=np.frombuffer(a,'<f4').astype('<f8')+np.frombuffer(b,'<f4');assert H(X.tobytes())==q['decodedSHA']
 expected=json.load(open((R/(tag+'-parts.json'))if mode=='candidate'else Path('research/20261231-2330/direct-close-dual2330-parts.json')));x=next(i for i in expected['rows']if i['id']==kind);assert all(x[k]==q[k]for k in ['decodedSHA','highSHA','lowSHA','facesSHA'])
 return X.reshape(-1,3),np.frombuffer(c,'<u4').reshape(-1,3)
def project(v,c):
 z=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);z/=np.linalg.norm(z);x=np.cross([0,1,0],z);x/=np.linalg.norm(x);y=np.cross(z,x);v=v-np.asarray(c['target']);return np.c_[c['w']/2+v@x*c['h']/c['zoom'],c['h']/2-v@y*c['h']/c['zoom']]
w=json.load(gzip.open(R/'broad-band-witnesses0000.json.gz'));sel=json.load(gzip.open(R/'broad-normal-selected0000.json.gz'));keys={(q['muscle'],q['view'],tuple(q['facePair']),tuple(map(tuple,q['pixelPair'])))for q in sel}
rows=[];co=np.array([.2126,.7152,.0722])
for ii,yaw in enumerate([45,0]):
 i=11+ii*2;fs=r['frames'][i:i+2];assert fs[0]['camera']==fs[1]['camera'];c=fs[0]['camera'];ims=[]
 for k,f in enumerate(fs):
  im=np.array(Image.open(A/f'trap-compare-{i+k}.png').convert('RGBA'));assert H(im[::-1].tobytes())==f['capture']['sha'];ims.append(im[:,:,:3].astype(float))
 def sample(im,p,projected=False):
  ij=(p-.5 if projected else p)[:,::-1].T
  return np.stack([map_coordinates(im[:,:,j],ij,order=1,mode='constant',cval=0,prefilter=False)for j in range(3)],1)
 def red(x):return (x[:,0]>25)&(x[:,0]>1.3*x[:,1])&(x[:,0]>1.2*x[:,2])
 for k in ['v60DeltMid','v60DeltPost']:
  A0,F=mesh(k,'joint'if k=='v60DeltMid'else 'guard');B0,G=mesh(k,'candidate');assert np.array_equal(F,G)
  q=[q for q in w if q['view']==yaw and q['muscle']==k];u=[]
  for x in q:
   f=np.asarray(x['facePair']);bc=np.asarray(x['baryPair']);p=np.asarray(x['pixelPair']);v0=project(np.einsum('ij,ijk->ik',bc,A0[F[f]]),c);v1=project(np.einsum('ij,ijk->ik',bc,B0[F[f]]),c)
   e=float(np.max(np.abs(v0-(p+.5))));assert e<1e-6,e
   fixed=[sample(im,p)for im in ims];mov=[sample(im,pj,True)for im,pj in zip(ims,[v0,v1])]
   olddiff=float((fixed[0][1]-fixed[0][0])@co);assert abs(olddiff-x['actualLumaDelta'])<1e-6
   u.append(dict(selected=(k,yaw,tuple(f),tuple(map(tuple,p)))in keys,screenRed=all(red(z).all()for z in fixed),materialRed=all(red(z).all()for z in mov),screen=[abs(float((a[1]-a[0])@co))for a in fixed],material=[abs(float((a[1]-a[0])@co))for a in mov],maxPixelShift=float(np.max(np.linalg.norm(v1-v0,axis=1))),weight=abs(olddiff)*max(x['poseNormalAngle']-x['sourceNormalAngle']-4,0)**.8/(1+x['sourceDistanceMm']*.1)))
  def stats(v,key,redkey):
   a=[x for x in v if x[redkey]];z=np.array([x[key]for x in a]);wt=np.array([x['weight']for x in a]);return dict(total=len(v),validRed=len(a),mean=z.mean(0).tolist(),weightedMean=(np.sum(z*wt[:,None],axis=0)/wt.sum()).tolist(),improved=int((z[:,1]<z[:,0]-1e-6).sum()),worsened=int((z[:,1]>z[:,0]+1e-6).sum()),maxShift=max(x['maxPixelShift']for x in a))
  out=dict(view=yaw,muscle=k,allScreen=stats(u,'screen','screenRed'),allMaterial=stats(u,'material','materialRed'),selectedScreen=stats([x for x in u if x['selected']],'screen','screenRed'),selectedMaterial=stats([x for x in u if x['selected']],'material','materialRed'));rows.append(out);print(out,flush=True)
out=dict(scope=__doc__,tag=tag,exactPriorDualBaselineFrames=True,rows=rows,releaseReady=False);(A/'broad-actual-witness-proof0000.json').write_text(json.dumps(out,indent=2))
