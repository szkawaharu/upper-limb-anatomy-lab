"""Same original actual-body pose and bone surfaces; independently compare soft-bone guidance with previous candidate. Prior visual is source baseline only, not a new rendering."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk,re,base64,io
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from PIL import Image
R=P('research');O=P('test-results/v077-pec-bias-protect1400');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest();s=.00555
def folder(n):return next(x.parent for x in P('/tmp/'+n).rglob('receipt.json'))
G=folder('gap1200');A=folder('raw1200');C=folder('three1200');V0=folder('visual1200')
r=json.load(open(G/'receipt.json'));fr=next(x for x in r['frames']if x['pose']['tag']=='plane90')
rr=json.load(open(C/'receipt.json'))['rows'][0];rv=json.load(open(V0/'receipt.json'));assert rv['complete'];assert len(rv['upload'])==12 and all(x['facesExact']and x['pinsExact']for x in rv['upload'])
assert rv['frames'][0]['shots']['normal']['pngSHA']==rv['frames'][-1]['shots']['normal']['pngSHA']
for f in rv['frames']:
 for mode,x in f['shots'].items():assert H((V0/(f['tag']+'-'+mode+'.png')).read_bytes())==x['pngSHA']
names=['v60PecStern','v60PecAbd','v60PecClav'];candidates={}
for z in rr['sets']:
 p=C/z['file'];assert H(p.read_bytes())==z['sha256'];candidates[z['id'],z['raw']]=p
body={}
for m in rv['body']['rows']:
 out={}
 for field in ['positions','rest','faces','weights']:
  q=m[field];p=V0/q['path'];assert H(p.read_bytes())==q['sha'];dt='<u4'if field=='faces'else'<f4';out[field]=np.fromfile(p,dt)
 body[m['id']]={'V':out['rest'].reshape(-1,3).astype(float)/s,'Y':out['positions'].reshape(-1,3).astype(float)/s,'F':out['faces'].reshape(-1,3).astype(int),'pin':(out['weights']==0)|(out['weights']==1)}
assert len(body)==17
for id in names:
 z=body[id];X=np.fromfile(candidates[id,False],'<f4').reshape(-1,3);assert X.shape==z['Y'].shape and np.array_equal(X[z['pin']],(z['Y'][z['pin']]*s).astype('<f4'))
 z['C']=X.astype(float)/s
raw={}
for id in names:
 q=np.load(A/id/'source-raw-and-lift.npz');p=np.load(candidates[id,True]);assert np.array_equal(q['faces'],p['faces'])
 raw[id]={'V':q['positionsMm'],'Y':q['diagnosticLiftMm'],'C':p['positionsMm'],'F':q['faces'].astype(int),'pin':q['rawFixed0']|q['rawFixed1']}
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
ss=(R/'pec_shared_cone1100.py').read_text();exec(compile(ss[:ss.index('out={}')],'shared','exec'))
def pair(X,z,Y,y,self_=False):
 if not ((X.min(0)<=Y.max(0)+1e-7)&(Y.min(0)<=X.max(0)+1e-7)).all():return set(),set(),0
 return enumerate_pairs(X[z['F']],Y[y['F']],z['F']if self_ else None,y['F']if self_ else None,self_)


# Protect the source region implicated by new intersections or worsened
# penetration, while retaining a common spatial blend outside it. These are
# not new anatomical hard attachments; no source mesh or existing pin changes.
N=folder('bias1400');nr=json.load(open(N/'receipt.json'))['rows'][0];assert nr['name']=='threeShapeBias'
W=folder('wide1400');wr=json.load(open(W/'receipt.json'));row=next(x for x in wr['rows']if x['radiusMm']==20.0);files={x['name']:x['sha256'] for x in row['files']}
for rec in nr['sets']:
 id=rec['id'];p=N/rec['file'];assert H(p.read_bytes())==rec['sha256']
 if rec['raw']:
  z=raw[id];q=np.load(p);assert np.array_equal(q['faces'],z['F']);z['B']=q['positionsMm']
 else:z=body[id];z['B']=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/s
for typ,B in [('common',body),('raw',raw)]:
 for id in names:
  f=f'blend20-{typ}-{id}.npz';p=W/f;assert H(p.read_bytes())==files[f];q=np.load(p);z=B[id];assert np.array_equal(q['faces'],z['F']);z['P']=q['positionsMm'] if typ=='raw' else (q['positionsMm']*s).astype('<f4').astype(float)/s
  assert np.array_equal(z['P'][z['pin']],z['B'][z['pin']]) and np.array_equal(z['P'][z['pin']],z['C'][z['pin']])
# Actual bone atlas and previous ordinary body are byte-pinned.
# Actual bone STL, from exact original Git pinned atlas used by ordinary viewer.
AT=P('/tmp/upper-limb-atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
html=P('index.html').read_text();manifest=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1))
bs=[(k,fn,fr['prep']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]]
for e in manifest:
 if e['id'] in ([f'R{i}'for i in range(3,10)]+[f'cartR{i}'for i in range(3,8)]+['sternalBody','xiphoid','manubrium']):bs.append((e['id'],e['file'],identity))
assert len(bs)==18
bones=[(k,Bone(fn,rig))for k,fn,rig in bs]
bad=[];witnessStats=[]
fullSpec=sorted({tuple(sorted((a,b)))for a in names for b in body})
rawSpec=[(a,b)for i,a in enumerate(names)for b in names[i:]]
pairBase={};boneBase={}
def sample(z,X):
 F=z['F'];E=z['E'];return np.concatenate([X,X[E].mean(1),X[F].mean(1)])
for typ,B in [('common',body),('raw',raw)]:
 for id in names:
  z=B[id];F=z['F'];z['E']=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Q0=sample(z,z['V']);Qp=sample(z,z['P']);Qb=sample(z,z['B']);baseR={}
  for k,b in bones:
   rest=np.maximum(-b.signed(Q0,False,margin=.5),0);old=np.maximum(-b.signed(Qp,True,margin=.5),0);new=np.maximum(-b.signed(Qb,True,margin=.5),0);badidx=np.flatnonzero((new-old)>.1)
   if len(badidx):
    bad.extend(Q0[badidx]);witnessStats.append({'type':typ,'id':id,'bone':k,'worseSamples':len(badidx),'maxIncreaseMm':float((new-old)[badidx].max())})
   baseR[k]=(rest,old)
  boneBase[typ,id]=baseR
 for a,b in (fullSpec if typ=='common'else rawSpec):
  x,y=B[a],B[b];p=pair(x.get('P',x['Y']),x,y.get('P',y['Y']),y,a==b);q=pair(x.get('B',x['Y']),x,y.get('B',y['Y']),y,a==b)
  pairBase[typ,a,b]=p
  new=(q[0]-p[0])|(q[1]-p[1])
  if new:
   ab=np.array(sorted(new),int)
   if a in names:bad.extend(x['V'][x['F'][ab[:,0]]].reshape(-1,3))
   if b in names:bad.extend(y['V'][y['F'][ab[:,1]]].reshape(-1,3))
   witnessStats.append({'type':typ,'pair':[a,b],'newPairs':len(new)})
bad=np.unique(np.asarray(bad),axis=0)
from scipy.spatial import cKDTree
tree=cKDTree(bad);print('BIAS_PROTECT_WITNESSES',json.dumps({'uniqueSourcePoints':len(bad),'counts':witnessStats}),flush=True)
for typ,B in [('common',body),('raw',raw)]:
 for id in names:B[id]['gateDistance']=tree.query(B[id]['V'])[0]
def smooth(x):
 x=np.clip(x,0,1);return x*x*(3-2*x)
out=[]
for rad in [6.,12.,24.]:
 rows=[];pairRows=[]
 for typ,B in [('common',body),('raw',raw)]:
  for id in names:
   z=B[id];w=smooth(z['gateDistance']/rad);X=z['P']+(z['B']-z['P'])*w[:,None]
   if typ=='common':X=(X*s).astype('<f4').astype(float)/s
   assert np.array_equal(X[z['pin']],z['P'][z['pin']]);z['D']=X
   Q=sample(z,X);bb=[];fix=np.r_[z['pin'],z['pin'][z['E']].all(1),z['pin'][z['F']].all(1)]
   for k,b in bones:
    rest,old=boneBase[typ,id][k];n=np.maximum(-b.signed(Q,True,margin=.5),0);d=old-rest;e=n-rest
    bb.append({'bone':k,'oldCount':int((d>.1).sum()),'count':int((e>.1).sum()),'oldMax':float(max(d.max(),0)),'max':float(max(e.max(),0)),'worse':int(((n-old)>.1).sum()),'fixed':int(((e>.1)&fix).sum())})
   delta=norm(X-z['P']);target=norm(z['B']-z['P']);row={'type':typ,'id':id,'radius':rad,'movedMoreThan1mm':int((delta>1).sum()),'maxMoveMm':float(delta.max()),'meanFractionOfTargetDisplacement':float(delta.sum()/max(target.sum(),1e-12)),'bone':bb};rows.append(row)
   print('BIAS_PROTECT_BONE',json.dumps({'type':typ,'id':id,'radius':rad,'meanFraction':row['meanFractionOfTargetDisplacement'],'old':sum(k['oldCount']for k in bb),'new':sum(k['count']for k in bb),'oldMax':max(k['oldMax']for k in bb),'max':max(k['max']for k in bb),'worse':sum(k['worse']for k in bb),'fixed':sum(k['fixed']for k in bb)}),flush=True)
  for a,b in (fullSpec if typ=='common'else rawSpec):
   x,y=B[a],B[b];base=pairBase[typ,a,b];new=pair(x.get('D',x['Y']),x,y.get('D',y['Y']),y,a==b)
   r={'type':typ,'pair':[a,b],'new':len(new[0]-base[0]),'unresolved':len(new[1]-base[1]),'removed':len(base[0]-new[0])};pairRows.append(r)
   if r['new']or r['unresolved']:print('BIAS_PROTECT_PAIR',json.dumps({'radius':rad,**r}),flush=True)
 rec={'radius':rad,'rows':rows,'pairRows':pairRows,'newPairs':sum(r['new']for r in pairRows),'newUnresolved':sum(r['unresolved']for r in pairRows),'files':[],'releaseReady':False}
 for typ,B in [('common',body),('raw',raw)]:
  for id in names:
   z=B[id];f=O/f'protect-bias{rad:g}-{typ}-{id}.npz';np.savez_compressed(f,positionsMm=z['D'],faces=z['F']);rec['files'].append({'name':f.name,'sha256':H(f.read_bytes())})
 out.append(rec);print('BIAS_PROTECT_SUMMARY',json.dumps({'radius':rad,'newPairs':rec['newPairs'],'newUnresolved':rec['newUnresolved']}),flush=True)
 (O/'receipt.json').write_text(json.dumps({'scope':'Research only; all existing pins and original face arrays exact; source point gate avoids harmful bias regions, material and continuous checks remain','witnessStats':witnessStats,'uniqueSourceWitnesses':len(bad),'rows':out,'releaseReady':False},indent=2))
