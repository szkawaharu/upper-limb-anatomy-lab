"""Same original actual-body pose and bone surfaces; independently compare soft-bone guidance with previous candidate. Prior visual is source baseline only, not a new rendering."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk,re,base64,io
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from PIL import Image
R=P('research');O=P('test-results/v077-three-bias-bones1400');O.mkdir(parents=True,exist_ok=True)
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

S=folder('bias1400');sr=json.load(open(S/'receipt.json'))['rows'][0];assert sr['name']=='threeShapeBias'
for z in sr['sets']:
 id=z['id'];p=S/z['file'];assert H(p.read_bytes())==z['sha256']
 if z['raw']:
  q=np.load(p);r=raw[id];assert np.array_equal(q['faces'],r['F']);r['D']=q['positionsMm'];assert np.array_equal(r['D'][r['pin']],r['C'][r['pin']])
 else:
  r=body[id];r['D']=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/s;assert np.array_equal(r['D'][r['pin']],r['C'][r['pin']])
# Actual bone STL, from exact original Git pinned atlas used by ordinary viewer.
AT=P('/tmp/upper-limb-atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
html=P('index.html').read_text();manifest=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1))
bs=[(k,fn,fr['prep']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]]
for e in manifest:
 if e['id'] in ([f'R{i}'for i in range(3,10)]+[f'cartR{i}'for i in range(3,8)]+['sternalBody','xiphoid','manubrium']):bs.append((e['id'],e['file'],identity))
assert len(bs)==18
bones=[(k,Bone(fn,rig))for k,fn,rig in bs];boneRows=[];witness=[]
for tag,B in [('common',body),('raw',raw)]:
 for id in names:
  z=B[id];F=z['F'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);fix=np.r_[z['pin'],z['pin'][E].all(1),z['pin'][F].all(1)]
  def sample(X):return np.concatenate([X,X[E].mean(1),X[F].mean(1)])
  Q0=sample(z['V']);Q1=sample(z['C']);Q2=sample(z['D']);QS=sample(z['Y'])
  out={'type':tag,'id':id,'samples':len(Q0),'bones':[]}
  for name,b in bones:
   p0=np.maximum(-b.signed(Q0,False,margin=.5),0);p1=np.maximum(-b.signed(Q1,True,margin=.5),0);ps=np.maximum(-b.signed(QS,True,margin=.5),0);p2=np.maximum(-b.signed(Q2,True,margin=.5),0);d=p1-p0;e=ps-p0;f=p2-p0
   bad=np.flatnonzero((p2-p1)>.1)
   if len(bad):
    sel=bad[np.argsort((p2-p1)[bad])[-min(160,len(bad)):]]
    witness.append({'id':id,'type':tag,'bone':name,'count':len(bad),'sourcePointsMm':Q0[sel].tolist(),'oldExtraMm':d[sel].tolist(),'newExtraMm':f[sel].tolist(),'increaseMm':(p2-p1)[sel].tolist()})
   out['bones'].append({'name':name,'newOver.1':int((d>.1).sum()),'fixedOver.1':int(((d>.1)&fix).sum()),'maxAdditionalMm':float(max(d.max(),0)),'stockOver.1':int((e>.1).sum()),'newVsStockOver.1':int(((p1-ps)>.1).sum()),'softNewOver.1':int((f>.1).sum()),'softFixedOver.1':int(((f>.1)&fix).sum()),'softMaxAdditionalMm':float(max(f.max(),0)),'softImprovedOver.1':int(((p1-p2)>.1).sum()),'softWorsenedOver.1':int(((p2-p1)>.1).sum())})
  boneRows.append(out);print('ENDPOINT_BONE',json.dumps(out),flush=True)

(O/'receipt.json').write_text(json.dumps({'boneRows':boneRows,'witness':witness,'releaseReady':False},indent=2))
for x in boneRows:
 print('BIAS_BONE_SUMMARY',json.dumps({'id':x['id'],'type':x['type'],'old':sum(z['newOver.1']for z in x['bones']),'soft':sum(z['softNewOver.1']for z in x['bones']),'oldMax':max(z['maxAdditionalMm']for z in x['bones']),'softMax':max(z['softMaxAdditionalMm']for z in x['bones']),'improved':sum(z['softImprovedOver.1']for z in x['bones']),'worse':sum(z['softWorsenedOver.1']for z in x['bones']),'fixed':sum(z['softFixedOver.1']for z in x['bones'])}),flush=True)
# All visible 17-material pairs affected by the 3 pectoralis surfaces.
# Use exact GPU Float32 arrays from the visual candidate.
pairRows=[]
spec=sorted({tuple(sorted((a,b)))for a in names for b in body})
for a,b in spec:
 x,y=body[a],body[b];base=pair(x.get('C',x['Y']),x,y.get('C',y['Y']),y,a==b);new=pair(x.get('D',x['Y']),x,y.get('D',y['Y']),y,a==b);source=pair(x['V'],x,y['V'],y,a==b)
 row={'pair':[a,b],'newRelative':len(new[0]-base[0]),'newUnresolvedRelative':len(new[1]-base[1]),'removed':len(base[0]-new[0]),'newVsSource':len(new[0]-source[0])};pairRows.append(row)
 if row['newRelative']or row['newUnresolvedRelative']:print('BIAS_BODY_PAIR',json.dumps(row),flush=True)
print('BIAS_BODY_SUMMARY',json.dumps({'pairs':len(pairRows),'newRelative':sum(x['newRelative']for x in pairRows),'newUnresolvedRelative':sum(x['newUnresolvedRelative']for x in pairRows),'newVsSource':sum(x['newVsSource']for x in pairRows)}),flush=True)
(O/'receipt.json').write_text(json.dumps({'boneRows':boneRows,'witness':witness,'fullBodyPairs':pairRows,'releaseReady':False},indent=2))
