"""Exact endpoint three-pec audit against ordinary 17-muscle body, original
bone atlas samples, and verified actual rendering. Not a release candidate."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk,re,base64,io
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from PIL import Image
R=P('research');O=P('test-results/v077-three-endpoint-audit1200');O.mkdir(parents=True,exist_ok=True)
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
spec=sorted({tuple(sorted((a,b)))for a in names for b in body})
cross=[]
for a,b in spec:
 x,y=body[a],body[b];s0=pair(x['V'],x,y['V'],y,a==b);st=pair(x['Y'],x,y['Y'],y,a==b);can=pair(x.get('C',x['Y']),x,y.get('C',y['Y']),y,a==b)
 r={'pair':[a,b],'source':len(s0[0]),'stock':len(st[0]),'candidate':len(can[0]),'newVsSource':len(can[0]-s0[0]),'newVsStock':len(can[0]-st[0]),'newUncertainVsSource':len(can[1]-s0[1]),'newUncertainVsStock':len(can[1]-st[1])};cross.append(r);print('ENDPOINT_PAIR',json.dumps(r),flush=True)
shared=[]
def sssets(a):return ({(x['shared'],*z)for x in a for z in x.get('hits',[])},{(x['shared'],*z)for x in a for z in x.get('uncertain',[])})
for tag,B in [('common',body),('raw',raw)]:
 for id in names:
  x=B[id];a,b=sssets(audit(x['V'],x['F']));c,d=sssets(audit(x['C'],x['F']));r={'type':tag,'id':id,'sourceShared':len(a),'candidateShared':len(c),'newShared':len(c-a),'newSharedUncertain':len(d-b)};shared.append(r);print('ENDPOINT_SHARED',json.dumps(r),flush=True)
# Actual bone STL, from exact original Git pinned atlas used by ordinary viewer.
AT=P('/tmp/upper-limb-atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
html=P('index.html').read_text();manifest=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1))
bs=[(k,fn,fr['prep']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]]
for e in manifest:
 if e['id'] in ([f'R{i}'for i in range(3,10)]+[f'cartR{i}'for i in range(3,8)]+['sternalBody','xiphoid','manubrium']):bs.append((e['id'],e['file'],identity))
assert len(bs)==18
bones=[(k,Bone(fn,rig))for k,fn,rig in bs];boneRows=[]
for tag,B in [('common',body),('raw',raw)]:
 for id in names:
  z=B[id];F=z['F'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);fix=np.r_[z['pin'],z['pin'][E].all(1),z['pin'][F].all(1)]
  def sample(X):return np.concatenate([X,X[E].mean(1),X[F].mean(1)])
  Q0=sample(z['V']);Q1=sample(z['C']);QS=sample(z['Y'])
  out={'type':tag,'id':id,'samples':len(Q0),'bones':[]}
  for name,b in bones:
   p0=np.maximum(-b.signed(Q0,False,margin=.5),0);p1=np.maximum(-b.signed(Q1,True,margin=.5),0);ps=np.maximum(-b.signed(QS,True,margin=.5),0);d=p1-p0;e=ps-p0
   out['bones'].append({'name':name,'newOver.1':int((d>.1).sum()),'fixedOver.1':int(((d>.1)&fix).sum()),'maxAdditionalMm':float(max(d.max(),0)),'stockOver.1':int((e>.1).sum()),'newVsStockOver.1':int(((p1-ps)>.1).sum())})
  boneRows.append(out);print('ENDPOINT_BONE',json.dumps(out),flush=True)
# Full exact image receipt used for visual comparison; emit small thumbnail
# from actual screenshot montage, not generated anatomy.
comparison=json.load(open(V0/'comparison.json'));p=V0/'field-visual-shoulder.jpg';b=p.read_bytes();im=Image.open(p);im.thumbnail((1100,600));buf=io.BytesIO();im.save(buf,format='JPEG',quality=82);thumb=buf.getvalue();(O/'actual-comparison-thumb.jpg').write_bytes(thumb)
print('VISUAL_THUMB_SHA',H(thumb),flush=True)
enc=base64.b64encode(thumb).decode()
for i in range(0,len(enc),4000):print('VISUAL_THUMB_CHUNK',i//4000,enc[i:i+4000],flush=True)
out={'fullBodyPairs':cross,'shared':shared,'bone':boneRows,'visual':{'originalSHA':H(b),'thumbSHA':H(thumb),'comparison':comparison,'actualReceiptSHA':H((V0/'receipt.json').read_bytes()),'uploads':len(rv['upload']),'restoreExact':True},'releaseReady':False}
(O/'receipt.json').write_text(json.dumps(out,indent=2));print('ENDPOINT_SUMMARY',json.dumps({'pairCount':len(cross),'newVsSource':sum(x['newVsSource']for x in cross),'newVsStock':sum(x['newVsStock']for x in cross),'newUncertain':sum(x['newUncertainVsSource']for x in cross),'boneTotals':[{ 'id':x['id'],'type':x['type'],'newOver.1':sum(z['newOver.1']for z in x['bones']),'fixedOver.1':sum(z['fixedOver.1']for z in x['bones']),'maxAdditionalMm':max(z['maxAdditionalMm']for z in x['bones'])}for x in boneRows],'shared':shared,'visual':comparison}),flush=True)
