"""Independent stable affected-child bone sample comparison on actual
split-encoded baseline/candidate surfaces, all82 bones screened. Both
muscle->bone and reciprocal bone->muscle source reserve. Unchanged
geometry is exact by decoded byte equality; this is a sampled local
screen, not full continuous or clinical clearance."""
from pathlib import Path
import numpy as np,json,hashlib,re,sys,importlib.util,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
G=Path('../grid1900');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[1];baseD=Path('../grid1400/deltoid-fresh1351830-parts');candD=Path('../grid1400')/(tag+'-deltoid-parts');baseS=G/'base1900-serratus-part';candS=G/(tag+'-serratus-part')
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
sr=json.load(open('/tmp/stock-midpoint0030/receipt.json'));rig=next(q['meta']['bones']for q in sr['poses']if q['angle']==135)
ix={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bn={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bn.update({x['id']:x['file']for x in mm});assert len(bn)==82
B=[]
for k,fn in bn.items():
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ix[p.stem]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();o=rd.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);U=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);q=rig.get(k);rot=Rotation.from_quat(q['q'])if q else Rotation.identity();bp=np.asarray(q['p'])/S if q else np.zeros(3);br=np.asarray(q['rest'])/S if q else np.zeros(3);Z=rot.apply(U-br)+bp;B.append((k,U,F,rot,bp,br,Z))
def read(p,t,sha=None):
 b=p.read_bytes()
 if sha:assert H(b)==sha,p
 return np.frombuffer(b,t).reshape(-1,3)
def samp(V,F):
 I=np.unique(F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);return np.r_[V[I],V[E].mean(1),V[F].mean(1)]
def bbox(X,lo,hi,pad=0):return ((X>=lo-pad)&(X<=hi+pad)).all(1)
def reserve(M,X,V):
 d=np.zeros(len(X));u=np.zeros(len(X),bool);sel=bbox(X,V.min(0),V.max(0),1.)
 if sel.any():
  q,_,_,f,_=M.query(X[sel],threads=3);d[sel]=np.maximum(-q,0);u[sel]=(f!=0)&(abs(q)>1e-6)
 return d,u
rows=[];surfaces=[]
def metrics(k,bone,direction,base,cand,res,unc):
 a=np.maximum(-base,0)-res;b=np.maximum(-cand,0)-res
 return dict(muscle=k,bone=bone,direction=direction,samples=len(a),before=int((a>.1).sum()),after=int((b>.1).sum()),newAdverse=int(((a<=.1)&(b>.1)).sum()),existingWorsenedP005=int(((a>.1)&(b>a+.005)).sum()),uncertain=int(unc.sum()),maxBefore=float(a.max(initial=0)),maxAfter=float(b.max(initial=0)))
for k in ['v60DeltMid','v60DeltPost','v58Serratus']:
 if k=='v58Serratus':
  a=json.load(open(baseS/'receipt.json'));b=json.load(open(candS/'receipt.json'));pre,post=baseS,candS;prefix='';pkeys=('sourceOriginalSHA','sourceFacesSHA','sourceMmSHA','facesSHA','parentsSHA')
 else:
  a=next(q for q in json.load(open(baseD/'receipt.json'))['rows']if q['id']==k);b=next(q for q in json.load(open(candD/'receipt.json'))['rows']if q['id']==k);pre,post=baseD,candD;prefix=k+'-';pkeys=('sourceWorldOrMmSHA','sourceFacesSHA','sourceMmSHA','facesSHA','parentSHA')
 assert all(a[x]==b[x]for x in pkeys)
 X=read(pre/(prefix+'source-mm.bin'),'<f8',a['sourceMmSHA']);F=read(pre/(prefix+'faces.bin'),'<u4',a['facesSHA']);A=read(pre/(prefix+'decoded.bin'),'<f8',a['decodedSHA']);V=read(post/(prefix+'decoded.bin'),'<f8',b['decodedSHA']);mv=(A!=V).any(1);af=F[mv[F].any(1)];surface=dict(muscle=k,vertices=len(A),changedVertices=int(mv.sum()),changedFaces=len(af));surfaces.append(surface)
 if not len(af):continue
 A=A/S;V=V/S;O=read(pre/(prefix+'source-original.bin'),'<f8',a[pkeys[0]]);O=np.c_[-(O[:,0]+14),1.7/S+O[:,2]-1341,O[:,1]+72+.08/S];OF=read(pre/(prefix+'source-faces.bin'),'<u4',a['sourceFacesSHA'])
 x=samp(X,af);y0=samp(A,af);y1=samp(V,af);assert len(x)==len(y0)==len(y1);lo=np.minimum(y0.min(0),y1.min(0))-1;hi=np.maximum(y0.max(0),y1.max(0))+1
 with nd.Mesh(A,F)as M0,nd.Mesh(V,F)as M1,nd.Mesh(O,OF)as OM:
  for bone,U,BF,rot,bp,br,Z in B:
   if (Z.max(0)<lo).any()or(Z.min(0)>hi).any():continue
   Q0=rot.inv().apply(y0-bp)+br;Q1=rot.inv().apply(y1-bp)+br;sel=bbox(Q0,U.min(0),U.max(0),1.)|bbox(Q1,U.min(0),U.max(0),1.)
   if sel.any():
    with nd.Mesh(U,BF)as bm:
     res,ru=reserve(bm,x[sel],U);d0,_,_,f0,_=bm.query(Q0[sel],threads=3);d1,_,_,f1,_=bm.query(Q1[sel],threads=3)
    unc=ru|((f0!=0)&(abs(d0)>1e-6))|((f1!=0)&(abs(d1)>1e-6));rows.append(metrics(k,bone,'forward',d0,d1,res,unc))
   bf=BF[((Z[BF].min(1)<=hi)&(Z[BF].max(1)>=lo)).all(1)]
   if not len(bf):continue
   Q=samp(Z,bf);QS=samp(U,bf);sel=bbox(Q,lo,hi)
   if not sel.any():continue
   res,ru=reserve(OM,QS[sel],O);d0,_,_,f0,_=M0.query(Q[sel],threads=3);d1,_,_,f1,_=M1.query(Q[sel],threads=3);unc=ru|((f0!=0)&(abs(d0)>1e-6))|((f1!=0)&(abs(d1)>1e-6));rows.append(metrics(k,bone,'reciprocal',d0,d1,res,unc))
 print(surface,'bone rows',len(rows),flush=True)
out=dict(scope=__doc__,tag=tag,surfaces=surfaces,rows=rows,totals={k:sum(q[k]for q in rows)for k in ['samples','before','after','newAdverse','existingWorsenedP005','uncertain']},releaseReady=False);(G/(tag+'-encoded-affected-bone.json')).write_text(json.dumps(out,indent=2)+'\n');print(out['totals'],flush=True)
