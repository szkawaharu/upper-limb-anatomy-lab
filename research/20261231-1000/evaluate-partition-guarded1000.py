"""Independent exact source partition evaluation by seam-group tetra charts.
The original parent topology and exact source geometry are retained. Each
conforming source child is independently checked inside the declared tetra;
its material/area proof is linked to the exact field. Binary64 high+low
encoding is separately checked, as source-contact precision may differ.
No native/neighbor/bone/physical-device acceptance."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,math,time
from fractions import Fraction as Q
from functools import lru_cache
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));R=Path('../grid1000');B=R/'partition16';D=Path('research/20261231-1000');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest();m=sys.argv[1];O=R/f'part90-guarded-{m}';O.mkdir(exist_ok=True)
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X0=rd('sourceFloat32');F0=rd('faces').astype(int);n0=len(X0);labels=np.load('research/20261229-2330/native-lat-source2330.npz');assert np.array_equal(labels['F'],F0);labels=labels['labels'];grp=np.where(labels==9,0,labels)
meta=json.load(open(B/'component-source-partition16-1000.json'));p=np.load(B/'component-source-partition16-1000.npz');F=p['faces'];parent=p['parent'];tk=p['tet'];assert H(F.tobytes())==meta['facesSHA']and H(parent.tobytes())==meta['parentsSHA']and H(tk.tobytes())==meta['tetSHA'];z=(B/'component-source-partition16-1000-exact.json.gz').read_bytes();assert H(z)==meta['exactCoordinatesGzipSHA'];new=json.loads(gzip.decompress(z));assert H(gzip.decompress(z))==meta['exactCoordinatesDecodedSHA'];assert len(new)+n0==len(p['source']) and np.array_equal(p['source'][:n0],X0)
assert len(np.unique(parent))==len(F0) and np.all(tk[:,0]>=0)
facegroup=grp[F0[parent,0]];vg=np.full(len(p['source']),-1,int);vg[:n0]=grp
for k in range(3):
 # any new vertex belongs to a single material group; source seams retain separate IDs.
 np.maximum.at(vg,F[:,k],facegroup)
assert np.all(vg[F]==facegroup[:,None]) and np.all(vg>=0)
# Exact original edge incidence preserved for every child mesh.
E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,cnt=np.unique(E,axis=0,return_counts=True);assert np.all(cnt==2)
chosen=next(q for q in json.load(open(D/'guarded-selected90-material1000.json'))['rows']if q['mode']==m);fields={}
for row in chosen['fields']:
 f=R/row['file'];assert H(f.read_bytes())==row['fileSHA'];q=np.load(f);Y=q['field'];assert H(Y.tobytes())==row['fieldSHA'];proof=json.load(open(R/row['materialReceipt']));assert proof['allPassed']and proof['fieldSHA']==row['fieldSHA'];n=tuple(map(int,q['n']));lo=tuple(Q.from_float(float(x))for x in q['lo']);h=Q.from_float(float(q['step']));rat=[float(x).as_integer_ratio()for x in Y.ravel()];den=max(d for _,d in rat);assert all(den%d==0 for _,d in rat);I=[tuple(rat[3*i+k][0]*(den//rat[3*i+k][1])for k in range(3))for i in range(len(Y))]
 fields[row['group']]={'n':n,'lo':lo,'h':h,'I':I,'den':den,'retained':q['retained']if 'retained'in q.files else np.ones(tuple(np.asarray(n)-1),bool),'boundary':q['boundary']if 'boundary'in q.files else np.ones(tuple(np.asarray(n)-1),bool)}
@lru_cache(None)
def coord(i):
 return tuple(Q.from_float(float(x))/S for x in X0[i])if i<n0 else tuple(Q(x)for x in new[i-n0])
@lru_cache(None)
def tetra(i,c):
 q=fields[c];v=coord(i);u=[(v[k]-q['lo'][k])/q['h']for k in range(3)];cell=[min(q['n'][k]-2,int(u[k]//1))for k in range(3)];f=[u[k]-cell[k]for k in range(3)];assert all(0<=t<=1 for t in f)
 order=sorted(range(3),key=lambda k:-f[k]);a,b,d=[f[k]for k in order];w=(1-a,a-b,b-d,d);j=cell.copy();nodes=[np.ravel_multi_index(j,q['n'])]
 for ax in order:j=j.copy();j[ax]+=1;nodes.append(np.ravel_multi_index(j,q['n']))
 return cell,order,nodes,w
X=np.empty((len(vg),3),'<f8');Y=X.copy();start=time.time()
for i,c in enumerate(vg):
 v=coord(i);X[i]=[float(x)for x in v]
 if c not in fields:Y[i]=[float(x*S)for x in v];continue
 q=fields[c];cell,order,nodes,w=tetra(i,int(c));I=q['I'];d=q['den'];Y[i]=[float(sum(w[j]*I[nodes[j]][k]for j in range(4))*S/d)for k in range(3)]
 if i%100000==0:print(m,'mapped',i,'elapsed',round(time.time()-start,1),flush=True)
# Independently check all child vertices against declared tetra bounds and
# exact material boundary masks. Exact tests on near-plane cases only; far
# cases have a numeric reserve several orders above F64 conversion error.
origin=np.array(p['origin']);h=float(p['step']);glob=(X-origin)/h
cells=tk[:,:3];orders=np.array(np.unravel_index(tk[:,3],(3,3,3))).T;assert np.all(np.sort(orders,axis=1)==np.arange(3))
U=glob[F]-cells[:,None,:];V=np.take_along_axis(U,orders[:,None,:],2)
# margins of [0,1] and sorted descending coordinates.
mar=np.concatenate([U,1-U,V[:,:,:-1]-V[:,:,1:]],2);assert mar.min()>-2e-11
near=np.any(mar<2e-11,axis=2);qlo=tuple(Q.from_float(float(v))for v in origin);qh=Q.from_float(h)
@lru_cache(None)
def verify(i,k,o):
 v=coord(i);u=tuple((v[j]-qlo[j])/qh-k[j]for j in range(3));return all(0<=x<=1 for x in u)and u[o[0]]>=u[o[1]]>=u[o[2]]
for j,i in zip(*np.nonzero(near)):
 assert verify(int(F[j,i]),tuple(map(int,cells[j])),tuple(map(int,orders[j]))),(j,i)
for c,q in fields.items():
 sel=facegroup==c;offset=np.rint((origin-np.array(q['lo'],float))/h).astype(int);local=cells[sel]+offset;assert (local>=0).all()and (local<np.array(q['n'])-1).all();assert q['retained'][tuple(local.T)].all()and q['boundary'][tuple(local.T)].all()
hi=Y.astype('<f4');lo=(Y-hi.astype(float)).astype('<f4');dec=hi.astype(float)+lo.astype(float);assert np.all(lo.astype(float)-(dec-hi.astype(float))==0)
ids=rd('sourceIndex')[rd('pins')];owners=rd('owners');sel=(owners!=1)if m=='slide'else np.ones(len(ids),bool);orig=(R/f'guarded-combined90-{m}.f32').read_bytes();assert H(orig)==chosen['combinedPositionSHA'];orig=np.frombuffer(orig,'<f4').reshape(-1,3)
assert np.array_equal(hi[ids[sel]],orig[ids[sel]])
# Source exact coincident original seams preserve identical encoded positions.
U0,iv=np.unique(X0,axis=0,return_inverse=True);_,first=np.unique(iv,return_index=True);assert np.array_equal(dec[:n0],dec[first][iv])
# Source-conforming child metrics from exact-rational-source rounded to F64
# and actual decoded split positions. Precision-scale failures are not waived.
N=lambda a:np.linalg.norm(a,axis=-1);A=X[F];B1=(dec/float(S))[F];sa=N(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));va=N(np.cross(B1[:,1]-B1[:,0],B1[:,2]-B1[:,0]));E0=N(A-A[:,[1,2,0]]);E1=N(B1-B1[:,[1,2,0]]);er=np.divide(E1,E0,out=np.ones_like(E1),where=E0>0);ar=np.divide(va,sa,out=np.ones_like(va),where=sa>0);bad=(er<.5)|(er>2);badA=(ar<.5)|(ar>2)
rows=[]
for c in np.unique(facegroup):
 s=facegroup==c;rows.append({'group':int(c),'childFaces':int(s.sum()),'sourceRoundedDegenerate':int((sa[s]==0).sum()),'posedRoundedDegenerate':int((va[s]==0).sum()),'edgeViolations':int(bad[s].sum()),'areaViolations':int(badA[s].sum()),'minEdgeRatio':float(er[s].min()),'maxEdgeRatio':float(er[s].max()),'minAreaRatio':float(ar[s].min()),'maxAreaRatio':float(ar[s].max())})
for name,v in [('hi',hi),('lo',lo),('decoded',dec),('source-mm',X),('faces',F),('parents',parent)]:v.tofile(O/f'{m}-{name}.bin')
q={'scope':__doc__,'mode':m,'sourceSHA':meta['sourceSHA'],'facesSHA':H(F.tobytes()),'parentSHA':H(parent.tobytes()),'highSHA':H(hi.tobytes()),'lowSHA':H(lo.tobytes()),'decodedSHA':H(dec.tobytes()),'sourceMmSHA':H(X.tobytes()),'sourceParents':int(np.unique(parent).size),'vertices':len(vg),'childFaces':len(F),'sourceClosedEdgeIncidence2':True,'ownerFloat32Exact':True,'allSourceSeamsDecodedExact':True,'nearBoundaryExactChecks':int(near.sum()),'exactSourceChildTetraCoverage':True,'allMaterialChildCellsCovered':True,'rows':rows,'edgeViolations':int(bad.sum()),'areaViolations':int(badA.sum()),'seconds':time.time()-start,'releaseReady':False};(O/'receipt.json').write_text(json.dumps(q,indent=2));print({k:v for k,v in q.items()if k!='rows'},flush=True)
