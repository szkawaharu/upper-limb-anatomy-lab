"""Exact full source map through independent C++ GMP rational evaluator.
Every source child vertex checked in declared source tetra; exact
material and local-monotone receipts tied to same field, full source
owner and seam encoding/decoded edge and area tested independently.
Artificial numerical stages are explicitly not measured poses.
No bone/other muscle/physical-device acceptance claim."""
from pathlib import Path
import numpy as np,json,hashlib,sys,subprocess,importlib.util
from scipy.spatial.transform import Rotation
from fractions import Fraction as Q
H=lambda b:hashlib.sha256(b).hexdigest();G=Path('../grid0700');p=Path(sys.argv[1]);z=np.load(p);q=json.load(open(p.with_suffix('.json')));m=json.load(open(p.with_name(p.stem+'-exact-material.json')));n=json.load(open(p.with_name(p.stem+'-exact-local-monotone.json')));assert H(p.read_bytes())==q['fileSHA'] and H(z['field'].tobytes())==q['fieldSHA']==m['fieldSHA']==n['fieldSHA'] and m['allPassed']
globalProof=p.with_name(p.stem+'-exact-retained-injectivity.json');assert n['allPassed'] or (globalProof.exists() and (gp:=json.load(open(globalProof)))['allPassed'] and gp['fieldSHA']==q['fieldSHA'] and gp['fileSHA']==q['fileSHA'])
t=float(q['reached']);assert t==1 or (q.get('artificialNumericalStage') and 0<t<1);groups=q.get('sourceGroups',[q['group']]);D=G/('component-source-g'+'-'.join(map(str,groups))+'-h'+str(float(z['step']))+'-'+H(z['lo'].tobytes())[:12]);prefix=Path(sys.argv[2]);r=json.load(open(D/'component-source-partition16-1000.json'));orig=D/'original';a=np.load(D/'component-source-partition16-1000.npz');F0=np.load(orig/'global-ids.npz');I=F0['globalVertices'];J=F0['globalParents'];assert np.array_equal(I,z['sourceIndices']) and H(I.tobytes())==r['globalVertexSHA'] and H(J.tobytes())==r['globalParentSHA']
# Exact coords.txt content equivalent to original assembled JSON hash.
hs=hashlib.sha256();hs.update(b'[');i=0
with Path(str(prefix)+'-coords.txt').open()as f:
 for line in f:hs.update(((',' if i else '')+json.dumps(line.split(),separators=(',',':'))).encode());i+=1
hs.update(b']');assert hs.hexdigest()==r['exactCoordinatesDecodedSHA'] and i==r['newVertices']
F=np.fromfile(str(prefix)+'-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(str(prefix)+'-parents.bin','<u4');K=np.fromfile(str(prefix)+'-tet.bin','<i4').reshape(-1,4)
assert H(F.tobytes())==r['facesSHA'] and H(pa.tobytes())==r['parentsSHA'] and H(K.tobytes())==r['tetSHA'];cells=K[:,:3];assert z['retained'][tuple(cells.T)].all() and z['boundary'][tuple(cells.T)].all()
out=G/(p.stem+'-part');out.mkdir(exist_ok=True);field=out/'exact-map-field.f64';z['field'].astype('<f8').tofile(field);X=orig/'sourceFloat32.bin';assert H(X.read_bytes())==r['sourceSHA']
cmd=[str(G/'exact-source-map0800'),str(X),str(prefix)+'-coords.txt',str(prefix)+'-faces.bin',str(prefix)+'-tet.bin',str(field),str(len(I)),str(r['newVertices']),str(len(F)),*[str(Q(float(x)))for x in z['lo']],str(Q(float(z['step']))),*map(str,z['n']),str(out/'mapped')]
receipt=json.loads(subprocess.check_output(cmd,text=True));assert receipt['exactChildVertexTetraChecks']==3*len(F) and not receipt['splitEncodingMismatches']
def read(k,d):
 b=np.fromfile(out/('mapped-'+k+'.bin'),d).reshape(-1,3);assert len(b)==r['sourceVertices']+r['newVertices'];return b
S=.00555;src=read('source-mm','<f8');hi=read('hi','<f4');low=read('lo','<f4');dec=read('decoded','<f8');assert np.array_equal(hi.astype(float)+low.astype(float),dec);X0=np.fromfile(X,'<f4').reshape(-1,3);assert np.array_equal((src[:len(I)]*S).astype('<f4'),X0)
gsp=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(gsp);gsp.loader.exec_module(g);sel=np.isin(g.grp[g.ids],groups)&((g.owners!=1) if q['mode']=='slide'else True);pin=g.ids[sel];po=g.owners[sel];x=g.X[pin].copy();dest=x.copy();rig=g.rigs[135]
for k,nm in [(1,'scapula'),(2,'humerus')]:
 im=po==k
 if t==1:dest[im]=g.transform(x[im],k,rig)
 else:
  A=np.array(rig[nm]['rest'])/S;B=np.array(rig[nm]['p'])/S;rv=Rotation.from_quat(rig[nm]['q']).as_rotvec();dest[im]=Rotation.from_rotvec(rv*t).apply(x[im]-A)+A+t*(B-A)
assert np.array_equal(hi[np.searchsorted(I,pin)],(dest*S).astype('<f4'))
_,inv=np.unique(X0,axis=0,return_inverse=True);_,first=np.unique(inv,return_index=True);assert np.array_equal(dec[:len(I)],dec[first][inv])
edgeBad=areaBad=deg=0;emin=amin=float('inf');emax=amax=0.
for k in range(0,len(F),100000):
 t=F[k:k+100000];A=src[t];B=dec[t]/S;N=lambda v:np.linalg.norm(v,axis=-1);e0=N(A-A[:,[1,2,0]]);e1=N(B-B[:,[1,2,0]]);a0=N(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));a1=N(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));deg+=int((a0==0).sum()+(a1==0).sum());e=np.divide(e1,e0,out=np.zeros_like(e1),where=e0>0);a=np.divide(a1,a0,out=np.zeros_like(a1),where=a0>0);edgeBad+=int(((e<.5)|(e>2)|~np.isfinite(e)).sum());areaBad+=int(((a<.5)|(a>2)|~np.isfinite(a)).sum());emin=min(emin,float(e.min()));emax=max(emax,float(e.max()));amin=min(amin,float(a.min()));amax=max(amax,float(a.max()))
for k in ['source-mm','hi','lo','decoded']:(out/('mapped-'+k+'.bin')).replace(out/(k+'.bin'))
F.astype('<u4').tofile(out/'faces.bin');gp=J[pa].astype('<u4');gp.tofile(out/'parents.bin');field.unlink()
outq=dict(scope=__doc__,group=q['group'],sourceGroups=groups,mode=q['mode'],fieldSHA=q['fieldSHA'],sourceVertices=len(I),sourceParents=len(J),childVertices=len(src),childFaces=len(F),sourceMmSHA=H(src.tobytes()),highSHA=H(hi.tobytes()),lowSHA=H(low.tobytes()),decodedSHA=H(dec.tobytes()),facesSHA=H(F.tobytes()),globalParentsSHA=H(gp.tobytes()),originalPinCount=len(pin),ownerFloat32Exact=True,allOriginalCoordinateSeamsDecodedExact=True,sourceChildTetraCoverage=True,exactChildVertexTetraChecks=receipt['exactChildVertexTetraChecks'],closedIncidence2=True,edgeViolations=edgeBad,areaViolations=areaBad,roundedDegenerate=deg,edgeRange=[emin,emax],areaRange=[amin,amax],actualPose=q['reached']==1,numericalFraction=q['reached'],ambientGlobalMonotoneCertified=False,localRetainedMonotoneCertified=n['allPassed'],exactRetainedInjectivityCertified=bool(globalProof.exists() and json.load(open(globalProof))['allPassed']),releaseReady=False)
(out/'receipt.json').write_text(json.dumps(outq,indent=2));print(outq,flush=True)
