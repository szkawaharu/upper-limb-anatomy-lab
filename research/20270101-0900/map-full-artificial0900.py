"""Map every source child vertex using exact GMP rationals; verify both
original-source owner target encoding and every child edge/area/degenerate gate.
Artificial numerical field is not actual anatomy, no bone/device claim."""
from pathlib import Path
import numpy as np,json,hashlib,sys,subprocess,importlib.util,shutil
C=Path('../grid0900/full-h3-part');P=Path('/tmp/native-lat-field0200');G=Path('../grid0700');p=Path(sys.argv[1]);z=np.load(p);q=json.load(open(p.with_suffix('.json')));D=G/(p.stem+'-part');D.mkdir(exist_ok=True)
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();B=lambda a:hashlib.sha256(a.tobytes()).hexdigest()
assert H(p)==q['fileSHA']and B(z['field'])==q['fieldSHA'];assert q['artificialNumericalStage'] and not q['actualPose']
for k in ['material','local-monotone','retained-injectivity']:
 r=json.load(open(p.with_name(p.stem+'-exact-'+k+'.json')));assert r['allPassed'] and r['fieldSHA']==q['fieldSHA'] and r['fileSHA']==q['fileSHA']
r=json.load(open('research/20270101-0900/full-h3-source-partition0900.json'));assert r['sourceGroups']==q['sourceGroups'] and r['allParentsCovered'] and r['closedChildEdgeIncidence2']
for k,h in r['files'].items():assert H(C/k)==h
field=D/'field.f64';z['field'].astype('<f8').tofile(field)
cmd=[str(C/'exact-source-map'),str(P/'sourceFloat32.bin'),str(C/'cut-coords.txt'),str(C/'cut-faces.bin'),str(C/'cut-tet.bin'),str(field),'113999',str(r['cppReceipt']['newVertices']),str(r['childFaces']),'-21','-150','0','3','65','136','37',str(D/'mapped')]
m=json.loads(subprocess.check_output(cmd,text=True));assert m['exactChildVertexTetraChecks']==3*r['childFaces'] and not m['splitEncodingMismatches']
def read(n,t):
 a=np.fromfile(D/('mapped-'+n+'.bin'),t).reshape(-1,3);assert len(a)==r['childVertices'];return a
X=read('source-mm','<f8');hi=read('hi','<f4');lo=read('lo','<f4');Y=read('decoded','<f8');S=.00555
assert np.array_equal(Y,hi.astype('f8')+lo.astype('f8'));X0=np.fromfile(P/'sourceFloat32.bin','<f4').reshape(-1,3);assert np.array_equal((X[:len(X0)]*S).astype('f4'),X0)
s=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(s);s.loader.exec_module(g);ids=g.ids[np.ones(len(g.ids),bool)if q['mode']=='fixed' else g.owners!=1];assert len(ids)==q['truePins'];assert np.array_equal(hi[ids],z['position'][ids]);_,inv=np.unique(X0,axis=0,return_inverse=True);_,first=np.unique(inv,return_index=True);assert np.array_equal(Y[:len(X0)],Y[first][inv])
F=np.fromfile(C/'cut-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(C/'cut-parents.bin','<u4');eb=ab=deg=0;emin=amin=float('inf');emax=amax=0.
for i in range(0,len(F),100000):
 f=F[i:i+100000];a=X[f];b=Y[f]/S;N=lambda v:np.linalg.norm(v,axis=-1)
 ea=N(a[:,[1,2,0]]-a);ev=N(b[:,[1,2,0]]-b);aa=N(np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0]));av=N(np.cross(b[:,1]-b[:,0],b[:,2]-b[:,0]));deg+=int((aa==0).sum()+(av==0).sum());er=np.divide(ev,ea,out=np.zeros_like(ev),where=ea>0);ar=np.divide(av,aa,out=np.zeros_like(av),where=aa>0)
 eb+=int(((er<.5)|(er>2)|~np.isfinite(er)).sum());ab+=int(((ar<.5)|(ar>2)|~np.isfinite(ar)).sum());emin=min(emin,float(er.min()));emax=max(emax,float(er.max()));amin=min(amin,float(ar.min()));amax=max(amax,float(ar.max()))
for n in ['source-mm','hi','lo','decoded']:(D/('mapped-'+n+'.bin')).replace(D/(n+'.bin'))
shutil.copyfile(C/'cut-faces.bin',D/'faces.bin');shutil.copyfile(C/'cut-parents.bin',D/'parents.bin');field.unlink()
out=dict(scope=__doc__,group=0,mode=q['mode'],sourceGroups=q['sourceGroups'],numericalFraction=q['reached'],actualPose=False,fieldSHA=q['fieldSHA'],sourceVertices=len(X0),sourceParents=r['sourceParents'],childVertices=len(X),childFaces=len(F),sourceMmSHA=B(X),highSHA=B(hi),lowSHA=B(lo),decodedSHA=B(Y),facesSHA=B(F),globalParentsSHA=B(pa),originalPinCount=len(ids),ownerFloat32Exact=True,allOriginalCoordinateSeamsDecodedExact=True,sourceChildTetraCoverage=True,exactChildVertexTetraChecks=m['exactChildVertexTetraChecks'],closedIncidence2=True,edgeViolations=eb,areaViolations=ab,roundedDegenerate=deg,edgeRange=[emin,emax],areaRange=[amin,amax],exactRetainedInjectivityCertified=True,releaseReady=False)
(D/'receipt.json').write_text(json.dumps(out,indent=2)); print(out,flush=True)
