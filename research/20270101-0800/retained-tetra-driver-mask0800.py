"""Independent domain-level injectivity proof for retained-source
piecewise affine chart. Require exact material and local monotone
receipts for identical source/field and occupancy, then examine every
mapped AABB pair. Only convex source-cell boxes wholly contained in
the retained domain use integrated local monotonicity; all other
pairs use exact interval/dyadic tetrahedron separation and exact
shared-simplex convex intersection. No rounded surface, anatomical
contacts, nonlinear continuum or device/release qualification."""
from pathlib import Path
import numpy as np,hashlib,json,subprocess,sys,tempfile
H=lambda b:hashlib.sha256(b).hexdigest();exe=Path('../grid0700/retained-tetra-injectivity-mask0800')
def run(Y,occ,good=None):
 n=np.array(occ.shape)+1;assert Y.shape==(int(np.prod(n)),3) and np.isfinite(Y).all()
 with tempfile.TemporaryDirectory()as d:
  d=Path(d);a=d/'f64.bin';b=d/'retained.u8';Y.astype('<f8').tofile(a);occ.astype('u1').tofile(b)
  cmd=[str(exe),str(a),str(b),*map(str,n)];
  if good is not None:
   c=d/'good.u8';good.astype('u1').tofile(c);cmd.append(str(c))
  q=json.loads(subprocess.check_output(cmd,text=True))
 return q
if sys.argv[1]=='fixtures':
 rows=[]
 for name,shape,cells,shift,expect in [
  ('two_adjacent_identity',(2,1,1),[(0,0,0),(1,0,0)],None,True),
  ('corner_touch_nonconvex_identity',(2,2,2),[(0,0,0),(1,1,1)],None,True),
  ('edge_touch_nonconvex_identity',(2,2,1),[(0,0,0),(1,1,0)],None,True),
  ('separate_identity',(3,1,1),[(0,0,0),(2,0,0)],None,True),
  ('separate_exact_touch',(3,1,1),[(0,0,0),(2,0,0)],(1,0,0),False),
  ('separate_identical_overlap',(3,1,1),[(0,0,0),(2,0,0)],(2,0,0),False)]:
  occ=np.zeros(shape,bool)
  for x in cells:occ[x]=True
  n=np.array(shape)+1;Y=np.indices(tuple(n)).reshape(3,-1).T.astype(float)
  if shift is not None:Y[Y[:,0]>=2]-=np.array(shift)
  q=run(Y,occ);ok=not(q['extraIntersectionPairs']or q['unresolvedPairs']);assert ok==expect,(name,q)
  rows.append(dict(name=name,expectedPass=expect,result=q))
 p=Path('research/20270101-0800/retained-tetra-fixtures0800.json');p.write_text(json.dumps(dict(scope=__doc__,rows=rows,allPassed=True),indent=2));print('fixtures all pass',len(rows),flush=True);sys.exit(0)
P=Path(sys.argv[1]);z=np.load(P);Y=z['field'];occ=z['retained'];m=json.load(open(P.with_name(P.stem+'-exact-material.json')));n=json.load(open(P.with_name(P.stem+'-exact-local-monotone.json')));a=json.load(open(P.with_suffix('.json')))
assert (a['reached']==1 or (a.get('artificialNumericalStage') and 0<a['reached']<1)) and H(P.read_bytes())==a['fileSHA'] and H(Y.tobytes())==a['fieldSHA']==m['fieldSHA']==n['fieldSHA'];assert m['allPassed']and not n['ambientGlobalMonotoneCertified']and H(occ.tobytes())==n['retainedSHA']==m['occupancy']['retainedSHA']
assert n['retainedTets']==int(occ.sum())*6
mask=P.with_name(P.stem+'-exact-local-good-cells.u8');assert H(mask.read_bytes())==n['goodCellMaskSHA'];good=np.fromfile(mask,'u1').reshape(occ.shape).astype(bool);assert (good<=occ).all()and int(good.sum())==n['goodCells'];q=run(Y,occ,good);assert q['retainedTets']==n['retainedTets'] and q['mappedAabbPairs']==q['convexRetainedMonotonePairs']+q['strictIntervalSeparated']+q['exactDyadicPairs'] and q['exactDyadicPairs']==q['exactAllowedPairs']+q['extraIntersectionPairs']+q['unresolvedPairs']
q.update(scope=__doc__,fileSHA=a['fileSHA'],fieldSHA=a['fieldSHA'],retainedSHA=H(occ.tobytes()),monotoneGoodCells=n['goodCells'],monotoneUncertifiedCells=n['nonpositiveCells'],localMonotoneReceiptSHA=H(P.with_name(P.stem+'-exact-local-monotone.json').read_bytes()),materialReceiptSHA=H(P.with_name(P.stem+'-exact-material.json').read_bytes()),certProgramSHA=H(exe.read_bytes()),allPassed=not(q['extraIntersectionPairs']or q['unresolvedPairs']),ambientGlobalMonotoneCertified=False,actualPose=a['reached']==1,numericalFraction=a['reached'],releaseReady=False)
P.with_name(P.stem+'-exact-retained-injectivity.json').write_text(json.dumps(q,indent=2));print(q,flush=True)
