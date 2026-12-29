"""Static 82-bone changed-sample audit for 90° exact F32 edge-only trial.
All original pins identical; vertices plus edge midpoints and face centroids
for every changed face. Sampled only, not continuous or clinical certification."""
from pathlib import Path
s0=Path('research/four90-pair0330.py').read_text();exec(compile(s0[:s0.index("res={'scope'")],'pair helper','exec'))
import re
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
AT=Path('/tmp/upper-limb-atlas');s=S
h=(R/'fixed_contact0530.py').read_text();exec(compile(h[h.index('class Bone:'):h.index('rows=[]')],'bone helper','exec'))
atlas=Path(sys.argv[3] if len(sys.argv)>3 else '/tmp/atlas-receipt0330.json')
q=json.load(open(atlas));assert q['allPassed'] and q['sha']=='2c83c698788cff57f6317bddcf712e7acfbea7d8'
ids={v['id']:v for v in q['verified']}
html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));assert len(man)==79
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
bs=[(k,fn,cfg['rig'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]]
bs.extend((e['id'],e['file'],identity)for e in man)
delta=O/'edge-guarded-delta0330.npz';assert H(delta.read_bytes())=='6129cc8155feaedf155ca333f52d8570103eb3506411c138455ac2464051780d';p=np.load(delta)
Q={}
for k in ['mid','post']:
 X,Y,F,C=reg[k];Z=Y.copy();ix=p[k+'Index'];assert not C[ix].any();Z[ix]=p[k+'Position'].astype(float)/S;assert np.array_equal(Y[C],Z[C])
 ff=F[np.isin(F,ix).any(1)];e=np.unique(np.sort(ff[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 def samples(x):return np.concatenate([x[ix],x[e].mean(1),x[ff].mean(1)])
 Q[k]=[samples(x) for x in [X,Y,Z]]
out={'scope':__doc__,'sourceAtlasCommit':q['sha'],'deltaSHA':H(delta.read_bytes()),'rows':[],'releaseReady':False}
for name,fn,rig in bs:
 b=(AT/fn).read_bytes();rr=ids[fn[:-4]];assert H(b)==rr['sha256'];assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==rr['gitBlobSha1'];a=Bone(fn,rig)
 for k,(xx,yy,zz) in Q.items():
  rest=np.maximum(-a.signed(xx,False,.5),0);before=np.maximum(-a.signed(yy,True,.5),0);after=np.maximum(-a.signed(zz,True,.5),0)
  ex0=before-rest;ex1=after-rest;d=after-before
  row={'bone':name,'muscle':k,'samples':len(xx),'baselineExtraOverPoint1':int((ex0>.1).sum()),'candidateExtraOverPoint1':int((ex1>.1).sum()),'newOverPoint1':int(((ex1>.1)&(ex0<=.1)).sum()),'worseningOverPoint1':int((d>.1).sum()),'maxExtraBefore':float(max(ex0.max(),0)),'maxExtraAfter':float(max(ex1.max(),0)),'maxWorse':float(max(d.max(),0))}
  out['rows'].append(row)
 (O/'edge-bones-guarded0330.json').write_text(json.dumps(out,indent=2))
out['complete']=len(out['rows'])==164;assert out['complete'];(O/'edge-bones-guarded0330.json').write_text(json.dumps(out,indent=2))
print('bone count',len(bs),'samples', {k:len(v[0])for k,v in Q.items()},'baseOver',sum(x['baselineExtraOverPoint1']for x in out['rows']),'afterOver',sum(x['candidateExtraOverPoint1']for x in out['rows']),'newOver',sum(x['newOverPoint1']for x in out['rows']),'worseOver',sum(x['worseningOverPoint1']for x in out['rows']),'maxWorse',max(x['maxWorse']for x in out['rows']),flush=True)
