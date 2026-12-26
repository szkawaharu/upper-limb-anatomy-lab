"""Rest-only source-cluster middle deltoid attachment candidates.
Prior anatomical acromial ROI definition is reused; a second independent
candidate adds an estimated lateral mid-shaft humeral footprint. Neither
candidate is a measured enthesis or release-approved. No source mesh edits."""
import sys,json,hashlib,re
from pathlib import Path
import numpy as np,trimesh
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve
root=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
def H(p):return hashlib.sha256(p.read_bytes()).hexdigest()
r=json.loads((root/'result.json').read_text())['profiles'][0]
def read(k,dt):
 m=r['raw'][k];p=root/m['name'];assert H(p)==m['sha256'];return np.fromfile(p,dt)
X=read('rest','<f4').reshape(-1,3).astype(float)/.00555;F=read('faces','<u4').reshape(-1,3).astype(int);W=read('weights','<f4').astype(float)
assert len(X)==9016 and (W==0).sum()==220 and not (W==1).any()
origin=np.array([-14.,-72.,1341.]);offset=np.array([0.,1.70/.00555,.08/.00555])
def world(p):return np.c_[-(p[:,0]-origin[0]),p[:,2]-origin[2],p[:,1]-origin[1]]+offset
L={};src=Path('anatomy/shoulder-rig-data.js').read_text()
for k in ['AA','AC','PC','GH','TS','AI','EL']:
 m=re.search(r'\b'+k+r':\[([^\]]+)\]',src);L[k]=world(np.array([[float(x)for x in m.group(1).split(',')]]))[0]
D=json.loads(Path('scripts/experimental/acromial-region-candidate.json').read_text())
def loadbone(name,sha):
 p=Path('/tmp/upper-limb-atlas')/name;assert H(p)==sha;b=trimesh.load_mesh(p,process=True);b.vertices=world(np.asarray(b.vertices));return b
sc=loadbone('FMA13395.stl','c0a3afd469db1fec9527bb81ec1f0956876d3d64d3acbf3a083619d4e7ce297b')
hu=loadbone('FMA23130.stl','6e26ad2b9794b136000abe2cc0b54cade989b943214e2149732cc2db2e337dce')
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);length=np.linalg.norm(X[E[:,0]]-X[E[:,1]],axis=1);spacing=float(np.median(length));used=np.bincount(E.ravel(),minlength=len(X))>0;orphans=np.flatnonzero(~used);print('SOURCE_ORPHANS '+json.dumps({'ids':orphans.tolist(),'weights':W[orphans].tolist()}),flush=True)
def restrict(bone,reg):
 r=trimesh.Trimesh(vertices=bone.vertices.copy(),faces=bone.faces[reg[bone.faces].all(1)],process=False);r.remove_unreferenced_vertices();assert len(r.faces)>0;return r
def dist(names):return np.linalg.norm(np.asarray(sc.vertices)[:,None,:]-np.array([L[k]for k in names])[None,:,:],axis=2).min(1)
axis=L['AA']-L['TS'];axis/=np.linalg.norm(axis);reg=(dist(D['includedLandmarks'])<dist(D['excludedLandmarks']))&(np.asarray(sc.vertex_normals)@axis>0)
roi=restrict(sc,reg);prox=L['GH']-L['EL'];prox/=np.linalg.norm(prox);allowed=np.flatnonzero(((X-L['GH'])@prox>=0)&(W!=1)&used)
def choose(roi,bone,ids):
 d=np.full(len(X),np.inf)
 for j in range(0,len(ids),256):
  k=ids[j:j+256];_,dd,_=trimesh.proximity.closest_point(roi,X[k]);d[k]=dd
 gap=float(d.min());band=spacing+float(np.median(bone.edges_unique_length));chosen=np.flatnonzero(d<=gap+band);assert len(chosen)>=3
 return chosen,dict(minGapMm=gap,bandMm=band,count=len(chosen),gapRangeMm=[float(d[chosen].min()),float(d[chosen].max())],roiTriangles=len(roi.faces))
o,org=choose(roi,sc,allowed)
shaft=L['EL']-L['GH'];t=(np.asarray(hu.vertices)-L['GH'])@shaft/(shaft@shaft)
# Broad lateral shaft estimate, not a histological deltoid tuberosity mask.
reg=(t>=.22)&(t<=.68)&(np.asarray(hu.vertex_normals)[:,0]>0)
roi=restrict(hu,reg);tx=(X-L['GH'])@shaft/(shaft@shaft);ids=np.flatnonzero((tx>=.22)&(tx<=.68)&(W>=.85)&used&~np.isin(np.arange(len(X)),o));i,ins=choose(roi,hu,ids)
assert not np.intersect1d(o,i).size
u,v=E.T;ww=1/np.maximum(length,.04);G=coo_matrix((np.r_[ww,ww],(np.r_[u,v],np.r_[v,u])),shape=(len(X),len(X))).tocsr();deg=np.asarray(G.sum(1)).ravel();Lap=diags(deg)-G
def harmonic(end):
 hard=np.r_[o,end];value=np.r_[np.zeros(len(o)),np.ones(len(end))];free=np.setdiff1d(np.flatnonzero(deg>0),hard);lam=.03;A=Lap[free][:,free]+diags(lam*deg[free]);rhs=lam*deg[free]*W[free]-Lap[free][:,hard]@value
 out=np.clip(W,2**-24,1-2**-24);out[hard]=value;solution=spsolve(A,rhs);assert np.isfinite(solution).all(),'nonfinite attached-component solve';out[free]=np.clip(solution,2**-24,1-2**-24);out=out.astype('<f4');assert np.isfinite(out).all();assert np.array_equal(np.flatnonzero(out==0),np.sort(o)) and np.array_equal(np.flatnonzero(out==1),np.sort(end))
 return out
variants={name:harmonic(end)for name,end in [('originOnly',np.array([],int)),('bothEstimated',i)]}
result={'scope':__doc__,'sourceReceiptSHA':H(root/'result.json'),'sourceRaw':r['raw'],'orphanIDs':orphans.tolist(),'origin':org,'insertionEstimate':ins,'originIDs':o.tolist(),'insertionIDs':i.tolist(),'variants':{k:{'weights':v.tolist(),'min':float(v.min()),'max':float(v.max()),'fixedA':int((v==0).sum()),'fixedB':int((v==1).sum()),'sha256':hashlib.sha256(v.tobytes()).hexdigest()}for k,v in variants.items()},'releaseEligible':False}
(out/'weights.json').write_text(json.dumps(result,separators=(',',':'),allow_nan=False));print('REST_MASKS '+json.dumps({'origin':org,'insertionEstimate':ins,'variants':{k:{j:v for j,v in q.items()if j!='weights'}for k,q in result['variants'].items()}}),flush=True)
