"""Refresh source-linked intergroup contact witness proposals from current
mixed chart geometry, with broad predicate then rational triangle tests.
Source coords are exact-partition coordinates rounded to F64 for this
numerical diagnostic; candidate positions derive from F64 chart evaluation,
not independent exact source partition mapping, so never clearance proof.
"""
from pathlib import Path
import numpy as np,json,hashlib,gzip,subprocess,time
class ActiveWitness:
 def __init__(self,m,folder):
  self.m=m;self.folder=Path(folder);self.folder.mkdir(exist_ok=True,parents=True)
  source=Path('../grid1100')/'local-fixed-h8-p110-part'
  q=json.load(open(source/'receipt.json'));self.F=np.fromfile(source/'fixed-faces.bin','<u4').reshape(-1,3);self.parent=np.fromfile(source/'fixed-parents.bin','<u4');self.X=np.fromfile(source/'fixed-source-mm.bin','<f8').reshape(-1,3);assert self.H(self.F.tobytes())==q['facesSHA'] and self.H(self.parent.tobytes())==q['parentSHA'] and self.H(self.X.tobytes())==q['sourceMmSHA']
  g=m.g;fg=g.grp[g.F[self.parent,0]];vg=np.full(len(self.X),-1,int);vg[:len(g.X)]=g.grp
  for j in range(3):np.maximum.at(vg,self.F[:,j],fg)
  assert np.all(vg[self.F]==fg[:,None]);self.vg=vg;self.maps={}
  for c,ch in m.charts.items():
   s=np.flatnonzero(vg==c);j,w=g.weights(self.X[s],ch.lo,ch.n,ch.h);self.maps[c]=(s,j,w)
  self.f=self.folder/'fixed-faces.bin';self.F.tofile(self.f);self.parent.tofile(self.folder/'fixed-parents.bin')
 @staticmethod
 def H(b):return hashlib.sha256(b).hexdigest()
 def evaluate(self,Y):
  y=self.X.copy()*self.m.g.S
  for c,ch in self.m.charts.items():
   s,j,w=self.maps[c];y[s]=np.einsum('ij,ijk->ik',w,Y[c][j])*self.m.g.S
  hi=y.astype('<f4');lo=(y-hi.astype(float)).astype('<f4');z=hi.astype(float)+lo.astype(float);z.tofile(self.folder/'fixed-decoded.bin')
  path=self.folder;H=self.H;a={'scope':__doc__,'decodedSHA':H(z.tobytes()),'facesSHA':H(self.F.tobytes()),'parentSHA':H(self.parent.tobytes()),'releaseReady':False};(path/'receipt.json').write_text(json.dumps(a))
  b=path/'fixed-self-pairs.u32';meta=json.loads(subprocess.check_output([str(Path('../contact1000/strict-triangle-f641600')),str(path/'fixed-decoded.bin'),str(self.f),'self',str(b)],text=True));(path/'necessary-contact.json').write_text(json.dumps({'positionSHA':a['decodedSHA'],'facesSHA':a['facesSHA'],'rows':[{'broad':meta}],'releaseReady':False}))
  src=Path('research/20261231-1000/intergroup-witness1000.py').read_text().replace("D=B/(f'part90-{m}'if variant=='original'else f'part90-contact-{m}')","D=target")
  code=compile(src,'current-intergroup-proposal-diagnostic','exec');import sys
  old=sys.argv;sys.argv=[old[0],'fixed','active-diagnostic']
  try:exec(code,{'target':path})
  finally:sys.argv=old
  r=json.load(gzip.open(path/'intergroup-witness.json.gz'));w=r['witnesses'];cv=np.array([a['childVertices']for a in w]);groups=np.array([a['groups']for a in w]);valid=np.array([a['separatingAxis']is not None for a in w]);cv=cv[valid];groups=groups[valid];axis=np.array([a['separatingAxis']for a in w if a['separatingAxis']is not None]);a=np.concatenate([np.repeat(groups[:,:,None],3,axis=2)[:,:,:,None],self.X[cv]],axis=3)
  return a,axis,{'diagnosticParents':r['newSourceSeparatedParentPairs'],'diagnosticChildren':r['newSourceSeparatedChildPairs'],'unresolved':r['unresolved'],'decodedDiagnosticSHA':r['positionSHA'],'scope':__doc__}
