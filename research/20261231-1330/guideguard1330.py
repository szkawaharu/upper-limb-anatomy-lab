"""Restricted visible same-source guide for feasible-to-test serratus
targets only, plus local signed-depth nonregression guard. It preserves
all existing static raw points and LAT pins/guard. Exact source-path or
static-tetra-impossible targets excluded; no new attachment or bone
hiding. Numerical attempt, not actual skin/muscle acceptance."""
from pathlib import Path
outer=Path('research/20261231-1330/coupled-depth1330.py').read_text()
v=outer.index("exec(compile(s,'symdepth-native','exec'))")
code=r'''
s=s.replace("label=f'symdepth-native-serratus-{mode}-h12'","label=f'guideguard-native-serratus-{mode}-h12'")
# Add guide, using exact existing same native source correspondence.
extra_guide="""
class VisibleGuide:
 def __init__(self):
  D0=Path('../grid1330');data=json.load(open(D0/'serratus-visible-source1330.json'));a=json.load(open(D0/'material-path-bound1330.json'));b=json.load(open(D0/'visible-exact-support-bound1330.json'))
  blocked={(x['mode'],x['view'],tuple(x.get('xy',x.get('pixel'))))for z in [a,b]for x in z['witnesses']}
  self.points=[x for x in data['samples']if x['mode']==mode and x['sourceDistanceMm']<=.5 and (mode,x['view'],tuple(x['xy']))not in blocked and x['sameSourceFreeSensitivitySquared']>.01]
  X=np.array([x['nativePointMm']for x in self.points]);self.target=np.array([x['stockPosePointMm']for x in self.points]);self.j,self.w=g.weights(X,ch[1].lo,ch[1].n,h)
  cams={x['view']:x['r']['camera']for x in json.load(open('../cull1030/receipt.json'))['boneReferences']};self.Z=np.array([[np.sin(cams[a['view']]['yaw'])*np.cos(cams[a['view']]['pitch']),np.sin(cams[a['view']]['pitch']),np.cos(cams[a['view']]['yaw'])*np.cos(cams[a['view']]['pitch'])]for a in self.points]);self.Proj=np.eye(3)-self.Z[:,:,None]*self.Z[:,None,:]
 def metric(self,Y,grad=False):
  p=np.einsum('ij,ijk->ik',self.w,Y[self.j]);d=p-self.target;r=np.einsum('ijk,ik->ij',self.Proj,d);dep=np.minimum(np.einsum('ij,ij->i',d,self.Z),0);loss=float(np.sum(r*r)+.1*np.dot(dep,dep));q={'samples':len(p),'projectionRMSMm':float(np.sqrt(np.sum(r*r)/len(p))),'loss':loss,'lateralRMSMm':float(np.sqrt(np.mean(np.sum(r[np.array([a['view']=='lateral'for a in self.points])]*r[np.array([a['view']=='lateral'for a in self.points])],axis=1)))),'obliqueRMSMm':float(np.sqrt(np.mean(np.sum(r[np.array([a['view']=='oblique'for a in self.points])]*r[np.array([a['view']=='oblique'for a in self.points])],axis=1))))}
  return(q,ch[1].scatter(self.j,self.w,2*r+.2*dep[:,None]*self.Z))if grad else q
visual=VisibleGuide()
"""
s=s.replace('depth=SymDepth()','depth=SymDepth()\n'+extra_guide)
s=s.replace("dr,rows,DG=depth.get(Y,True);G={0:ch[0].gradproject(GG[0]*.25+g0*4+b0[2]*8+DG[0]*5),1:ch[1].gradproject(GG[1]*.25+g1*.6+b1[2]*8+DG[1]*5)}","dr,rows,DG=depth.get(Y,True);vis,Gvis=visual.metric(Y[1],True);G={0:ch[0].gradproject(GG[0]*.25+g0*4+b0[2]*8+DG[0]*5),1:ch[1].gradproject(GG[1]*.25+g1*.6+b1[2]*8+DG[1]*5+Gvis*12)}")
s=s.replace("dr,rows=depth.get(Y)\n loss=","dr,rows=depth.get(Y);vis=visual.metric(Y[1])\n loss=")
s=s.replace("+5*dr;out={","+5*dr+12*vis['loss'];out={").replace("'symmetricDepthLoss':dr,'loss':loss","'symmetricDepthLoss':dr,'visibleGuide':vis,'loss':loss")
# Store current native nearest witnesses only during gradient.
s=s.replace("V=self.positions(Y);G=[np.zeros_like(v)for v in V];res=[];loss=0.","V=self.positions(Y);G=[np.zeros_like(v)for v in V];res=[];loss=0.\n  if gradient:self.guardData=[]")
s=s.replace("if gradient:\n    active=np.flatnonzero(dep+8*new>1e-9);","if gradient:\n    self.guardData.append((i,X,V[j],d,f,b,flag))\n    active=np.flatnonzero(dep+8*new>1e-9);")
# Constraint d_new >= -source reserve-.1 for every originally
# nonadverse point close enough to become adverse in this trust step.
# Closest triangle may change after a step; exact actual nonlinear
# readback (no new adverse) is still required.
guard_code="""
 nGuard=0
 for i,X,V,d,f,b,flag in depth.guardData:
  j=1-i;slack=d+depth.source[i]+.1;sel=np.flatnonzero((depth.init[i]<=.1)&(slack<2*np.sqrt(3)*trust+.03)&(flag==0)&(np.abs(d)>1e-8))
  mi,wi=depth.map[i];mj,wj=depth.map[j]
  for k in sel:
   ids=depth.F[j][f[k]];bc=b[k];near=bc@V[ids];delta=X[k]-near;dd=np.linalg.norm(delta);direction=delta/max(dd,1e-15)*np.sign(d[k]);ci=(3*(mi[k]+off[i])[:,None]+np.arange(3)).ravel();vi=(-wi[k,:,None]*direction).ravel();cj=(3*(mj[ids]+off[j])[:,:,None]+np.arange(3)).ravel();vj=(bc[:,None,None]*wj[ids,:,None]*direction[None,None,:]).ravel();inequality(np.r_[ci,cj],np.r_[vi,vj],max(0.,float(slack[k])-.0002));nGuard+=1
 return {'ambientMonoRows':n0,'newPointDepthGuardRows':nGuard}
"""
s=s.replace(" return {'ambientMonoRows':n0}",guard_code)
s=s.replace("trust=.8;print(label","trust=.18;print(label")
s=s.replace("and all(q['symmetricDepth'][i]['severitySquared']<=old['symmetricDepth'][i]['severitySquared'] for i in range(2)):","and all(q['symmetricDepth'][i]['severitySquared']<=old['symmetricDepth'][i]['severitySquared']+1e-7 and q['symmetricDepth'][i]['newAdverse']==0 for i in range(2))and q['visibleGuide']['loss']<old['visibleGuide']['loss']:")
s=s.replace("'depth',q['symmetricDepth'],'contact',","'vis',q['visibleGuide'],'depth',q['symmetricDepth'],'contact',")
s=s.replace("time.time()-ts>540","time.time()-ts>420")
'''
outer=outer[:v]+code+outer[v:];exec(compile(outer,'guideguard-wrapper','exec'))
