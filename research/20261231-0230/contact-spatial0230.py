"""Compare actual source-separated intersection segment locations across
different stock/native triangle tessellations. Exact segment endpoints;
sampled spatial distances with explicit spacing. Diagnostic, not waiver."""
from pathlib import Path
import json,numpy as np,hashlib,sys
from fractions import Fraction as Q
from scipy.spatial import cKDTree
D=Path('work0230trap');R=Path('/tmp/stock-trap0230');P=D/'payload';H=lambda b:hashlib.sha256(b).hexdigest();s=Path('work0700/repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')],'exact','exec'));S=.00555
r=json.load(open(R/'receipt.json'));src={x['id']:x for x in r['source']}
def get(d,f,t):b=(d/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,t).reshape(-1,3)
def segment(T,U):
 A=exact(T);B=exact(U);n=cross(sub(A[1],A[0]),sub(A[2],A[0]));m=cross(sub(B[1],B[0]),sub(B[2],B[0]));d=cross(n,m)
 if not any(d):return None
 a=section(A,B,m);b=section(B,A,n)
 if not a or not b:return None
 k=max(range(3),key=lambda k:abs(d[k]));lo=max(min(p[k]for p in a),min(p[k]for p in b));hi=min(max(p[k]for p in a),max(p[k]for p in b));assert hi>=lo
 return np.array([add(a[0],sc(d,(v-a[0][k])/d[k]))for v in [lo,hi]],float)/S
def sam(seg,h=.10):
 pts=[];length=0
 for a,b in seg:
  l=float(np.linalg.norm(b-a));length+=l;n=max(1,int(np.ceil(l/h)));pts.append(np.linspace(a,b,n+1))
 return (np.concatenate(pts)if pts else np.empty((0,3))),length
def data(angle,mode):
 pose=next(x for x in r['poses']if x['angle']==angle);q=json.load(open(D/f'contacts-{mode}-{angle}/receipt.json'))
 if mode=='candidate':V=np.fromfile(P/f'trap-{angle}.f32','<f4').reshape(-1,3);F=np.fromfile(P/'trap-faces.u32','<u4').reshape(-1,3)
 else:V=get(R,pose['files']['v59TrapUpper'],'<f4');F=get(R/'reference',src['v59TrapUpper']['files']['faces'],'<u4')
 out={}
 for x in q['rows']:
  k=x['muscle'];W=get(R,pose['files'][k],'<f4');G=get(R/'reference',src[k]['files']['faces'],'<u4');seg=[]
  for i,j,t in x['newWitnesses']:
   v=segment(V[F[i]],W[G[j]])
   if v is not None:seg.append(v)
   else:assert t=='area' or t=='point'
  if seg:out[k]=np.array(seg)
 return out
rows=[]
for angle in [30,60]:
 a=data(angle,'stock');b=data(angle,'candidate')
 for k in sorted(set(a)|set(b)):
  sa,la=sam(a.get(k,[]));sb,lb=sam(b.get(k,[]));q={'angle':angle,'muscle':k,'stockSegmentLengthMmSummed':la,'candidateSegmentLengthMmSummed':lb,'stockSamples':len(sa),'candidateSamples':len(sb),'spacingUpperMm':.1}
  if len(sa)and len(sb):
   d=cKDTree(sa).query(sb)[0];e=cKDTree(sb).query(sa)[0];q.update(candidateToStockMaxApproxMm=float(d.max()),candidateToStockP95ApproxMm=float(np.quantile(d,.95)),candidateSamplesGt0_55mm=int((d>.55).sum()),candidateSamplesGt1_05mm=int((d>1.05).sum()),stockToCandidateMaxApproxMm=float(e.max()),candidateGt0_55Fraction=float((d>.55).mean()))
  elif len(sb):q['stockNoSourceSeparatedWitness']=True
  rows.append(q)
(D/'contact-spatial0230.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2));print(rows)
