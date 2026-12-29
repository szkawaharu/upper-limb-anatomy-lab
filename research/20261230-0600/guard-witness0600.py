"""Independent exact rational intersection classifications of unresolved
interval pairs at actual 1/128 degree field poses (sampled, not continuous).
Records new contacts against the continuously checked relative candidate."""
import numpy as np,json,hashlib
from pathlib import Path
from fractions import Fraction as Q
from scipy.spatial.transform import Rotation
S=.00555;D=Path('../../work0600/stage/research/20261230-0600')
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'rational clipping','exec'))
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');r=np.load('/tmp/ramp0530.npz');q=np.load(D/'absolute-contact-guard0600.npz');F=p['sourceFaces'];C=p['classes'];A=p['anglesDeg'];B=p['nodesWorldFloat32'];X=p['rest'];Z=B.copy();Z[:,q['index']]=q['position'];B[:,r['index']]=r['position']
u=json.load(open(D/'delta2-shared-interval0530.json'));pairs={tuple(x)for row in u['rows']for x in row['unresolvedPairs']};pairs.update([(108556,108610),(108556,108617)])
try:
 n=json.load(open(D/'delta2-nonadjacent-interval0530.json'));pairs.update(tuple(x)for row in n['rows']for x in row['unresolvedPairs'])
except:pass
pairs.update(tuple(x)for row in json.load(open(D/'delta2-nonadjacent-all0530.json'))['rows']for x in row['newPairs']);pairs=sorted(pairs);VV=np.unique(F[np.array(pairs)].ravel());R={round(r['elev']*128):r['bones']for r in json.load(open('/tmp/rig1280530.json'))['rows']}
def pos(Y,i,j):
 t=j/4;v=((1-t)*Y[i,VV].astype(float)+t*Y[i+1,VV].astype(float))/S;r=R[round((A[i]+t/32)*128)]['clavicle'];sel=C[VV]==2;v[C[VV]==1]=X[VV[C[VV]==1]];v[sel]=Rotation.from_quat(r['q']).apply(X[VV[sel]]-np.array(r['rest'])/S)+np.array(r['p'])/S;return (v*S).astype('<f4')
def test(v,a,b):
 a0=np.searchsorted(VV,F[a]);b0=np.searchsorted(VV,F[b]);common=set(a0)&set(b0);typ,l=classify(v[a0],v[b0]);expected=Q(0)
 if len(common)==2:
  k,j=sorted(common);g,h=exact(v[[k,j]]);expected=norm2(sub(g,h))
 if len(common)==0:return typ!='separated',typ
 return typ=='degenerate' or typ=='area' or (len(common)==1 and typ=='segment') or (len(common)==2 and (typ!='segment' or l!=expected)),typ
rows=[]
for i in range(len(A)-1):
 for j in ([0,1,2,3,4]if i==len(A)-2 else[0,1,2,3]):
  y=pos(B,i,j);z=pos(Z,i,j);bad=[];basebad=[]
  for a,b in pairs:
   yb,yt=test(y,a,b);zb,zt=test(z,a,b)
   if yb:basebad.append([a,b,yt])
   if zb:bad.append([a,b,zt])
  rows.append({'angle':float(A[i]+j/128),'baselineBad':basebad,'candidateBad':bad,'new':[r for r in bad if r[:2]not in [x[:2]for x in basebad]]})
 if i%8==0:print(i,len(pairs),'new',sum(len(x['new'])for x in rows),flush=True)
out={'scope':__doc__,'candidateSHA':hashlib.file_digest(open(D/'absolute-contact-guard0600.npz','rb'),'sha256').hexdigest(),'pairs':pairs,'frames':len(rows),'rows':rows,'summary':{'new':sum(len(x['new'])for x in rows),'badFrames':sum(bool(x['new'])for x in rows),'uniqueNewPairs':sorted({tuple(r[:2])for row in rows for r in row['new']})},'releaseReady':False}
(D/'guard-witness-samples0600.json').write_text(json.dumps(out,indent=2));print(out['summary'],flush=True)
