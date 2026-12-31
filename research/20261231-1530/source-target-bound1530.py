"""Necessary geometric feasibility of tentative source-ray transport
targets under the existing owner pins and maximum local stretch 2.0
of a common convex ambient material chart. These are not anatomical
coverage requirements: failure only rejects this exact soft guide under
these chart/pin constraints, never authorizes changing source owners.
No model geometry changed."""
from pathlib import Path
import json,numpy as np,hashlib,collections
from scipy.spatial.transform import Rotation
from scipy.spatial.distance import cdist
D=Path('../grid1400');G=Path('../grid1500');R=Path('/tmp/stock-component1000');S=.00555
r=json.load(open(G/'intermediate-all-source1530.json'));sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];ss={x['id']:x for x in sr['source']};rig={x['angle']:x['meta']['bones']for x in sr['poses']};P=D/'neighbor-raw1430'
H=lambda b:hashlib.sha256(b).hexdigest()
def rd(f,t):return np.fromfile(f,t)
def tx(v,b):
 if b is None:return v.copy()
 return Rotation.from_quat(b['q']).apply(v-np.array(b['rest'])/S)+np.array(b['p'])/S
def transform(v,angle,b):return tx(v,rig[angle].get(b))
pins={}
m=json.load(open(D/'trap/trap-compare-manifest.json'));X=rd(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);C=rd(D/'trap/trap-owner.u8','u1');assert H(X.tobytes())==m['sourceRestSHA']and H(C.tobytes())==m['classesSHA'];pins['v59TrapUpper']=(X[C!=0],np.where(C[C!=0]==1,'trunk','clavicle'),np.flatnonzero(C!=0))
for q in json.load(open(P/'receipt.json'))['rows']:
 k=q['id'];x=rd(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;parent=rd(P/f'{k}-parent.bin','<u4');f=ss[k]['files']['weights'];raw=(R/'reference'/f['name']).read_bytes();assert H(raw)==f['sha'];w=np.frombuffer(raw,'<f4')[parent];sel=(w==0)|(w==1);pins[k]=(x[sel],np.where(w[sel]==0,q['a'],q['b']),np.flatnonzero(sel))
rows=[];details=[]
for (a,k,b),L in sorted(((key,[w for w in r['witnesses'] if (w['angle'],w['sourceMuscle'],w['bone'])==key and w['sourceFirstMm']<=20]) for key in set((w['angle'],w['sourceMuscle'],w['bone']) for w in r['witnesses'])),key=lambda z:z[0]):
 if k not in pins or not L:continue
 X,O,I=pins[k]
 Y=X.copy()
 for o in sorted(set(O)):Y[O==o]=transform(X[O==o],a,o)
 P0=np.array([x['sourcePointMm']for x in L]);Q=transform(P0,a,b);bad=0;ratio=[];margins=[];witness=[]
 for start in range(0,len(L),128):
  U=P0[start:start+128];V=Q[start:start+128];d0=cdist(U,X);d1=cdist(V,Y);margin=d1-2*d0;j=margin.argmax(1);ix=np.arange(len(U));mx=margin[ix,j]
  ar=np.divide(d1,d0,out=np.full_like(d0,np.inf),where=d0>1e-9);ar[d0<=1e-9]=0
  for idx,(pi,ex) in enumerate(zip(j,mx)):
   row=L[start+idx];result={'angle':a,'muscle':k,'bone':b,'pixel':row['pixel'],'sourcePointMm':row['sourcePointMm'],'targetPointMm':V[idx].tolist(),'sourcePinIndex':int(I[pi]),'sourcePinOwner':str(O[pi]),'sourcePinMm':X[pi].tolist(),'posedPinMm':Y[pi].tolist(),'sourcePairMm':float(d0[idx,pi]),'targetPairMm':float(d1[idx,pi]),'excessOver2Mm':float(ex)}
   if ex>1e-6:witness.append(result)
   margins.append(float(ex));ratio.append(float(ar[idx].max(initial=0)))
  bad+=int((mx>1e-6).sum())
 rows.append({'angle':a,'muscle':k,'bone':b,'nearRayRows':len(L),'sourceOwnerPins':len(X),'maxStretch2NecessaryFailures':bad,'maxExcessMm':max(margins),'maxRatio':max(ratio),'worstWitness':max(witness,key=lambda z:z['excessOver2Mm'])if witness else None})
 details.extend(witness)
 print(rows[-1],flush=True)
out={'scope':__doc__,'rows':rows,'failedWitnesses':details,'releaseReady':False};(G/'source-target-bound1530.json').write_text(json.dumps(out,indent=2))
