"""Decompose measured 135° source-near visible bone gap by stock rest
decimation and stock pose transport, with the same original bone-material
witnesses. Distances are unsigned on potentially open stock surfaces.
The high-resolution replacement muscles are separately identified; their
stock comparison is not their actual displayed candidate. Proximity and
legacy skinning weights are not anatomical ownership or release evidence."""
import json,gzip,hashlib,importlib.util,sys
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.spatial.transform import Rotation
P=Path('/tmp/stock-broad0300');R=Path('/tmp/source0600');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(P/'receipt.json'));source=json.load(open(R/'receipt.json'));w=json.load(gzip.open('research/20270101-0600/source-relative-gap-witness0600.json.gz'))
assert r['allPassed']and len(w)==1533
src={q['id']:q for q in r['source']};poses={q['angle']:q for q in r['poses']};assert 0 in poses and 135 in poses
ndspec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(ndspec);ndspec.loader.exec_module(nd)
def load(p,q,d,sz=None):
 b=(p/q['name']).read_bytes();assert H(b)==q['sha'] and len(b)==q['bytes'];a=np.frombuffer(b,d);return a if sz is None else a.reshape(-1,sz)
def transform(points,bone,angle):
 f=poses[angle]['meta']['bones'][bone];return Rotation.from_quat(f['q']).apply(points-np.array(f['rest'])/S)+np.array(f['p'])/S
by=defaultdict(list)
# Deduplicate by exact source location binned to 1 mm, retaining max
# same-source separation witness where multiple view rays coincide.
for x in sorted(w,key=lambda x:-x['sourceSeparationIncreaseMm']):
 key=x['bone'],x['sourceNearestMuscle'];k=tuple(np.floor(x['boneSourceMm']).astype(int))
 if not any(y[0]==k for y in by[key]):by[key].append((k,x))
row=[];details=[]
replaced={'v59TrapUpper','v59TrapMiddle','v59TrapLower','v60DeltMid','v60DeltPost'}
def summary(a):
 a=np.asarray(a);return dict(min=float(a.min()),median=float(np.median(a)),p90=float(np.quantile(a,.9)),max=float(a.max()))
for (bone,k),items in by.items():
 a=[x for _,x in items];A=np.array([x['boneSourceMm']for x in a]);B=transform(A,bone,135);assert np.max(abs(B-np.array([x['bonePosedMm']for x in a])))<1e-8
 N=transform(A,bone,0);st=src[k];F=load(P/'reference',st['files']['faces'],'<u4',3);V=load(P/'reference',st['files']['rest'],'<f4',3).astype(float)/S;weight=load(P/'reference',st['files']['weights'],'<f4')
 Z0=load(P,poses[0]['files'][k],'<f4',3).astype(float)/S;Z135=load(P,poses[135]['files'][k],'<f4',3).astype(float)/S
 with nd.Mesh(V,F)as M:d0,fi,bc,fl,_=M.query(A,threads=3)
 with nd.Mesh(Z0,F)as M:dN,_,_,_,_=M.query(N,threads=3)
 with nd.Mesh(Z135,F)as M:dP,_,_,_,_=M.query(B,threads=3)
 d0,dN,dP=map(np.abs,[d0,dN,dP]);T=F[fi];M0=np.einsum('ij,ijk->ik',bc,V[T]);M135=np.einsum('ij,ijk->ik',bc,Z135[T]);rigid=transform(M0,bone,135);bw=np.einsum('ij,ij->i',bc,weight[T]);mat=np.linalg.norm(M135-B,axis=1);slip=np.linalg.norm(M135-rigid,axis=1)
 raw=np.abs(np.array([x['sourceDistanceMm']for x in a]));actual=np.array([x['sameSourceMusclePoseDistanceMm']for x in a]);isStock=k not in replaced
 # Original witness was signed for closed raw, unsigned for open stock;
 # compare only unsigned same-muscle where actual rendering is stock.
 if isStock:assert np.max(abs(dP-np.abs(actual)))<1e-7
 q=dict(bone=bone,muscle=k,displayedAt135='stock'if isStock else 'separately corrected raw; stock diagnostic only',views=sorted(set(x['yaw']for x in a)),dedupSourceBins=len(a),rawUnsigned=summary(raw),stockRestUnsigned=summary(d0),stockNeutralUnsigned=summary(dN),stock135Unsigned=summary(dP),stockRestMinusRaw=summary(d0-raw),stock135MinusRest=summary(dP-d0),stock135MinusNeutral=summary(dP-dN),restMatchedMaterial135BoneDistance=summary(mat),restMatchedMaterial135DeviationFromBoneRigid=summary(slip),legacyWeight=summary(bw),within1RawAndStockRest=int(((raw<=1)&(d0<=1)).sum()),within1RestAndExceeds3At135=int(((d0<=1)&(dP>3)).sum()),actualSameSource135=summary(np.abs(actual)))
 row.append(q);print(bone,k,'bins',len(a),'raw/rest/neutral/135 median',*[round(q[x]['median'],3)for x in ['rawUnsigned','stockRestUnsigned','stockNeutralUnsigned','stock135Unsigned']],'matched material vs rigid median',round(q['restMatchedMaterial135DeviationFromBoneRigid']['median'],3),'legacy weight',round(q['legacyWeight']['median'],4),flush=True)
 for j,x in enumerate(a):details.append(dict(bone=bone,muscle=k,displayedAt135=q['displayedAt135'],sourcePoint=A[j].tolist(),view=x['yaw'],rawUnsigned=float(raw[j]),stockRestUnsigned=float(d0[j]),stockNeutralUnsigned=float(dN[j]),stock135Unsigned=float(dP[j]),actualSameSource135=float(actual[j]),stockRestFace=int(fi[j]),stockRestBary=bc[j].tolist(),stockRestClosest=M0[j].tolist(),posedStockSameMaterial=M135[j].tolist(),rigidBoneExpected=rigid[j].tolist(),legacyWeight=float(bw[j])))
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True);(out/'source-gap-decomposition0630.json').write_text(json.dumps(dict(scope=__doc__,sourceWitnessCount=len(w),dedupBinCount=len(details),rows=row,releaseReady=False),indent=2));(out/'source-gap-decomposition-witness0630.json.gz').write_bytes(gzip.compress(json.dumps(details,separators=(',',':')).encode(),mtime=0))
