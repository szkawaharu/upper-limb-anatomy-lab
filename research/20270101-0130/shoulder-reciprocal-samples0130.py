"""Build fixed actual neighbor sample set around source-bound clavicle gap.
Nearest points of moving middle H2 surface stored with immutable original
middle source reserve. All nine measured neighbor geometries, source
partition for corrected deltoids, no source reassignment."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,sys,time
D=Path('../grid1400');G=Path('../grid0130');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time();tag='middle-trap-localh2-depth-edges0100';P=D/(tag+'-part');q=json.load(open(P/'receipt.json'))
def rd(p,t,h):b=Path(p).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
def rd0(fn,t,h):return rd(P/fn,t,q[h])
def canonical(x,units):
 if units=='mm':return x.astype(float)
 if units=='world':return x.astype(float)/S
 assert units=='atlas';return np.c_[-(x[:,0]+14),1.7/S+x[:,2]-1341,x[:,1]+72+.08/S]
X=canonical(rd0('middle-source-original.bin','<f8','sourceAtlasSHA'),'atlas');F0=rd0('middle-source-faces.bin','<u4','sourceFacesSHA');Y=rd0('middle-decoded.bin','<f8','decodedSHA')/S;F=rd0('middle-faces.bin','<u4','facesSHA')
guide=json.load(open(G/'middle-shoulder-guide0130.json'));Vg=np.array([r['current']for r in guide['rows']]+[r['posedBoneMm']for r in guide['rows']]);pad=float(sys.argv[1])if len(sys.argv)>1 else 10.;lo=Vg.min(0)-pad;hi=Vg.max(0)+pad
ns=json.load(open(G/'nine-B-middle-neighbors0130.json'))['neighbors']
# Map corrected deltoid split child geometry to exact canonical source
# coordinates; the existing raw-source face/parent hashes already checked.
p=D/'shared-midpost-canonical-partition-h6-p000/shared-midpost-canonical-partition2100.npz';a=np.load(p);src=a['source'];faces=a['faces'];parents=a['parent'];rr=json.load(open(D/'shared-midpost-canonical2100/manifest.json'))['ranges'];delta={}
for v in rr:
 k=v['id'];s,e,f0,f1=(v[n]for n in ['vertexStart','vertexEnd','faceStart','faceEnd']);mask=(parents>=f0)&(parents<f1);ix=np.union1d(np.arange(s,e),np.unique(faces[mask]));FF=np.searchsorted(ix,faces[mask]).astype('<u4');delta[k]=(src[ix].astype(float)/S,FF)
# Verify source coordinates expressed in canonical millimeters.
assert all(np.max(abs(v[0]))>100 for v in delta.values())
uP=D/'upper-contact-h3-bidirectional-b0130-part';uq=json.load(open(uP/'receipt.json'));upper=rd(uP/'trap-source-mm.bin','<f8',uq['sourceMmSHA'])
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
data=[];idx=[]
for r in ns:
 f=r['files'];k=r['muscle'];A=rd(f['positions']['path'],f['positions']['dtype'],f['positions']['hash']).astype(float)/S
 if ((A.min(0)>hi)|(A.max(0)<lo)).any():continue
 AF=rd(f['faces']['path'],'<u4',f['faces']['hash'])
 if k in delta:
  B,FF=delta[k];assert np.array_equal(FF,AF)
 elif k=='v59TrapUpper':B=upper;assert H(AF.tobytes())==uq['facesSHA']
 else:
  B=canonical(rd(f['source']['path'],f['source']['dtype'],f['source']['hash']),r['sourceUnits']);assert H(AF.tobytes())==f['source-faces']['hash'],(k,r['id'])
 assert len(B)==len(A)
 ii=np.flatnonzero(((A[AF].min(1)<=hi)&(A[AF].max(1)>=lo)).all(1))
 if len(ii)==0:continue
 ids=np.unique(AF[ii]);E=np.unique(np.sort(AF[ii][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda v:np.vstack([v[ids],v[AF[ii]].mean(1),v[E].mean(1)])
 u=sample(B);v=sample(A);# restrict actual samples to bounded neighborhood, faces crossing boundary still sampled
 keep=((v>=lo)&(v<=hi)).all(1);u=u[keep];v=v[keep]
 if not len(v):continue
 data.append((u,v));idx.append(dict(key=r['id'],muscle=k,angles=r['angles'],points=len(v),sourceSampleSHA=H(u.tobytes()),poseSampleSHA=H(v.tobytes())))
 print(k,r['angles'],len(v),flush=True)
RX=np.concatenate([x[0]for x in data]);RQ=np.concatenate([x[1]for x in data]);offset=np.cumsum([0]+[len(x[0])for x in data])
with nd.Mesh(X,F0)as M:ds,_,_,fs,_=M.query(RX,threads=6)
with nd.Mesh(Y,F)as M:d0,fi,bc,fl,_=M.query(RQ,threads=6)
reserve=np.maximum(-ds,0);a=np.maximum(-d0,0)-reserve;err=np.abs(np.linalg.norm(RQ-np.einsum('ij,ijk->ik',bc,Y[F[fi]]),axis=1)-np.abs(d0));assert err.max(initial=0)<1e-8
meta=dict(scope=__doc__,pad=pad,points=len(a),samples=idx,offsets=offset.tolist(),poseBounds=[lo.tolist(),hi.tolist()],sourceSampleSHA=H(RX.tobytes()),posedSampleSHA=H(RQ.tobytes()),moverBaseSHA=q['decodedSHA'],moverFaceSHA=q['facesSHA'],baselineAdverse=int((a>.005).sum()),uncertain=int(((fs!=0)|(fl!=0)).sum()),witnessResidualMm=float(err.max(initial=0)),releaseReady=False,seconds=time.time()-ts)
np.savez_compressed(G/'shoulder-reciprocal-samples0130.npz',X=RX,Q=RQ,reserve=reserve,d0=d0,face=fi,bary=bc,flag=fl,sourceFlag=fs);(G/'shoulder-reciprocal-samples0130.json').write_text(json.dumps(meta,indent=2));print({k:v for k,v in meta.items()if k not in ['samples','offsets']},flush=True)
