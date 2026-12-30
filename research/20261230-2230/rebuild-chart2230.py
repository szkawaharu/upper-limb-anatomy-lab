"""Independent immutable exact source chart for repeated sampled pose
evaluation. No use of primary chart or posed geometry. Rebuild exact
main/local/fine barycentric coordinates directly from original Float32
and rational source vertices, lattice definitions verified. Reuse only
with exact mesh/source/lattice identities. Research only."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,pickle,hashlib,time,math
D=Path('work2000advance');B=D/'expanded-source';P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);p=np.load(B/'compact-common-partition1200.npz');used=p['used'];F=p['faces'];r=json.load(open(B/'common-source-partition1200.json'));M=json.load(open(P/'manifest.json'));rr=M['files']['sourceFloat32'];b=(P/rr['file']).read_bytes();assert H(b)==r['sourceSHA']==rr['sha256'];X=np.frombuffer(b,rr['dtype']).reshape(rr['shape']);raw=(B/'common-source-partition1200-exact.json.gz').read_bytes();assert H(raw)==r['exactCoordinatesGzipSHA'];new=json.loads(gzip.decompress(raw));n0=len(X)
G=Path('work2230recover/fields/work2200next');gfiles=[G/f'minslack-field-fixed-1.21875-{k}.npz'for k in ['main','local']]+[G/'minslack-fine-fixed-1.21875.npz'];gr=[]
for f in gfiles:
 g=np.load(f);n=tuple(map(int,g['sourceShape']));lo=tuple(Q.from_float(float(x))for x in g['origin']);h=Q.from_float(float(g['step']));hi=tuple(lo[j]+h*(n[j]-1)for j in range(3));gr.append((n,lo,h,hi))
assert any(gr[0][1][k]>=gr[1][3][k]or gr[1][1][k]>=gr[0][3][k]for k in range(3))
def locate(x,k):
 n,l,h,u=gr[k]
 if any(x[j]<l[j] or x[j]>u[j]for j in range(3)):return None
 c=tuple(min(n[j]-2,int((x[j]-l[j])//h))for j in range(3));f=tuple((x[j]-l[j])/h-c[j]for j in range(3));o=sorted(range(3),key=lambda j:(-f[j],j));w=(1-f[o[0]],f[o[0]]-f[o[1]],f[o[1]]-f[o[2]],f[o[2]]);assert sum(w)==1 and min(w)>=0
 corners=[list(c)]
 for ax in o:
  q=corners[-1].copy();q[ax]+=1;corners.append(q)
 ids=tuple((q[0]*n[1]+q[1])*n[2]+q[2]for q in corners);den=math.lcm(*(v.denominator for v in w));num=tuple(v.numerator*(den//v.denominator)for v in w);assert sum(num)==den
 # direct rational source reconstruction (independent incidence check)
 for j in range(3):assert sum(Q(u,den)*(l[j]+q[j]*h)for q,u in zip(corners,num))==x[j]
 return k,ids,num,den
base=[];fine=[];outside=np.empty((len(used),3),'<f8');t=time.time()
for j,i in enumerate(used):
 x=tuple(Q.from_float(float(v))/S for v in X[int(i)])if i<n0 else tuple(Q(v)for v in new[int(i)-n0])
 outside[j]=[float(v*S)for v in x]
 # Exact containment and topology, no floating-point prefilter.
 q=locate(x,0)or locate(x,1);f=locate(x,2);assert f is None or q is not None and q[0]==0
 base.append(q);fine.append(f)
 if j%100000==0:print('independent source vertices',j,'seconds',round(time.time()-t,1),flush=True)
for k,v in [('base',base),('fine',fine)]:
 b=pickle.dumps(v,protocol=5);(D/f'independent-{k}-chart.pkl').write_bytes(b)
outside.tofile(D/'independent-source-world.bin')
o={'scope':__doc__,'vertices':len(used),'facesSHA':H(F.astype('<u4').tobytes()),'usedSHA':H(used.tobytes()),'sourceSHA':r['sourceSHA'],'sourceExactSHA':r['exactCoordinatesDecodedSHA'],'gridDefinition':[{'shape':n,'origin':list(map(str,l)),'step':str(h)}for n,l,h,u in gr],'baseSHA':H((D/'independent-base-chart.pkl').read_bytes()),'fineSHA':H((D/'independent-fine-chart.pkl').read_bytes()),'outsideSHA':H(outside.tobytes()),'seconds':time.time()-t,'releaseReady':False}
(D/'independent-chart2000.json').write_text(json.dumps(o,indent=2));print(o,flush=True)
