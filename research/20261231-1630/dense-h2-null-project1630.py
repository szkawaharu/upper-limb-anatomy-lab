"""Project numeric H2 nullspace candidate onto exact rational inherited
owner equations. Outer boundary and all unchanged dyadic source values
are exact; proof is independent of numeric SVD projection."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,math,hashlib
D=Path('../grid1400');G=Path('../grid1500');A=Path('../grid1600');R=Path('/tmp/stock-component1000');H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000)
seed='middle-last-local-h2-1600';tag=seed+'-densenull1630';z=np.load(G/(seed+'.npz'));v=np.load(G/(tag+'.npz'));r=json.load(open(A/'dense-h2-owner-null1630.json'));base=json.load(open(G/(seed+'-hybrid1600-integers.json')));den=base['den'];old=[[Q(x,den)for x in row]for row in base['I']];basis=[{int(i):Q(x)for i,x in b.items()}for b in r['exactBasis']];support=sorted(set().union(*(set(b)for b in basis)));co=[]
for j,b in enumerate(basis):
 p=next(i for i,val in b.items()if val==1 and all(i not in bb for k,bb in enumerate(basis)if k!=j));co.append([Q(float(v['field'][p,k]))-Q(float(z['field'][p,k]))for k in range(3)])
new=[x.copy()for x in old]
for i in range(len(new)):
 if i in support:
  for k in range(3):new[i][k]+=sum(b.get(i,Q(0))*a[k]for b,a in zip(basis,co))
 else:
  for k in range(3):
   if v['field'][i,k]!=z['field'][i,k]:new[i][k]=Q(float(v['field'][i,k]))
Y=np.array([[float(x)for x in row]for row in new]);diff=float(np.max(np.abs(Y-v['field'])));assert diff<1e-9
lo=tuple(Q(float(x))for x in z['lo']);n=tuple(map(int,z['n']));hi=tuple(lo[k]+2*(n[k]-1)for k in range(3));stride=[n[1]*n[2],n[2],1];node=np.indices(n).reshape(3,-1).T*2+z['lo'];boundary=np.flatnonzero(((node==node.min(0))|(node==node.max(0))).any(1));assert all(new[i]==old[i]for i in boundary)
def inside(p):return all(lo[k]<=p[k]<=hi[k]for k in range(3))
def canon(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
def row(p):
 u=[(p[k]-lo[k])/2 for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];q=[u[k]-cell[k]for k in range(3)];order=sorted(range(3),key=lambda k:-q[k]);a,b,c=[q[k]for k in order];w=[1-a,a-b,b-c,c];ids=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]]
 for k in order:ids.append(ids[-1]+stride[k])
 return {i:w for i,w in zip(ids,w)if w}
raw=np.fromfile(D/'middle-canonical1430/rawAtlas.f64','<f8').reshape(-1,3);parent=np.fromfile(D/'neighbor-raw1430/v59TrapMiddle-parent.bin','<u4');sr=json.load(open(R/'receipt.json'));r0=next(x for x in sr['source']if x['id']=='v59TrapMiddle');w=np.fromfile(R/'reference'/r0['files']['weights']['name'],'<f4');c=np.fromfile(R/'reference'/r0['files']['rest']['name'],'<f4').reshape(-1,3)
owner=[canon(v)for v in raw[w[parent]==1]]+[tuple(Q(float(x))/S for x in v)for v in c[w==1]];owners=[row(p)for p in owner if inside(p)];assert len(owners)==r['ownerRows']
for rr in owners:
 for k in range(3):assert sum(a*(new[i][k]-old[i][k])for i,a in rr.items())==0
den2=math.lcm(*(p.denominator for row in new for p in row));I=[[int(p*den2)for p in row]for row in new];assert all(Q(x,den2)==v for row0,row1 in zip(I,new)for x,v in zip(row0,row1))
name=tag+'-hybrid1600';path=G/(name+'-integers.json');path.write_text(json.dumps(dict(den=den2,I=I),separators=(',',':')))
np.savez_compressed(G/(name+'-meta.npz'),lo=z['lo'],n=z['n'],step=z['step'],field=Y,referenceRotation=z['referenceRotation'])
o=dict(scope=__doc__,originalIntegerSHA=H((G/(seed+'-hybrid1600-integers.json')).read_bytes()),localIntegerSHA=H(path.read_bytes()),globalFieldSHA=json.load(open(G/'local-h2-exact-field1600.json'))['globalFieldSHA'],exactOwnerRows=len(owners),boundaryNodes=len(boundary),nullCoefficients=[[str(x)for x in row]for row in co],rationalDenominatorBits=den2.bit_length(),maxNumericProjectionDifferenceMm=diff,changedNodes=sum(a!=b for a,b in zip(old,new)),releaseReady=False);(A/'dense-h2-null-project1630.json').write_text(json.dumps(o,indent=2));print(o,flush=True)
