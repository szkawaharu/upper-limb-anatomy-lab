"""Fresh guarded slide common-map mathematics with additional EXISTING
stock static endpoint-proxy ambient anchor rows. No stock geometry rendered
by this map, no altered LAT true attachments, no claim of stock material
shape. Fixed common H12/H8 with those rows conflicts exactly; retained
separate fixed modeling path. Alternate T passes numerical necessary
pin-pair reference screen at 90; actual field still needs independent proof."""
from pathlib import Path
base=Path('research/20261231-1200/common-fast-margin1200.py').read_text()
base=base.replace("tag=f'commonmargin-", "tag=f'commonstatic-")
base=base.replace("t0=time.time()\nlo", "t0=time.time();assert mode=='slide' and h==12 and phase==(0,0,0)\nlo")
needle="F=g.F;occ,bound,proof=mat.o.occupancy"
init="""# Extend constraint rows only in the ambient chart. Original LAT
# source vertices and source occupancy are exactly unchanged.
import hashlib
Rstock=Path('/tmp/stock-component1000');sr=json.load(open(Rstock/'receipt.json'));assert sr['allPassed'];extra=[];extraInfo=[]
for k in ['v58Serratus','v59TrapLower']:
 rec=next(x for x in sr['source']if x['id']==k)
 def rd(q,dtype,shape):
  b=(Rstock/'reference'/q['name']).read_bytes();assert g.H(b)==q['sha'];return np.frombuffer(b,dtype).reshape(shape)
 xx=rd(rec['files']['rest'],'<f4',(-1,3)).astype(float)/g.S;ww=rd(rec['files']['weights'],'<f4',(-1,));sel=(ww==0)&np.all((xx>=lo)&(xx<=lo+(n-1)*h),axis=1);extra.append(xx[sel]);extraInfo.append({'muscle':k,'staticProxyAnchorsInside':int(sel.sum())})
XP=np.concatenate([g.X[pin],*extra]);PO=np.r_[po,np.zeros(sum(len(x)for x in extra),int)];pj,pw=g.weights(XP,lo,n,h);support=np.unique(pj);B=np.zeros((len(XP),len(support)))
for i in range(len(XP)):
 for j,w in zip(pj[i],pw[i]):
  B[i,np.searchsorted(support,j)]+=w
U,sv,W0=np.linalg.svd(B,full_matrices=False);rank=int((sv>sv[0]*1e-12).sum());V=W0[:rank];Sv=sv
dest=XP.copy()
for k in [1,2]:dest[PO==k]=g.transform(XP[PO==k],k,g.rigs[90])
d1=(U[:,:rank].T@dest)/Sv[:rank,None];res=float(np.abs(B@(V.T@d1)-dest).max());assert res<5e-8
info['extraExistingStockStaticProxies']=extraInfo;info['combinedRank']=rank;info['combinedTargetResidualMm']=res
ref=json.load(open('../grid1230/monotone-reference-search1230.json'));assert ref['globalMinimum']>.005;T1=np.array(ref['referenceMatrix']);assert np.linalg.det(T1)>0
"""
base=base.replace(needle,init+needle)
i=base.index('Xpin=g.X[pin];pj,pw=');j=base.index('rig=g.rigs[90]',i)
base=base[:i]+"Xpin=XP\n"+base[j:]
base=base.replace("for k in [1,2]:dest[po==k]=transform(Xpin[po==k],k,t)", "for k in [1,2]:dest[PO==k]=transform(Xpin[PO==k],k,t)")
base=base.replace("def R(t):return Rotation.from_rotvec(rots[2]*(refFrac*t)).as_matrix()", "def R(t):return (np.eye(3)+t*(T1-np.eye(3))).T")
base=base.replace("assert np.array_equal(pos[pin],(des*g.S).astype('<f4'))","assert np.array_equal(pos[pin],(des[:len(pin)]*g.S).astype('<f4'));assert np.max(np.abs(B@prev[support]-des))<5e-8")
base=base.replace("if time.time()-t0>800:", "if time.time()-t0>270:")
base=base.replace("'scope':__doc__","'scope':'Guarded slide fresh common mathematical experiment with additional unchanged static stock endpoint-proxy ambient constraints; alternate linear reference; no stock mesh or release claim'")
assert "Xpin=XP" in base and "T1-np.eye(3)" in base and "PO==k" in base
exec(compile(base,'guarded-common-static-experiment','exec'))
