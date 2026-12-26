"""Proof composition: exact prior 0–80 chart, 320 full own native intervals
and independent recheck of both tiny changed-face windows. No whole-body,
mutual, material-local or physical-device release acceptance."""
from pec_chart2030 import *
O=P('recovery1226-1830/work/next90');R=P('recovery1226-1730/work/next80');D=P('recovery0100/work')
prior=R/'1730-p90-trap-0-80-own-proof.json';r=J(prior);ap=R/'1730-p90-trap-0-80-final-joined.npz';bp=O/'1830-p90-trap-80-90-sequential.npz';cp=O/'1830-p90-trap-80-90-smallface.npz';out=O/'1830-p90-trap-0-90-joined.npz'
ss=D/(bp.stem+'-fast2-grouped-self-0-320-8.json');bb=D/(bp.stem+'-grouped-continuous-0-320-23-clavicle.json');sh=D/(cp.stem+'-shape-volume.json')
assert r['candidateSHA']==H(ap) and r['counts']==dict(shapeVolume=2560,self=2560,bone23=2560,total=2560); assert J(ss)['sourceSHA']==J(bb)['sourceSHA']==H(bp); assert J(sh)['sourceSHA']==H(cp)and J(sh)['allPassed']and len(J(sh)['rows'])==320
S=J(ss);B=J(bb);assert sum(x['intervals']for x in S['rows'])==sum(x['intervals']for x in B['rows'])==320 and all(x['allPassed']for x in S['rows']) and B['allPassed'] and len(B['checkedBones'])==23
import zipfile,shutil
a=np.load(ap);b=np.load(bp);c=np.load(cp);q=np.load(out);F=c['sourceFaces'];C=c['classes'];X=c['rest'];A=c['anglesDeg'];A0=a['anglesDeg']
def mmapchart(p):
 fn=O/(p.stem+'-proof-mmap.npy')
 with zipfile.ZipFile(p) as z, z.open('nodesWorldFloat32.npy') as r,fn.open('wb') as w:shutil.copyfileobj(r,w,1024*1024)
 return np.load(fn,mmap_mode='r')
Q=mmapchart(cp);B0=mmapchart(bp);pre=mmapchart(ap);join=mmapchart(out)
def eq(a,b):
 assert a.shape==b.shape
 return all(np.array_equal(a[k:k+8],b[k:k+8])for k in range(0,len(a),8))
assert np.array_equal(pre[-1],Q[0])and eq(join[:len(pre)],pre)and eq(join[len(pre):],Q[1:])and np.array_equal(q['anglesDeg'],np.r_[A0,A[1:]])
assert all(np.array_equal(w['rest'],X)and np.array_equal(w['sourceFaces'],F)and np.array_equal(w['classes'],C) for w in [a,b,c,q])
changed=np.concatenate([(B0[k:k+8].view('u4')!=Q[k:k+8].view('u4')).any(2)for k in range(0,len(Q),8)]);assert not changed[:,C!=0].any();fi=np.flatnonzero(changed.any(0)[F].any(1))
windows=[(48,176,4,8),(236,252,4,4)];mask=np.zeros(len(A),bool);proofs=[prior,ss,bb,sh]
for l,h,sg,bg in windows:
 mask[l+1:h]=True
 sp=D/(cp.stem+f'-fast2-grouped-self-{l}-{h}-{sg}.json');bp0=D/(cp.stem+f'-grouped-continuous-{l}-{h}-23-clavicle.json');sr,br=J(sp),J(bp0)
 assert sr['sourceSHA']==br['sourceSHA']==H(cp) and sum(x['intervals']for x in sr['rows'])==sum(x['intervals']for x in br['rows'])==h-l and all(x['allPassed']for x in sr['rows']) and br['allPassed']and sr['faces']==len(fi) and set(fi)<=set(br['changedFaceIds']) and len(br['checkedBones'])==23
 proofs.extend([sp,bp0])
assert not changed[~mask].any() and not changed[:,C!=0].any()
assert S['faces']==len(F) and B['changedFaceIds']==list(range(len(F)))
rig=O/'1830-rig-plane90-90-dense.json';old=R/'1730-rig-plane90-80-dense.json';assert H(old)==r['rigSHA'] and H(rig)==B['rigSHA'] and J(old)['rows']==[x for x in J(rig)['rows']if x['elev']<=80]
p=O/'1830-p90-trap-0-90-own-proof.json';p.write_text(json.dumps(dict(scope=__doc__,candidateSHA=H(out),extensionSHA=H(cp),priorSHA=H(ap),originalExtensionSHA=H(O/'1830-p90-trap-80-90-sequential.npz'),proofSHAs={str(x):H(x)for x in proofs},rigSHA=H(rig),range=[0,90],counts=dict(shapeVolume=2880,self=2880,bone23=2880,total=2880),changedFaceCount=len(fi),changedWindows=[[81.5,85.5],[87.375,87.875]],exact80Join=True,allPassed=True,releaseEligible=False),indent=2));print(H(out),H(p),flush=True)
