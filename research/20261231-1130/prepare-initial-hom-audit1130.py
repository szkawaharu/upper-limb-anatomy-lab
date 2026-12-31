"""Reconstruct the exact numerical local initializer arrays used by oriented
fixed/guarded trials, only for independent before/after contact auditing.
No initializer is accepted whole-body. Guarded true owner projection uses
the original retained pin rows exactly as in the optimizer.
"""
from pathlib import Path
import sys,json,hashlib,importlib.util,os,numpy as np
P=Path('research/20261231-1000');O=Path('../grid1100')
s=importlib.util.spec_from_file_location('mat',P/'component-material1000.py');mat=importlib.util.module_from_spec(s);s.loader.exec_module(mat);p=mat.p;g=p.g
mode=sys.argv[1];tag=f'initial-hom-{mode}-h8-c0.3';old=json.load(open(O/'joint-hom-fixed-h8-c0.3.json'));assert old['reached']==1 and old['final']['bad']==0
from types import SimpleNamespace
sgsp=importlib.util.spec_from_file_location("sg",Path("research/20261231-1030/sliding-coupled-patch1030.py"));sg=importlib.util.module_from_spec(sgsp);sgsp.loader.exec_module(sg);os.environ["SLIDE_RESERVE_TIGHTEN"]=".005"
combined=g.X0.copy();files=[];checks=[];slideChecks=[]
for c,h,ph in [(0,16,(0,0,0)),(7,8,(1,1,0)),(8,16,(0,0,0))]:
 f=O/f'joint-hom-fixed-h8-c0.3-g{c}.npz';x=np.load(f);assert json.load(open(f.with_name(f.stem+'-exact-material.json')))['allPassed']
 lo,n,node,ix,pin,po,support,V,d,info=p.constraint(c,'fixed' if c==0 else mode,h,ph,90);assert np.array_equal(lo,x['lo'])and np.array_equal(n,x['n'])
 Y=x['field'].copy();Y[support]+=V.T@(d-V@Y[support])
 j,w=g.weights(g.X[ix],lo,n,h);pos=(np.einsum('ij,ijk->ik',w,Y[j])*g.S).astype('<f4');dest=g.X[pin].copy()
 for k in [1,2]:dest[po==k]=g.transform(g.X[pin[po==k]],k,g.rigs[90])
 assert np.array_equal(pos[np.searchsorted(ix,pin)],(dest*g.S).astype('<f4'))
 allia,allib=g.tetra_edges(n);active=np.tile(x['retained'].ravel(),6);surf=np.tile(x['boundary'].ravel(),6)[active];q=mat.metrics(g.J(Y,allia[active],allib[active],h),surf);assert q['badTets']==0
 if mode=='slide' and c in [7,8]:
  guard=sg.Guard(SimpleNamespace(g=g,h=h,mode=mode),c,SimpleNamespace(lo=lo,n=n),20 if c==7 else 40);q0=guard.measure(Y);assert not(q0['patchGapCount'] or q0['signedDepthCount']);slideChecks.append(q0)
 a=O/f'{tag}-g{c}.npz';np.savez_compressed(a,lo=lo,n=n,step=h,field=Y,sourceIndices=ix,position=pos,retained=x['retained'],boundary=x['boundary']);files.append({'group':c,'file':a.name,'sha':g.H(a.read_bytes()),'fieldSHA':g.H(Y.tobytes()),'pinF32Exact':True});combined[ix]=pos;checks.append(q)
combined.tofile(O/(tag+'.f32'));r={'scope':__doc__,'mode':mode,'files':files,'combinedSHA':g.H(combined.tobytes()),'best':{'materialBad':0,'slideFailures':sum(q['patchGapCount']+q['signedDepthCount']for q in slideChecks),'guardedPatchChecks':slideChecks,'materialNumerical':checks},'releaseReady':False};(O/(tag+'.json')).write_text(json.dumps(r,indent=2))
print(mode,'numerical initial material and original pin rows passed',r['combinedSHA'])
