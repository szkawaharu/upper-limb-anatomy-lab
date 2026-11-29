"""Screen all nonadjacent surface pairs over complete linear intervals."""
import os,json
from pathlib import Path
import numpy as np
from linear_swept_separation import certify_batch,screen_linear_motion

def synthetic():
    A=np.array([[0.,0,0],[1,0,0],[0,1,0]])
    B=np.array([[.2,.2,.3],[.7,.2,.3],[.2,.7,.3]])
    C=B-[0,0,.6]
    f,_=certify_batch(A[None],A[None],B[None],C[None])
    assert 0 in f # endpoints separate but midpoint is coplanar overlap
    f,_=certify_batch(A[None],(A+[2,3,4])[None],B[None],(B+[2,3,4])[None])
    assert not f # common translation
    f,_=certify_batch(A[None],A[None],B[None],(B+[1,0,0])[None])
    assert not f
    faces=np.array([[0,1,2],[3,4,5]])
    assert screen_linear_motion(np.vstack([A,B]),np.vstack([A,C]),faces)['unresolvedCount']==1
    assert screen_linear_motion(np.vstack([A,B]),np.vstack([A,B]),faces)['unresolvedCount']==0
    print('PASS swept separation: hidden midpoint overlap, common translation, separated motion, swept broad phase',flush=True)
synthetic()
src=Path(os.environ['QA_INPUT']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
files=sorted(src.glob('accepted-*-index-*.npz'));assert files
old=np.load(os.environ['QA_INTERPOLATION_SEED']) if 'QA_INTERPOLATION_SEED' in os.environ else None
rows=[]
for f in files:
    new=np.load(f)
    if old is not None:
        for k in ['rest','tets','faces','fixed','classes','center']:assert np.array_equal(old[k],new[k]),k
        a,b=int(old['index']),int(new['index'])
        if a==b:
            assert np.array_equal(old['nodes'],new['nodes']);old=new;continue
        row={'fromIndex':a,'toIndex':b,'fromDeg':a*.375,'toDeg':b*.375,**screen_linear_motion(old['nodes'],new['nodes'],new['faces'])}
        rows.append(row)
        print('LEVATOR_SWEPT_CASE '+json.dumps({**row,'unresolved':row['unresolved'][:10]}),flush=True)
    old=new
assert rows
report={'rows':rows,'allIntervalsScreenedSeparated':all(r['allNonadjacentPairsSeparatedByScreen'] for r in rows),'sharedFeatureMotionCertified':False,'boneContactCertified':False,'exactArithmeticCertified':False,'productAccepted':False}
(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
print('LEVATOR_SWEPT_REPORT '+json.dumps({'intervals':len(rows),'allIntervalsScreenedSeparated':report['allIntervalsScreenedSeparated'],'maxUnresolvedPairs':max(r['unresolvedCount'] for r in rows),'totalSweptCandidates':sum(r['nonadjacentSweptAabbCandidates'] for r in rows)}),flush=True)
