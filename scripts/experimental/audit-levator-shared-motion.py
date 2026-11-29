"""Audit shared features throughout saved linear interpolation intervals."""
import os,json
from pathlib import Path
import numpy as np
from linear_shared_feature import certify_shared,audit_shared_motion

def synthetic():
    p=np.array([[0.,0,0],[1,0,0],[0,1,0],[0,-1,0]],float)
    faces=np.array([[0,1,2],[0,1,3]])
    assert audit_shared_motion(p,p,faces)['allSharedPairsSeparatedBeyondSharedFeature']
    q=p.copy();q[3]=[.2,.2,0]
    assert not audit_shared_motion(q,q,faces)['allSharedPairsSeparatedBeyondSharedFeature']
    # A nondegenerate moving shared edge with both triangles on opposite sides.
    q=p.copy();q[1]=[1,.2,.1];q[2]=[0,1,.2];q[3]=[0,-1,-.2]
    assert audit_shared_motion(p,q,faces)['allSharedPairsSeparatedBeyondSharedFeature']
    v=np.array([[0.,0,0],[1,0,0],[0,1,0],[-1,0,1],[0,-1,1]])
    f=np.array([[0,1,2],[0,3,4]])
    assert audit_shared_motion(v,v,f)['allSharedPairsSeparatedBeyondSharedFeature']
    w=v.copy();w[3]=[.2,.1,0];w[4]=[.1,.2,0]
    assert not audit_shared_motion(w,w,f)['allSharedPairsSeparatedBeyondSharedFeature']
    print('PASS shared motion: shared edge, moving edge, shared vertex, overlapping faces rejected',flush=True)
synthetic()
src=Path(os.environ['QA_INPUT']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
files=sorted(src.glob('accepted-*-index-*.npz'));assert files
old=np.load(os.environ['QA_INTERPOLATION_SEED']) if 'QA_INTERPOLATION_SEED' in os.environ else None
rows=[]
for f in files:
    new=np.load(f)
    if old is None:
        old=new;continue
    for k in ['rest','tets','faces','fixed','classes','center']:assert np.array_equal(old[k],new[k]),k
    a,b=int(old['index']),int(new['index'])
    if a==b:
        assert np.array_equal(old['nodes'],new['nodes']), 'duplicate frame differs'
        old=new;continue
    result=audit_shared_motion(old['nodes'],new['nodes'],new['faces'])
    row={'fromIndex':a,'toIndex':b,'fromDeg':a*.375,'toDeg':b*.375,**result}
    rows.append(row)
    print('LEVATOR_SHARED_MOTION_CASE '+json.dumps({**row,'groups':[dict(g,unresolved=g['unresolved'][:10]) for g in row['groups']]}),flush=True)
    old=new
assert rows, 'no nonzero interpolation interval audited'
report={'rows':rows,'allSharedIntervalsSeparated':all(r['allSharedPairsSeparatedBeyondSharedFeature'] for r in rows),'productAccepted':False,'exactArithmeticCertified':False}
(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
print('LEVATOR_SHARED_MOTION_REPORT '+json.dumps({'intervals':len(rows),'allSharedIntervalsSeparated':report['allSharedIntervalsSeparated'],'unresolved':sum(g['unresolvedCount'] for r in rows for g in r['groups']),'totalSharedPairs':sum(g['pairs'] for r in rows for g in r['groups'])}),flush=True)
