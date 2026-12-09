"""Validate the bounded second step of the 15.25-to-16 degree pilot."""
from trap15_audit_inputs import sha
from trap1525_audit_inputs import load
from trap1550_audit_inputs import entries as previous_entries

SEED_RUN = 48349869494
SOLVE_RUN = 48392537421
PREVIOUS_RUN = 48374716342
PREVIOUS_AUDIT_RUN = 48386648659
PREVIOUS_SHA = '4652f2a603e0e5c3cf6d9631ff18fb3656f9597420fc6ffd5876de5ee39fed5a'
PREFLIGHT_RUN = 48368636196
SEED_AUDIT_RUN = 48362553434
SEED_SHA = '8211943013f9c2ce8aa2b5e7aff155f15559e46ded6cf5462576d0611f740f68'
SEED_GRID = 'c5008834ba4547ee505d83840ab4718a889612bba4c2278472fe4578d627ad9c'
GRID = '4133ee34982fb9c342d785675524b7fbb9e20c0300d3b165fa5e418746a79483'
ANGLES = [15.25 + i/8 for i in range(7)]
ALLOWED = [(a,b) for i in range(0,6,2) for a,b in [(i,i+1),(i,i+2),(i+1,i+2)]]

def chain(rows, rejected):
    pairs = [(r['fromIndex'], r['index']) for r in rows]
    assert pairs in ([(2,4)], [(2,3),(3,4)])
    assert all(type(i) is int and type(j) is int for i,j in pairs)
    assert all(r['passed'] is True and r['elev'] == ANGLES[r['index']] for r in rows)
    assert [(r['fromIndex'],r['index']) for r in rejected] == ([(2,4)] if len(pairs)==2 else [])
    assert all(r['passed'] is False for r in rejected)
    return pairs

def entries(seed, prior, ext, expected_hashes):
    previous, previous_pairs = previous_entries(seed, prior, [PREVIOUS_SHA])
    assert previous_pairs == [(0,2)]
    p,f=(load(d,'report.json') for d in (seed,ext))
    assert p['completed'] is True and p['lastAcceptedIndex']==2 and p['lastAcceptedDeg']==15.25
    assert f['completed'] is False and f['lastAcceptedIndex']==4 and f['lastAcceptedDeg']==15.75
    assert f['boundedTargetIndex']==4 and f['boundedStageCompleted'] is True
    assert p['productAccepted'] is f['productAccepted'] is f['continuousBoneDepthCertified'] is False
    assert p['direction']==f['direction']=='forward'
    assert f['sourceRunId']==SEED_RUN and f['sourceReportSha256']==sha(seed/'report.json')
    assert f['fixtureSha256']==p['fixtureSha256']
    assert f['equilibriumToleranceMm']==.001 and f['innerIterations']==300 and f['stretchStrength']==1000
    assert f['rhoSchedule']==[300.,1000.,3000.,5000.,7500.,10000.]
    assert f['forwardAuditRunId']==SEED_AUDIT_RUN
    assert f['adaptiveGrid']==dict(primaryIndices=[2,4,6],bisectIndices=[1,3,5],preflightRunId=PREFLIGHT_RUN,seedAuditRunId=SEED_AUDIT_RUN)
    assert p['frameGridSha256']==sha(seed/'targets.json')==SEED_GRID
    assert f['frameGridSha256']==sha(ext/'targets.json')==GRID
    before,after=(load(d,'targets.json') for d in (seed,ext))
    assert {k:v for k,v in before.items() if k!='poses'}=={k:v for k,v in after.items() if k!='poses'}
    assert before['poses'][-1]=={**after['poses'][0],'index':2}
    assert after['axial']==after['neck']==0 and [x['elev'] for x in after['poses']]==ANGLES
    assert all(x['index']==i and x['plane']==0 and x['backend']=='validated-field' for i,x in enumerate(after['poses']))
    head=p['rows'][-1]
    assert head['elev']==15.25 and head['index']==2 and head['file']=='accepted-001-index-002.npz'
    assert head['sha256']==f['seedSha256']==SEED_SHA
    resumed=f['resumedFrom1550']
    assert resumed['runId']==PREVIOUS_RUN and resumed['fullAuditRunId']==PREVIOUS_AUDIT_RUN
    assert resumed['lastAcceptedIndex']==2 and resumed['sourceSnapshotSha256']==PREVIOUS_SHA
    pairs=chain(f['rows'],f['rejected'])
    assert [x['sha256'] for x in f['rows']]==list(expected_hashes)
    rows=[previous[-1]]+[(ext,r) for r in f['rows']]
    for root,row in rows:
        file=root/row['file']
        assert file.parent==root and file.suffix=='.npz' and row['passed'] is True
        assert sha(file)==row['sha256']
    return rows,pairs

def selftest():
    def row(i,j,p=True):
        return dict(fromIndex=i,index=j,elev=ANGLES[j],passed=p)
    x=[row(2,4)]
    y=[row(2,3),row(3,4)]
    z=[row(2,4,False)]
    assert chain(x,[]) == [(2,4)]
    assert chain(y,z) == [(2,3),(3,4)]
    for a,b in (([],[]),(y,[]),(y[::-1],z),(x,z),([row(0,1)],[]),([row(0,4)],[]),(z,[]),(y,x)):
        try:
            chain(a,b)
        except AssertionError:
            continue
        raise RuntimeError('accepted an invalid bounded chain')
    print('V077_TRAP1575_CHAIN_SELFTEST 2 valid and 8 invalid chains')

if __name__=='__main__':
    selftest()
