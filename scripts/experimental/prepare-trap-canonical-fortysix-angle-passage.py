"""Prepare the verified native short trajectory, without editing the site."""
import hashlib,json
from pathlib import Path
import numpy as np
from material_pose import material_to_world,rigid
r=Path('test-results')
read=lambda p:json.loads(p.read_text())
poses=read(r/'volume/high-angle-rig.json')
rows=read(r/'volume/high-angle-volume-predictor.json')
with np.load(r/'pilot/reference/cage.npz',allow_pickle=False) as cage:
    center=cage['centerWorld']; scale=float(cage['worldUnitsPerMm'])
    faces=cage['sourceFaces']
assert scale==.00555 and len(faces)==46402
seed=r/'seed'
sr=read(seed/'report.json')
ss=sr['rows'][-1]
assert ss['passed'] is True and ss['elev']==15.75 and sr['boundedStageCompleted'] is True
assert ss['sha256']=='89604f5144e5d609a89fc07f43f3fb8691089059f027462fac0045f933bfe58c'
rv=read(r/'return/volume-16-return.json')
assert rv['midDeg']==15.875 and rv['midpointOutsideVolume']==0
assert [s['indices'] for s in rv['segments']]==[[6,5],[5,4]]
assert all(s['volume']['allElementsWithinGuard'] and s['distinct']['allNonadjacentPairsSeparatedByScreen'] and
           s['shared']['allSharedPairsSeparatedBeyondSharedFeature'] and
           len(s['bones'])==2 and all(b['allTriangleDepthIntervalsWithinGuard'] for b in s['bones'].values())
           for s in rv['segments'])
rec,=[x for x in rows if x['angle']==16 and x['mode']=='corrected-0.25']
root=r/'return'
def frame(path,folder,sha):
    assert path.parent==folder and hashlib.sha256(path.read_bytes()).hexdigest()==sha
    with np.load(path,allow_pickle=False) as d:
        assert np.array_equal(faces,d['faces'])
        z=d['nodes'][:23187].astype('f4').astype(float)
        assert z.shape==(23187,3) and np.isfinite(z).all()
        return z
lo=frame(seed/ss['file'],seed,ss['sha256'])
mid=frame(root/'volume-15875-return.npz',root,rv['midpointSha256'])
hi=frame(r/'volume'/rec['file'],r/'volume',rec['sha256'])
grid=read(seed/'targets.json')['poses']
a,b,c=(next(x for x in grid if x['elev']==angle) for angle in (15.75,15.875,16))
assert a['a']==b['a']==c['a']==poses[1]['a']
f=faces.ravel().tolist()
poses_by_elev={x['elev']:x for x in grid}
def archive(deg,directory):
    folder=r/directory
    doc=read(folder/'report.json')
    [record]=[x for x in doc['rows'] if x['elev']==deg and x['passed'] is True]
    assert doc['lastAcceptedDeg']==deg and doc['boundedStageCompleted']
    return frame(folder/record['file'],folder,record['sha256'])
folder=r/'fifteen'
[sp]=[f for f in folder.rglob('*.npz') if hashlib.sha256(f.read_bytes()).hexdigest()=='5b84d7e7f84a7b6e205fb05c936ee48b0075653aab04a8785b465a379cae1040']
starting_pose=next(p for p in read(r/'quarter/targets.json')['poses'] if p['elev']==15)
assert starting_pose['a']==a['a']
lo15=frame(sp,sp.parent,'5b84d7e7f84a7b6e205fb05c936ee48b0075653aab04a8785b465a379cae1040')
keys={15.:lo15,15.25:archive(15.25,'quarter'),15.5:archive(15.5,'half'),15.75:lo,16.:hi}
def ret(theta,folder,tag,indices,expected,report_tag=None):
    folder=r/folder
    j=read(folder/f'volume-{report_tag or tag}-return.json')
    assert j['midDeg']==theta and j['midpointOutsideVolume']==0
    assert j['midpointSha256']==expected
    assert [q['indices'] for q in j['segments']]==indices
    assert all(q['volume']['allElementsWithinGuard'] and q['distinct']['allNonadjacentPairsSeparatedByScreen']
        and q['shared']['allSharedPairsSeparatedBeyondSharedFeature'] and len(q['bones'])==2
        and all(b['allTriangleDepthIntervalsWithinGuard'] for b in q['bones'].values()) for q in j['segments'])
    return frame(folder/f'volume-{tag}-return.npz',folder,j['midpointSha256'])
reverse=dict(keys)
reverse.update({15.875:mid,
  15.625:ret(15.625,'middle','15625',[[4,3],[3,2]],'0e5b84d9a84f5c5c9d9ba2018b574e1f41f2fca58c4343dffe252d6e5ee6d7bb'),
  15.375:ret(15.375,'middle','15375',[[2,1],[1,0]],'ebf34dbf02098d449b428d746b53e4355d1a434719cb7271db0828dd4b44eb4f'),
  15.125:ret(15.125,'return15','15125',[[2,1],[1,0]],'70289cebb85568fafd5758f01384fe1c70e67bea461a32775d4e96db2224974d',report_tag='15')})

assert sorted(reverse)==[15+i/8 for i in range(9)]
from volumetric_reference import Solid
from linear_volume_band import certify
wide=r/'outbound/bridge-16-30-outbound.npz'
assert hashlib.sha256(wide.read_bytes()).hexdigest()=='db0984808a47fe7cf5551ebb9c651a3b826bdf127eefb8bd5ebe722505bf6e36'
widegrid=r/'rig-bound/targets.json'
assert hashlib.sha256(widegrid.read_bytes()).hexdigest()=='a4734308b2cf732aa4f720789166e7b16f54984badc620bcb4a34444368608bd'
wideposes=read(widegrid)['poses']
assert all(z['a']==a['a'] for z in wideposes)
assert [p['elev'] for p in wideposes]==[16+i/2 for i in range(29)]
with np.load(r/'pilot/reference/cage.npz',allow_pickle=False) as cage:
    cage_solid=Solid(cage['nodes'],cage['tets'],np.flatnonzero(cage['classes']>=0),cage['weights'])
wideProof=read(r/'outbound'/'return-report.json')
assert wideProof['frameGridSha256']==hashlib.sha256(widegrid.read_bytes()).hexdigest()
assert wideProof['outboundIntegratedSha256']==hashlib.sha256(wide.read_bytes()).hexdigest()
assert wideProof['inheritedOutboundIntervals']==26 and wideProof['repairedOutboundIntervals']==2
with np.load(wide,allow_pickle=False) as data:
    assert np.array_equal(data['angles'],[z['elev'] for z in wideposes]) and np.array_equal(data['faces'],faces)
    Y=data['nodes'].astype('f4').astype(float)
    assert np.array_equal(Y[0,:23187],reverse[16.])
    for l,r1 in zip(Y[:-1],Y[1:]):
        assert certify(cage_solid.edges(l)@cage_solid.inverse,cage_solid.edges(r1)@cage_solid.inverse)['allElementsWithinGuard']
    reverse.update({float(q['elev']):y[:23187] for q,y in zip(wideposes[1:],Y[1:])})
lower=r/'lower'
lower_report=read(lower/'lower-sweep.json')
packed_lower=lower/'14_5-to-15-certified.npz'
assert lower_report['allAssignedIntervalsPassed'] and lower_report['degrees']==[14.5,14.75,15]
assert hashlib.sha256(packed_lower.read_bytes()).hexdigest()==lower_report['bundleSha256']=='fc3499c14d879dac681f4c2337b6fe848931a372917811304059dcd4b638c85b'
lowergrid=r/'lower-rig/targets.json'
assert hashlib.sha256(lowergrid.read_bytes()).hexdigest()==lower_report['gridSha256']
assert all(q['a']==a['a'] for q in read(lowergrid)['poses'][6:9])
with np.load(packed_lower,allow_pickle=False) as data:
    assert np.array_equal(data['angles'],lower_report['degrees']) and np.array_equal(data['faces'],faces)
    Z=data['nodes'][:,:23187].astype('f4').astype(float)
    assert np.array_equal(Z[-1],reverse[15.])
    reverse.update({14.5:Z[0],14.75:Z[1]})
earlier=r/'earlier'
earlier_report=read(earlier/'earlier-sweep.json')
arc=earlier/'13-to-14_5-certified.npz'
assert earlier_report['allAssignedIntervalsPassed'] and earlier_report['degrees']==[13,13.5,14,14.5]
assert hashlib.sha256(arc.read_bytes()).hexdigest()==earlier_report['bundleSha256']=='45bea810b2bc678e7757d0ff615ec8e3290cb625efc8eb46e05bf6f29ef30ebf'
assert earlier_report['gridSha256']==lower_report['gridSha256']
assert all(q['a']==a['a'] for q in read(lowergrid)['poses'][:7])
with np.load(arc,allow_pickle=False) as data:
    assert np.array_equal(data['angles'],earlier_report['degrees']) and np.array_equal(data['faces'],faces)
    W=data['nodes'][:,:23187].astype('f4').astype(float)
    assert np.array_equal(W[-1],reverse[14.5])
    reverse.update({13.:W[0],13.5:W[1],14.:W[2]})
for folder,file,angles in [
 ('base12','12_25-to-13-certified.npz',[12.25,12.5,13]),
 ('short12','12-to-12_25-certified.npz',[12,12.125,12.25]),
 ('mount10','10_5-to-12-certified.npz',[10.5+i/4 for i in range(7)])]:
    doc=read(r/folder/f'{folder}-sweep.json')
    gridfile=r/f'{folder}-rig'/'targets.json'
    fp=r/folder/file
    assert doc['allAssignedIntervalsPassed'] and doc['degrees']==angles
    assert hashlib.sha256(fp.read_bytes()).hexdigest()==doc['bundleSha256']
    assert hashlib.sha256(gridfile.read_bytes()).hexdigest()==doc['gridSha256']
    form={q['elev']:q for q in read(gridfile)['poses']}
    assert all(form[x]['a']==a['a'] for x in angles)
    with np.load(fp,allow_pickle=False) as d:
        assert np.array_equal(d['faces'],faces) and np.array_equal(d['angles'],angles)
        x=d['nodes'][:,:23187].astype('f4').astype(float)
        assert np.array_equal(x[-1],reverse[angles[-1]])
        reverse.update(dict(zip(angles[:-1],x[:-1])))
for folder,file,rig,angles,digest in [["mount10-join","10-to-10_5-certified.npz","mount10-rig",[10,10.25,10.5],"b04460c5f3c4d04947c901f2fbb0cbc112935ceccf224e987ad6229e33a3190a"],["mount9-join","9-to-10-certified.npz","mount9-rig",[9,9.1875,9.375,9.5625,9.75,9.875,10],"c427ee70b9c3fa0b4d68ea32f6e6a43c258b35ed19dceb1126e1b2c653a79682"]]:
    doc=read(r/folder/f'{folder}.json')
    arc=r/folder/file
    grid=r/rig/'targets.json'
    assert doc['allAssignedIntervalsPassed'] and doc['degrees']==angles
    assert hashlib.sha256(arc.read_bytes()).hexdigest()==digest==doc['bundleSha256']
    assert hashlib.sha256(grid.read_bytes()).hexdigest()==doc['gridSha256']
    poses={q['elev']:q for q in read(grid)['poses']}
    assert all(poses[x]['a']==a['a'] for x in angles)
    with np.load(arc,allow_pickle=False) as z:
        assert np.array_equal(z['angles'],angles) and np.array_equal(z['faces'],faces)
        pts=z['nodes'][:,:23187].astype('f4').astype(float)
        assert np.array_equal(pts[-1],reverse[angles[-1]])
        reverse.update(dict(zip(angles[:-1],pts[:-1])))
zero=r/'neutral'/'neutral-sweep'
zgrid=r/'neutral'/'neutral-rig'/'complete-targets.json'
zdata=zero/'0-to-9-certified.npz'
zreport=read(zero/'neutral-sweep.json')
assert zreport['allAssignedIntervalsPassed'] and zreport['degrees']==[0,0.375,0.75,1.125,1.5,1.875,2.25,2.625,3,3.375,3.75,4.125,4.5,4.875,5.25,5.625,6,6.375,6.75,7.125,7.5,7.875,8.0625,8.15625,8.25,8.625,9]
assert hashlib.sha256(zgrid.read_bytes()).hexdigest()==zreport['gridSha256']=='2de6350c189182a1c45cfad2b24f6f1efb243be16b8e6cde39e6cfd5fb46a6e2'
assert hashlib.sha256(zdata.read_bytes()).hexdigest()==zreport['bundleSha256']=='723d5a7ef0557e9a622df624420eb08feb0cb542e52f76561ecd47851c6c2171'
assert all(p['a']==a['a'] for p in read(zgrid)['poses'])
with np.load(zdata,allow_pickle=False) as z:
    assert np.array_equal(z['angles'],zreport['degrees']) and np.array_equal(z['faces'],faces)
    P=z['nodes'][:,:23187].astype('f4').astype(float)
    assert np.array_equal(P[-1],reverse[9.])
    reverse.update(dict(zip(zreport['degrees'][:-1],P[:-1])))
# Each exact outward asset is paired with its previously audited intervals.
fullrig=r/'wide-full-rig'/'targets.json'
assert hashlib.sha256(fullrig.read_bytes()).hexdigest()=='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
rigs={q['elev']:q for q in read(fullrig)['poses']}
for folder,file,lo,hi,digest in [
    ('overlay41','30-41-outbound-overlay.npz',30,41,'992d4a162106e4c07515609829549644b4d72a26da603a57ecc221e70440905f'),
    ('patch45','41-45-outbound-patched.npz',41,45,'7b32ffb377748030e434f535647bebdc64543ea0849e8fbd39f568fe77d2a940'),
    ('patch46','45-46-outbound-patched.npz',45,46,'323006b6cb0d6062099bb6d59ca7466f71915a441f635116f93f3df9c7530023'),
]:
    file,=(r/folder).rglob(file)
    angles=[lo+i/2 for i in range(1+2*(hi-lo))]
    assert hashlib.sha256(file.read_bytes()).hexdigest()==digest
    assert all(rigs[k]['a']==a['a'] for k in angles)
    with np.load(file,allow_pickle=False) as data:
        assert np.array_equal(data['angles'],angles) and np.array_equal(data['faces'],faces)
        Z=data['nodes'].astype('f4').astype(float)
        assert np.array_equal(Z[0,:23187],reverse[lo])
        for x,y in zip(Z[:-1],Z[1:]):
            assert certify(cage_solid.edges(x)@cage_solid.inverse,cage_solid.edges(y)@cage_solid.inverse)['allElementsWithinGuard']
        reverse.update({q:v[:23187] for q,v in zip(angles[1:],Z[1:])})
degrees=sorted(reverse)
R,t=rigid(a['a'])
bundle=dict(angles=degrees,frames=[reverse[x].ravel().tolist() for x in degrees],
            faces=f, matrix=R.tolist(),offset=t.tolist(),center=center.tolist(),scale=scale)
(r/'canonical-material.json').write_text(json.dumps(bundle,separators=(',',':')))
# Non-knot samples are computed independently in Python from archived
# Float32 knots; these references are never passed to the renderer.
checks=[]
grid_sample=[0,8.875,16.125,20.125,29.875,30,30.125,31,33.5,36,40.875,41,41.125,44.5,45,45.5,45.875,46]
for x in grid_sample:
    if x in reverse:z=reverse[x]
    else:
        k=np.searchsorted(degrees,x)
        lo,hi=degrees[k-1],degrees[k]
        alpha=(x-lo)/(hi-lo)
        assert 0<alpha<1
        z=reverse[lo]+alpha*(reverse[hi]-reverse[lo])
    arr=material_to_world(z,a,center,scale)
    checks.append(dict(angle=x,points=arr[[0,1,2659,2670,11345,23186]].tolist()))
(r/'canonical-reference.json').write_text(json.dumps(checks))
