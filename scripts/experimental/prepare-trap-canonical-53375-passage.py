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
# Above 45 use the early-relief trajectory from the exact shared anchor,
# never splice at 46 where the alternative trajectories are different.
rig=r/'relief-rig'/'targets.json'
assert hashlib.sha256(rig.read_bytes()).hexdigest()=='6d989c46e2e6ecf53d5472fa8c6e00971801d595bd329972e8abf1f927017f61'
relief_rigs={q['elev']:q for q in read(rig)['poses']}
common=[q for q in relief_rigs if 45<=q<=50.5 and q in rigs]
assert len(common)==12 and all({k:v for k,v in relief_rigs[q].items() if k!='index'}==
    {k:v for k,v in rigs[q].items() if k!='index'} for q in common)
data1=r/'relief485'/'45-50-shoulder-relief-path.npz'
data2=r/'relief505'/'45-51-quantized-relief-path.npz'
proof1=read(r/'proof485'/'swept-45-to-485-early-relief.json')
proof2=read(r/'proof505'/'swept-485-to-505-quantized-relief.json')
assert all(proof['allAssignedIntervalsPassed'] and proof['direction']=='outbound' and len(proof['rows'])==7
           for proof in [proof1,proof2])
assert hashlib.sha256(data1.read_bytes()).hexdigest()==proof1['shapesSha256']=='41da07ead41e19be9ea805558d313d14ab93f2dae4a1eaeb3a2ab8fc3a2fe2a3'
assert hashlib.sha256(data2.read_bytes()).hexdigest()==proof2['shapesSha256']=='62549418835a2f26129ebe31ecc5e35e452a5ef14e223fa748ab421d8ea469e2'
with np.load(data1,allow_pickle=False) as early,np.load(data2,allow_pickle=False) as joined:
    angles=joined['angles'].tolist()
    assert angles==[45,45.5,46,46.5,47,47.5,48,48.5,49,49.25,49.5,49.75,50,50.25,50.5]
    assert all(relief_rigs[k]['a']==a['a'] for k in angles)
    assert np.array_equal(early['angles'],angles[:8])
    assert np.array_equal(joined['faces'],faces) and np.array_equal(early['faces'],faces)
    assert np.array_equal(early['nodes'],joined['nodes'][:8])
    Z=joined['nodes'].astype('f4').astype(float)
    assert np.array_equal(Z[0,:23187],reverse[45])
    for x,y in zip(Z[:-1],Z[1:]):
        assert certify(cage_solid.edges(x)@cage_solid.inverse,cage_solid.edges(y)@cage_solid.inverse)['allElementsWithinGuard']
    reverse.update({q:v[:23187] for q,v in zip(angles[1:],Z[1:])})
# Append the compact, previously matched 52.75-degree branch.
pack=r/'ring-pack'
meta=read(pack/'manifest.json')
raw=(pack/'positions.f32le').read_bytes()
idx=(pack/'faces.u16le').read_bytes()
assert hashlib.sha256(raw).hexdigest()==meta['dataSha256']
assert hashlib.sha256(idx).hexdigest()==meta['indexSha256']
assert meta['releaseEligible'] is False and meta['vertices']==23187
assert meta['provenance'][-1]=='cf244630434876cf4d3190cc0416d677d3c2fc2928f01b8f3294424259c6885d'
assert np.array_equal(np.frombuffer(idx,dtype='<u2'),faces.ravel())
coords=np.frombuffer(raw,dtype='<f4').reshape(len(meta['angles']),23187,3)
for angle,frame,h in zip(meta['angles'],coords,meta['knotHashes']):
    assert hashlib.sha256(frame.tobytes()).hexdigest()==h
    assert relief_rigs[angle]['a']==a['a']
    if angle<=50.5: assert np.array_equal(frame,reverse[angle])
    else: reverse[angle]=frame.astype(float)
s1=read(r/'new-seam'/'swept-5275-to-52875.json')
s2=read(r/'new-bone-proof'/'swept-52875-to-53125.json')
ext=r/'new-batch'/'batch-volume-and-surface-only.npz'
earlier=r/'new-anchor'/'52.875-continue-unverified.npz'
assert s1['allAssignedIntervalsPassed'] and s2['allAssignedIntervalsPassed']
assert s1['startShapeArchiveSha256']==meta['provenance'][-1]
assert s1['endpointArchiveSha256']==s2['startShapeArchiveSha256']==hashlib.sha256(earlier.read_bytes()).hexdigest()
assert s2['batchArchiveSha256']==hashlib.sha256(ext.read_bytes()).hexdigest()
assert s1['frameGridSha256']==s2['frameGridSha256']==hashlib.sha256(rig.read_bytes()).hexdigest()
assert [row['angles'] for row in s1['rows']]==[[52.75,52.875],[52.875,52.75]]
assert [row['angles'] for row in s2['rows']]==[[52.875,53],[53,53.125],[53.125,53],[53,52.875]]
with np.load(earlier,allow_pickle=False) as anchor,np.load(ext,allow_pickle=False) as z:
    forward=[52.875,53,53.125]
    assert z['angles'].tolist()==forward and np.array_equal(z['nodes'][0],anchor['nodes'])
    assert np.array_equal(z['faces'],faces) and np.array_equal(anchor['faces'],faces)
    assert all(relief_rigs[k]['a']==a['a'] for k in forward)
    reverse.update({q:v[:23187].astype(float) for q,v in zip(forward,z['nodes'])})
# Verify both adjacent seams before appending the finer calibrated knots.
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
anchor53=r/'lattice'/'53.25-volume-surface-only.npz'
old_sweep=read(r/'lattice-proof'/'swept-53125-to-5325.json')
fine_path=r/'fine'/'fine-batch'/'batch-volume-and-surface-only.npz'
fine_grid=r/'fine'/'fine-rig'/'targets.json'
fine_sweep=read(r/'fine-proof'/'swept-5325-to-53375.json')
assert old_sweep['allAssignedIntervalsPassed'] and fine_sweep['allAssignedIntervalsPassed']
assert old_sweep['startShapeArchiveSha256']==sha(ext)
assert old_sweep['endpointArchiveSha256']==fine_sweep['startShapeArchiveSha256']==sha(anchor53)
assert fine_sweep['endpointArchiveSha256']==sha(fine_path)
assert fine_sweep['frameGridSha256']==sha(fine_grid)=='53a7330c3614b87c85e20beb6b3314a04ed26783a5f8c0972e65908e39e7e05d'
local=[53.25,53.3125,53.375]
assert [x['angles'] for x in fine_sweep['rows']]==[[local[i],local[j]] for i,j in [(0,1),(1,2),(2,1),(1,0)]]
fine_pose={p['elev']:p for p in read(fine_grid)['poses']}
assert all(fine_pose[k]['a']==a['a'] for k in local)
with np.load(anchor53,allow_pickle=False) as q,np.load(fine_path,allow_pickle=False) as z:
    assert z['angles'].tolist()==local and np.array_equal(z['nodes'][0],q['nodes'])
    assert np.array_equal(z['faces'],faces) and np.array_equal(q['faces'],faces)
    reverse.update({k:v[:23187].astype(float) for k,v in zip(local,z['nodes'])})
degrees=sorted(reverse)
R,t=rigid(a['a'])
raw=np.ascontiguousarray([reverse[x] for x in degrees],dtype='<f4').tobytes()
indices=np.ascontiguousarray(faces,dtype='<u2').tobytes()
bundle=dict(angles=degrees,vertices=23187,matrix=R.tolist(),offset=t.tolist(),
            center=center.tolist(),scale=scale,dataSha256=hashlib.sha256(raw).hexdigest(),
            indexSha256=hashlib.sha256(indices).hexdigest())
(r/'canonical-material.json').write_text(json.dumps(bundle,separators=(',',':')))
(r/'canonical-material.f32le').write_bytes(raw)
(r/'canonical-indices.u16le').write_bytes(indices)
# Non-knot samples are computed independently in Python from archived
# Float32 knots; these references are never passed to the renderer.
checks=[]
grid_sample=[52.625,52.75,52.875,53,53.125,53.1875,53.25,53.28125,53.3125,53.34375,53.375]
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
