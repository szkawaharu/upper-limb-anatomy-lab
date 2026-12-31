"""Independent exact rational source-separated triangle-pair audit for
rhomboid-major candidate against final adaptive middle and upper,
self, and 14 untouched stock muscles. All raw major source parents
identical across candidates. Stock lifted raw guide is diagnostic,
not published coarse geometry or a valid material candidate."""
from pathlib import Path
import json,os,sys,hashlib,numpy as np
D=Path('../grid1400');R=Path('/tmp/stock-component1000');tag=sys.argv[1];O=D/(tag+'-parts');O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
A=D/'middle-last-local-h2-1600-combined-adaptive1630-part';U=D/'trap-intermediate-105-1500-rayfit1530-part';T=D/'trap';M=D/(tag+'-part')
a=json.load(open(A/'receipt.json'));u=json.load(open(U/'receipt.json'));assert a['edgeViolations']==a['areaViolations']==u['edgeViolations']==u['areaViolations']==0
def link(src,dst):
 if dst.exists():assert src.stat().st_ino==dst.stat().st_ino
 else:os.link(src,dst)
for n in ['decoded','faces','parents','source-original','source-faces']:link(A/f'middle-{n}.bin',O/f'v59TrapMiddle-{n}.bin')
for n in ['decoded','faces','parents']:link(U/f'trap-{n}.bin',O/f'v59TrapUpper-{n}.bin')
link(T/'trap-rest-mm.f64',O/'v59TrapUpper-source-original.bin');link(T/'trap-faces.u32',O/'v59TrapUpper-source-faces.bin')
a.update(id='v59TrapMiddle',sourceUnits='atlas',sourceWorldOrMmSHA=a['sourceAtlasSHA']);u.update(id='v59TrapUpper',sourceUnits='mm',sourceWorldOrMmSHA=u['sourceSHA'],sourceFacesSHA=json.load(open(T/'trap-compare-manifest.json'))['facesSHA'])
k='v58RhomboidMajor'
if tag=='major-raw-guide-1700':
 P=D/'neighbor-raw1430';sr=json.load(open(R/'receipt.json'));r=next(x for x in sr['source']if x['id']==k);pose=next(x for x in sr['poses']if x['angle']==105);X=np.fromfile(P/f'{k}-rawAtlas.bin','<f8').reshape(-1,3);F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);cur=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3);parent=np.fromfile(P/f'{k}-parent.bin','<u4');assert len(parent)==len(X)
 c=np.fromfile(R/'reference'/r['files']['rest']['name'],'<f4').reshape(-1,3).astype(float);q=np.fromfile(R/pose['files'][k]['name'],'<f4').reshape(-1,3).astype(float);Y=cur+q[parent]-c[parent];pa=np.arange(len(F),dtype='<u4')
 for n,v in [('decoded',Y),('faces',F),('parents',pa),('source-original',X),('source-faces',F)]:v.tofile(O/f'{k}-{n}.bin')
 m=dict(id=k,sourceUnits='atlas',sourceWorldOrMmSHA=H(X.tobytes()),sourceFacesSHA=H(F.tobytes()),decodedSHA=H(Y.tobytes()),facesSHA=H(F.tobytes()),parentSHA=H(pa.tobytes()),rawGuideNotMaterial=True)
else:
 m=json.load(open(M/'receipt.json'));assert m['edgeViolations']==m['areaViolations']==0 and m['ownerFloat32Exact']
 for n in ['decoded','faces','parents','source-original','source-faces']:link(M/f'major-{n}.bin',O/f'{k}-{n}.bin')
 m.update(id=k,sourceUnits='atlas',sourceWorldOrMmSHA=m['sourceAtlasSHA'])
(O/'receipt.json').write_text(json.dumps(dict(angle=105,rows=[m,a,u],allShapeAndOwnersPassed=tag!='major-raw-guide-1700',diagnosticRawGuide=tag=='major-raw-guide-1700',releaseReady=False),indent=2))
s=Path('research/20261231-1430/contact-common-subset1430.py').read_text().replace("assert meta['allShapeAndOwnersPassed']","assert meta['allShapeAndOwnersPassed'] or meta.get('diagnosticRawGuide')")
i=s.index("if __name__=='__main__':");s=s[:i]+"""
if __name__=='__main__':
 jobs=[('v58RhomboidMajor',k)for k in allIds];assert len(jobs)==17
 with ProcessPoolExecutor(max_workers=4)as pool:rows=list(pool.map(run,jobs))
 (O/'major-contact-receipt1700.json').write_text(json.dumps({'scope':'Exact same raw source parent comparisons; raw guide is diagnostic','angle':105,'rows':rows,'new':sum(x['newSourceSeparatedParentPairs']for x in rows),'unresolved':sum(x['unresolved']for x in rows),'releaseReady':False},indent=2))
"""
exec(compile(s,'major-contact','exec'))
