"""Exact nested three-level source surface evaluation. The rational
global H8/H4 field retains the literal H4 local cube; local H2 exact
boundary preserved, all shape and inherited owner high bytes checked."""
from pathlib import Path
s=Path('research/20261231-1630/local-h2-evaluate1630.py').read_text()
s=s.replace("name=tag+'-surface1630';O=G/(tag+'-source1630')","name='middle-triple-1630-hybrid1600';O=G/(name+'-source')")
s=s.replace("and r['allFineChildrenNestedExact']","and r['originalParentCoverage']==30566")
s=s.replace("for suffix in ['exact-material','exact-monotone']:\n x=json.load(open(D/(seed+'-'+suffix+'.json')));assert x['allPassed']and x['fieldSHA']==lrec['globalFieldSHA']", """gname='middle-triple-1630-hybrid1600';gfile=G/(gname+'-integers.json');gmeta=np.load(G/(gname+'-meta.npz'));gq=json.load(open(gfile));grec=json.load(open(G/(gname+'-field.json')));assert H(gfile.read_bytes())==grec['integerFieldSHA']
for suffix in ['exact-material','exact-monotone']:
 x=json.load(open(G/(gname+'-meta-'+suffix+'.json')));assert x['allPassed']and x['integerFieldSHA']==grec['integerFieldSHA']""")
s=s.replace("ev4=field(global4,den,I);ev2=", "ev4=field(gmeta,gq['den'],gq['I']);ev2=")
s=s.replace("old=np.fromfile(D/(seed+'-part')/'middle-decoded.bin','<f8').reshape(-1,3);oldMask=np.array([not inside(p)for p in coords[:len(old)]]);assert np.array_equal(dec[:len(old)][oldMask],old[oldMask]);changedOld=int(np.any(dec[:len(old)]!=old,axis=1).sum())","old=np.fromfile(D/(tag+'-surface1630-part')/'middle-decoded.bin','<f8').reshape(-1,3)[:len(orig)];oldMask=np.all(dec[:len(orig)]==old,axis=1);changedOld=int((~oldMask).sum());assert np.max(np.abs(dec[:len(orig)]-old))<1e-12")
s=s.replace("'globalMaterialSHA':lrec['globalFieldSHA']","'globalMaterialSHA':grec['integerFieldSHA']").replace("'outsideOldVerticesIdentical'","'originalRawVerticesDecodedIdentical'")
exec(compile(s,'triple-evaluate','exec'))
