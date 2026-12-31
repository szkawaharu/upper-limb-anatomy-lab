"""Re-use identical 30-degree common chart for upper trap, levator and
rhomboid minor; leave major stock. No new field, attachment, or repeated
unchanged pair audits. Independently test 3 newly mixed source pairs."""
from pathlib import Path
s=Path('research/20261231-1430/contact-common-subset1430.py').read_text()
s=s.replace("ids=[x['id']for x in meta['rows']]","ids=[x['id']for x in meta['rows']if x['id']!='v58RhomboidMajor']")
s=s.replace("out=O/f'{k}--{l}-pairs.u32'","out=O/f'three-{k}--{l}-pairs.u32'").replace("O/f'{k}--{l}-ledger.json.gz'","O/f'three-{k}--{l}-ledger.json.gz'")
i=s.index("if __name__=='__main__':")
s=s[:i]+"""
if __name__=='__main__':
 prior=json.load(open(O/'contact-receipt1430.json'))
 rows=[x for x in prior['rows']if x['A']!='v58RhomboidMajor'and x['B']!='v58RhomboidMajor']
 with ProcessPoolExecutor(max_workers=3)as pool:rows+=list(pool.map(run,[(k,'v58RhomboidMajor')for k in ids]))
 assert len(rows)==48
 (O/'three-contact-receipt1430.json').write_text(json.dumps({'scope':__doc__,'angle':meta['angle'],'nativeIds':ids,'rows':rows,'internalNew':sum(x['newSourceSeparatedParentPairs']for x in rows if x['bothCommon']),'externalNew':sum(x['newSourceSeparatedParentPairs']for x in rows if not x['bothCommon']),'unresolved':sum(x['unresolved']for x in rows),'releaseReady':False},indent=2))
"""
exec(compile(s,'three-actual-screen','exec'))
