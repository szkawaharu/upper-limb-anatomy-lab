"""Two actual sampled rigs (135,171) have exactly identical clavicle and
trunk owner transforms; only the humerus differs. Reuse upper trapezius
chart at 171 as distinct measured-pose hypothesis, independently audit
all82 bones and all16 other muscles. No interpolation or release."""
from pathlib import Path
import json,gzip,sys
D=Path('../grid1400');r=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));g={x['angle']:x['meta']['bones']for x in r['poses']};a,b=g[135],g[171];assert a['clavicle']==b['clavicle'];kind=sys.argv.pop(1)
q={'scope':__doc__,'rig135':a,'rig171':b,'clavicleExact':True,'scapulaExact':a['scapula']==b['scapula'],'humerusExact':a['humerus']==b['humerus'],'releaseReady':False};(D/'trap-171-rig-reuse1400.json').write_text(json.dumps(q,indent=2))
if kind=='bone':
 s=Path('research/20261231-1400/trap-bone-audit1400.py').read_text().replace("if x['angle']==135)['clavicle']","if x['angle']==171)['clavicle']").replace("if x['angle']==135)","if x['angle']==171)").replace("'angle':135","'angle':171").replace("trap-bone-audit1400.json","trap-bone-audit-171-1400.json")
 exec(compile(s,'trap-bone-a171','exec'))
else:
 s=Path('research/20261231-1400/trap-exact-contact1400.py').read_text().replace("if x['angle']==135)","if x['angle']==171)").replace("label=sys.argv[1]","originalLabel=sys.argv[1];label='a171-'+originalLabel").replace("if label=='old-cut':","if originalLabel=='old-cut':").replace("D/(label+'-part')","D/(originalLabel+'-part')")
 exec(compile(s,'trap-contact-a171','exec'))
