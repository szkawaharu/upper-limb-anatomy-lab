"""Exact source-separated raw lift of untouched stock posterior
deltoid (diagnostic reference, not actual coarse rendering), compared
with identical raw source parent identity in candidate charts."""
from pathlib import Path
import sys
s=Path('research/20261231-1700/major-contact1700.py').read_text().replace("middle-last-local-h2-1600-combined-adaptive1630-part","middle-high-a135-h4-1830-nestedguard-localbone1830-dense2-part").replace("trap-intermediate-105-1500-rayfit1530-part","upper135-local-h6-transfer1800-part").replace("v58RhomboidMajor","v60DeltPost").replace("major-raw-guide-1700","deltpost-raw-guide-1900").replace("P=D/'neighbor-raw1430'","P=Path('../grid1500/deltoid-raw')").replace("if x['angle']==105","if x['angle']==135").replace("angle=105","angle=135").replace("'angle':105","'angle':135").replace('major-contact-receipt1700.json','deltpost-guide-contact1900.json')
exec(compile(s,'posterior-guide-contact','exec'))
