"""Actual paired symmetric-depth fields: exact same source/rig, both
mode-specific fields and all 17 muscles, no release/medical claim."""
from pathlib import Path
import sys
mode=sys.argv[1];assert mode in ['fixed','slide']
s=Path('research/20261231-1300/prepare-actual-samebody1300.py').read_text().replace("D=Path('research/20261231-1300');P=O/'actual-samebody'","D=Path('research/20261231-1330');P=O/('actual-symdepth-'+mode)").replace("(D if kind=='serratus'else Path('research/20261231-1230'))","D")
s=s.replace("rows=[row('commoncoarsecover-'+m+'-h12-p000-w5',L,m,'lat')for m in ['fixed','slide']];serr=row('serratus-canonical-chart-h12',O,'serratus','serratus')","rows=[row('symdepth-native-serratus-'+mode+'-h12-lat',L,mode,'lat')];serr=row('symdepth-native-serratus-'+mode+'-h12-serratus',O,'serratus','serratus')").replace("'modes':['fixed','slide']","'modes':[mode]")
exec(compile(s,'symdepth-actual-payload','exec'))
