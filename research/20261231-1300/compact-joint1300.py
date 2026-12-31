"""Exact compact coefficient recovery of paired separate-chart trials;
reuse source-bound reconstruction without storing duplicate atlas mesh."""
from pathlib import Path
import sys
kind=sys.argv.pop(2)
if kind=='lat':
 s=Path('research/20261231-1200/compact-common1200.py').read_text().replace("research/20261231-1200","research/20261231-1300").replace("common-recovery1200","joint-lat-recovery1300")
else:
 assert kind in ['fixed','slide']
 s=Path('research/20261231-1300/compact-serratus1300.py').read_text().replace("label='serratus-canonical-chart-h12'","label='joint-native-serratus-"+kind+"-h12-serratus'").replace("serratus-field-recovery1300","joint-serratus-"+kind+"-recovery1300")
exec(compile(s,'joint-field-compact-recovery','exec'))
