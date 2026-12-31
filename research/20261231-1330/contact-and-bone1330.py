"""Same unchanged independent exact contact and full bone point gates
applied to the new symmetric-depth research fields, not a relaxation."""
from pathlib import Path
import sys
m,kind=sys.argv[1:3];sys.argv=[sys.argv[0],m]
f={'mixed':'joint-serratus-contact1300.py','stock':'joint-lat-stock1300.py','bone':'joint-bone1300.py'}[kind]
s=Path('research/20261231-1300/'+f).read_text().replace('joint-native-serratus','symdepth-native-serratus').replace('joint-lat-stock-summary','symdepth-lat-stock-summary').replace('joint-bone-{mode}-1300.json','symdepth-bone-{mode}-1330.json')
exec(compile(s,'symdepth-contact-bone','exec'))
