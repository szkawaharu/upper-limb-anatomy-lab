from pathlib import Path
import sys
a=float(sys.argv[1]);tag=str(a).replace('.','p');parent='upper-phase-parent-'+tag+'-1830';local='upper-phase-h6-'+tag+'-1830'
z=Path('research/20261231-1500/evaluate-trap-intermediate1500.py').read_text().replace('angle=int(sys.argv[1])','angle=float(sys.argv[1])').replace("'trap-intermediate-'+str(angle)+'-1500'","parent").replace('rig-dense-current1500.json','rig-dense-eighth1500.json')
sys.argv=[sys.argv[0],str(a)];oldparent=parent;exec(compile(z,'phase-parent-eval','exec'))
# parent evaluate script can change global local names; reset.
sys.argv=[sys.argv[0],local];z=Path('research/20261231-1800/upper132-local-rational1800.py').read_text().replace('trap-intermediate-132-1500',oldparent).replace('upper132-local-h6-base-rational1800',local+'-base-rational'.replace('.json',''))
exec(compile(z,'phase-rational','exec'))
