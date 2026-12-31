"""All82 original raw posterior deltoid source sample depth diagnostic.
No displayed candidate bone/continuous acceptance until exact conforming
surface subdivision and full conservative bounds are checked."""
from pathlib import Path
import sys
a=int(sys.argv.pop(1))
s=Path('research/20261231-1700/major-bone-screen1700.py').read_text().replace("if x['angle']==105","if x['angle']=="+str(a)).replace("angle=105","angle="+str(a)).replace("G=Path('../grid1700');P=D/'neighbor-raw1430';k='v58RhomboidMajor'","G=Path('../grid1900');P=Path('../grid1500/deltoid-raw');k='v60DeltPost'").replace("major-bone-screen1700.json","deltpost-bone-screen"+str(a)+"-1900.json").replace("('major-'+bone","('deltpost-'+bone")
# The nested bone reader from previous code has its own pose135/171 lookup.
s=s.replace("exec(compile(s0,'bone-reader','exec'))","s0=s0.replace(\"if x['angle']==105\",\"if x['angle']=="+str(a)+"\")\nexec(compile(s0,'bone-reader','exec'))")
exec(compile(s,'deltpost-bone-screen','exec'))
