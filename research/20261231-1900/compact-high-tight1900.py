from pathlib import Path
import sys
kind=sys.argv.pop(1);angle=int(sys.argv.pop(1));assert kind in ('middle','trap')and angle in (135,171)
s=Path('research/20261231-1830/middle-high-tight1830.py').read_text().replace("if x['angle']==135","if x['angle']=="+str(angle)).replace("angle=135","angle="+str(angle)).replace('../grid1830/middle-tight','../grid1900/compact-'+kind+'-'+str(angle)+('' if sys.argv[1].endswith('compact1900') else '-'+sys.argv[1].split('-')[-1]))
if kind=='trap':
 # The final bound script reads decoded upper source file names.
 needle="exec(compile(s,'middle-high-tight','exec'))"
 s=s.replace(needle,"s=s.replace('middle-source-mm.bin','trap-source-mm.bin').replace('middle-decoded.bin','trap-decoded.bin').replace('middle-faces.bin','trap-faces.bin').replace('middle-parents.bin','trap-parents.bin')\n"+needle)
exec(compile(s,'compact-high-tight','exec'))
