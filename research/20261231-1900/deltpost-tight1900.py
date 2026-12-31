from pathlib import Path
import sys
a=int(sys.argv.pop(1));s=Path('research/20261231-1830/middle-high-tight1830.py').read_text().replace("if x['angle']==135","if x['angle']=="+str(a)).replace("angle=135","angle="+str(a)).replace('../grid1830/middle-tight','../grid1900/deltpost-tight-'+str(a)+'-'+sys.argv[1].split('-')[-2])
needle="exec(compile(s,'middle-high-tight','exec'))"
s=s.replace(needle,"s=s.replace('middle-source-mm.bin','deltpost-source-mm.bin').replace('middle-decoded.bin','deltpost-decoded.bin').replace('middle-faces.bin','deltpost-faces.bin').replace('middle-parents.bin','deltpost-parents.bin')\n"+needle)
exec(compile(s,'deltpost-tight','exec'))
