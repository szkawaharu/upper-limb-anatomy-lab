from pathlib import Path
import sys
phaseAngle=float(sys.argv.pop(1));tag=str(phaseAngle).replace('.','p')
# Replace original actual rig lookup with the independent measured eighth-degree receipt. No need for stock CPU replay for bones.
s=Path('research/20261231-1700/tight-bone-surface1700.py').read_text()
s=s.replace("exec(compile(s,'tight-bone-prep','exec'))","s=s[:s.index(\"exec(compile(s0,'adaptive-bone-prep','exec'))\")]+\"s0=s0.replace(\\\"rig=next(x['meta']['bones']for x in sr['poses']if x['angle']==105)\\\",\\\"rig=next(x['bones']for x in json.load(open('../grid1500/rig-dense-eighth1500.json'))['rows']if x['angle']==phaseAngle)\\\")\\nexec(compile(s0,'adaptive-bone-prep','exec'))\";exec(compile(s,'tight-bone-prep','exec'))")
s=s.replace('middle-source-mm.bin','trap-source-mm.bin').replace('middle-decoded.bin','trap-decoded.bin').replace('middle-faces.bin','trap-faces.bin').replace('middle-parents.bin','trap-parents.bin').replace("G=Path('../grid1700')","G=Path('../grid1800/critical-"+tag+"')").replace("angle=105","angle=phaseAngle")
exec(compile(s,'phase-tight','exec'))
