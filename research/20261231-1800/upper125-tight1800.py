from pathlib import Path
s=Path('research/20261231-1700/tight-bone-surface1700.py').read_text()
old="s=Path('research/20261231-1630/adaptive-bone-surface1630.py').read_text().split(\"P=D/'middle-last-local-h2-1600-combined-lastdense1630-part'\")[0]"
a=Path('research/20261231-1630/adaptive-bone-surface1630.py').read_text().split("P=D/'middle-last-local-h2-1600-combined-lastdense1630-part'")[0]
a=a.replace("exec(compile(s0,'adaptive-bone-prep','exec'))","s0=s0.replace(\"if x['angle']==105\",\"if x['angle']==125\").replace('/tmp/stock-component1000','/tmp/stock-component125-1800')\nexec(compile(s0,'adaptive-bone-prep','exec'))")
assert old in s;s=s.replace(old,'s='+repr(a))
s=s.replace("middle-source-mm.bin","trap-source-mm.bin").replace("middle-decoded.bin","trap-decoded.bin").replace("middle-faces.bin","trap-faces.bin").replace("middle-parents.bin","trap-parents.bin").replace("G=Path('../grid1700')","G=Path('../grid1800/upper125-tight')").replace("angle=105","angle=125").replace("tight-bone-'+mode+'-1700.json","upper125-tight-'+mode+'-1800.json")
exec(compile(s,'upper125-tight','exec'))
