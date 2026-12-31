from pathlib import Path
s=Path('research/20261231-1700/major-bone-screen1700.py').read_text().replace("if x['angle']==105","if x['angle']==135").replace("angle=105","angle=135").replace("grid1700","grid1900").replace("major-bone-screen1700.json","major-high-bone-screen1900.json")
exec(compile(s,'major-high-bone-screen','exec'))
