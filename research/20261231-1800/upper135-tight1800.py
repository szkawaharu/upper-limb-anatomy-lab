from pathlib import Path
s=Path('research/20261231-1800/upper132-tight1800.py').read_text().replace("angle']==132","angle']==135").replace("angle=132","angle=135").replace("upper132-tight","upper135-tight").replace("132 degrees","135 degrees")
exec(compile(s,'upper135-tight','exec'))
