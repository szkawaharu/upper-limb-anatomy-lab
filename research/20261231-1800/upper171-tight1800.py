from pathlib import Path
s=Path('research/20261231-1800/upper132-tight1800.py').read_text().replace("angle']==132","angle']==171").replace("angle=132","angle=171").replace("upper132-tight","upper171-tight").replace("132 degrees","171 degrees")
exec(compile(s,'upper171-tight','exec'))
