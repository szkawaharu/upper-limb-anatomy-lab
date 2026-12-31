from pathlib import Path
s=Path('research/20261231-1800/upper132-tight1800.py').read_text().replace("angle']==132","angle']==130").replace("angle=132","angle=130").replace("upper132-tight","upper130-tight").replace("132 degrees","130 degrees")
exec(compile(s,'upper130-tight','exec'))
