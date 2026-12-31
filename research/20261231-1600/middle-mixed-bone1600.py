from pathlib import Path
s=Path('research/20261231-1530/middle-bone105-1530.py').read_text().replace("middle-bone105-1530.json","middle-mixed-bone1600.json")
exec(compile(s,'middle-mixed-bone1600','exec'))
