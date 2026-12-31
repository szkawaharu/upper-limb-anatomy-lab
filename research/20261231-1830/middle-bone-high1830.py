"""Independent sampled all82 bone contacts for high 135 separate middle
chart on identical original source owner field. Not full surface bound."""
from pathlib import Path
p=Path('research/20261231-1530/middle-bone105-1530.py').read_text().replace('a=105;k=','a=135;k=').replace('middle-105-1530','middle-135-1830').replace('middle-bone105-1530.json','middle-bone-high1830.json')
exec(compile(p,'middle-bone-high','exec'))
