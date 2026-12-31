from pathlib import Path
s=Path('research/20261231-1630/adaptive-bone-surface1630.py').read_text().replace("middle-last-local-h2-1600-combined-lastdense1630-part","middle-last-local-h2-1600-combined-adaptive1630-part").replace('adaptive-bone-surface1630.json','adaptive-bone-recheck1630.json')
exec(compile(s,'adaptive-bone-recheck','exec'))
