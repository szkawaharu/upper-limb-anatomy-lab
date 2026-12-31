from pathlib import Path
s=Path('research/20261231-1630/combined-lastdense-bone1630.py').read_text().replace("middle-last-local-h2-1600-combined-lastdense1630-part","middle-last-local-h2-1600-combined-adaptive1630-part").replace("'lastdense-H2'","'adaptive-H2'").replace('combined-lastdense-bone1630.json','combined-adaptive-bone1630.json').replace("'lastdense-h2-","'adaptive-h2-")
exec(compile(s,'combined-adaptive-bone','exec'))
