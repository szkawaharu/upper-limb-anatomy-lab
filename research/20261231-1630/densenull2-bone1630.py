from pathlib import Path
s=Path('research/20261231-1630/densenull-bone1630.py').read_text().replace("middle-last-local-h2-1600-densenull1630-part","middle-last-local-h2-1600-densenull2-1630-part").replace("'densenull-H2'","'densenull2-H2'").replace("densenull-bone1630.json","densenull2-bone1630.json").replace("'densenull-h2-","'densenull2-h2-")
exec(compile(s,'densenull2-dense-bone','exec'))
