from pathlib import Path
s=Path('research/20261231-1430/middle-shared1430.py').read_text().replace('middle-canonical','major-canonical').replace('major-canonical-partition-h16-p000','major-canonical-partition-h4-p000').replace('middle-','major-').replace('middle_','major_').replace('middle-shared1430.json','major-shared-feature1700.json')
exec(compile(s,'major-shared-feature','exec'))
