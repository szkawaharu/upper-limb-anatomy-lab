"""Verify matched actual new coupled versus same mode LAT-only and
prior separate fields using independent raw pixel/normal/rig identity.
No claim release, actual phone, full motion or anatomical coverage."""
from pathlib import Path
import sys,json
# The new LAT geometry is not the old coarse LAT. Do not demand equality
# with that prior render; retain all other raw/source/guard checks.
s=Path('research/20261231-1300/verify-samebody-actual1300.py').read_text()
s=s.replace(" assert a['r']['capture']['sha']==next(x['commonRGBA']for x in prior0 if x['view']==view and not x['control'])\n","")
s=s.replace("samebody-montage1300.jpg","symdepth-montage1330.jpg").replace("samebody-proof1300.json","symdepth-proof1330.json")
exec(compile(s,'actual-symdepth-verify','exec'))
