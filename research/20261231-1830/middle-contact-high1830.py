"""Exact separate middle high135 contacts against previously checked
upper H6 chart and all other stock muscles, 17 pair audits. No release."""
from pathlib import Path
s=Path('research/20261231-1430/middle-contact1430.py').read_text().replace("D/'trap-sampled-60-part'","D/'upper135-local-h6-transfer1800-part'").replace("'angle':60","'angle':135")
exec(compile(s,'middle-contact-high','exec'))
