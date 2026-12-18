from http.server import ThreadingHTTPServer,SimpleHTTPRequestHandler
from threading import Thread
from functools import partial
from pathlib import Path
from playwright.sync_api import sync_playwright
import json
class Quiet(SimpleHTTPRequestHandler):
 def log_message(self,*_):pass
root=Path.cwd();srv=ThreadingHTTPServer(('127.0.0.1',0),partial(Quiet,directory=str(root)));Thread(target=srv.serve_forever,daemon=True).start()
with sync_playwright() as p:
 b=p.webkit.launch();d=dict(p.devices['iPhone 13']);d.pop('default_browser_type',None);page=b.new_page(**d)
 page.goto(f'http://127.0.0.1:{srv.server_port}/scripts/browser_q58_atomic_coordinator.html')
 page.wait_for_function('()=>window.__result!==undefined',timeout=60000)
 x=page.evaluate('window.__result');assert 'error' not in x,x
 assert x['allVerifiedFramesBitExact'] and x['wholeFrameHoldOnCacheMiss'] and x['latestWins'] and x['crossChunkInterpolationBitExact'] and x['noUnsupportedRead']
 print(json.dumps(x),flush=True);Path('q58-browser-atomic-coordinator-proof-0630.json').write_text(json.dumps(x,indent=2)+'\n');b.close()
srv.shutdown()
