"""Playwright isolation test using real browser range events and a delayed
mock pose asset. Does not exercise anatomical rendering or physical devices.
Run: python docs/validation/trapezius/pose_range_browser.py
"""
import json
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Thread
from playwright.sync_api import sync_playwright

ROOT=Path(__file__).resolve().parent
HTML="""<!doctype html><meta name=viewport content="width=device-width,initial-scale=1">
<title>Development-only native range harness</title>
<style>input{width:min(86vw,480px);height:40px} body{padding:8px}</style>
<input id=a type=range min=36 max=52 step=1 value=37 aria-label="Elevation">
<output id=b>37</output>
<script type=module>
import {bindPoseRange} from './pose-range-input.mjs';
const range=document.querySelector('#a'), out=document.querySelector('#b');
let angle=37, control=true;
const work=[], renders=[], seen=[];
for(const name of ['input','change','keydown','pointerdown','pointerup','pointermove']){
 document.addEventListener(name,e=>{if(e.target===range)seen.push([name,e.isTrusted,Number(range.value),e.pointerType??null])},true);
}
const gate=bindPoseRange({range,readAngle:()=>angle,allowed:a=>control&&a>=37&&a<=50&&Number.isInteger(a),
 prepare:a=>new Promise((yes,no)=>work.push({a,yes,no})),
 apply:a=>{range.dispatchEvent(new Event('input',{bubbles:true}));return angle===a;}});
range.addEventListener('input',()=>{angle=Number(range.value);out.value=angle;renders.push(angle)});
window.h={view:()=>({angle,thumb:Number(range.value),work:work.map(x=>x.a),renders:[...renders],seen:[...seen],gate:gate.read()}),
  yes:i=>work[i].yes(true),no:i=>work[i].no(Error('fixture offline')),cancel(){control=false;gate.cancel()}};
</script>"""
class Harness(SimpleHTTPRequestHandler):
    def log_message(self,*a): pass
    def do_GET(self):
        if self.path=='/':
            raw=HTML.encode()
            self.send_response(200)
            self.send_header('Content-Type','text/html; charset=UTF-8')
            self.send_header('Content-Length',str(len(raw)))
            self.end_headers();self.wfile.write(raw)
        elif self.path in {'/pose_gate.mjs','/pose-range-input.mjs'}:
            super().do_GET()
        else:self.send_error(404)

http=ThreadingHTTPServer(('127.0.0.1',0),partial(Harness,directory=str(ROOT)))
Thread(target=http.serve_forever,daemon=True).start()
def ready(ctx):
    page=ctx.new_page()
    page.goto(f'http://127.0.0.1:{http.server_port}/',wait_until='domcontentloaded')
    page.wait_for_function("Boolean(window.h)")
    b=page.locator('#a').bounding_box()
    # The native thumb has a nonzero width; only the far endpoints use near-edge clicks.
    def xy(a): return b['x']+10+(b['width']-20)*(a-36)/16,b['y']+b['height']/2
    return page,xy
def check(page,js):
    page.wait_for_function(js,timeout=3000)
    return page.evaluate('h.view()')
with sync_playwright() as p:
    browser=p.webkit.launch()
    desktop=browser.new_context(viewport={'width':760,'height':310})
    page,xy=ready(desktop)
    page.mouse.move(*xy(37));page.mouse.down()
    page.mouse.move(*xy(41),steps=5);page.mouse.move(*xy(46),steps=5);page.mouse.up()
    state=check(page,"h.view().work.length===1 && h.view().angle===37 && h.view().thumb===37")
    assert state['renders']==[] and any(e[0]=='input' and e[1] for e in state['seen'])
    assert any(e[0]=='pointermove' and e[1] and e[3]=='mouse' for e in state['seen'])
    pending=state['gate']['requested'];assert pending==46,state
    page.evaluate('h.yes(0)')
    check(page,"h.view().work.length===2 && h.view().angle===37")
    page.evaluate('h.yes(1)')
    m=check(page,"h.view().angle===46 && h.view().thumb===46")
    assert m['renders']==[46],m

    page,xy=ready(desktop)
    page.mouse.click(*xy(41));check(page,"h.view().work.length===1")
    page.mouse.click(*xy(52));check(page,"h.view().angle===52 && h.view().thumb===52")
    page.evaluate('h.yes(0)')
    boundary=check(page,"!h.view().gate.busy")
    assert boundary['renders']==[52],boundary

    mobile=browser.new_context(**p.devices['iPhone 13'])
    page,xy=ready(mobile)
    page.touchscreen.tap(*xy(43))
    s=check(page,"h.view().work.length===1 && h.view().angle===37 && h.view().thumb===37")
    assert s['work']==[43] and any(e[0]=='pointerdown' and e[1] and e[3]=='touch' for e in s['seen']),s
    page.evaluate('h.no(0)');check(page,"h.view().gate.error==='fixture offline'")
    page.touchscreen.tap(*xy(44));check(page,"h.view().work.length===2")
    page.evaluate('h.yes(1)')
    touch=check(page,"h.view().angle===44 && h.view().thumb===44")
    assert touch['renders']==[44],touch
    print(json.dumps({'engine':'WebKit','version':browser.version,'nativeMouseDrag':m,'outsideScope':boundary,'emulatedTouchTap':touch,'realHardware':False,'appRenderer':False},indent=2))
