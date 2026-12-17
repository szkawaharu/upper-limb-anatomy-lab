"""Test-only controlled motion regression; no runtime or release changes."""
from pathlib import Path
from functools import partial
from http.server import ThreadingHTTPServer,SimpleHTTPRequestHandler
from threading import Thread
from hashlib import sha256
import json,os,base64,re
import numpy as np
from PIL import Image,ImageChops,ImageDraw
from playwright.sync_api import sync_playwright
root=Path.cwd(); out=root/'e23-real-slider-replay';out.mkdir(exist_ok=True)
preview=Path(os.getenv('DIRECTION_PREVIEW',str(root.parent/'preview-direction-motion')))
digest=lambda path:sha256(Path(path).read_bytes()).hexdigest()
assert digest(preview/'index.html')=='acfcc678ce2372d6955c82cefd22412ba708b9a873fe22c1ab10b87eb578823a'
base=preview/'research/trap-preview/data'
p=base/'manifest.json'
assert digest(p)=='49098e83e00b3d6a0dc344546f07efc97866168a4e5a5dfe62be34b872abcfab'
m=json.loads(p.read_text()); c=np.asarray(m['worldCenter']); scale=m['worldUnitsPerMm']
closedfaces=np.fromfile(base/'triangles.u32le',dtype='<u4').reshape(-1,3)
from load_e23_direction_fixture import SOURCE_SHA,H,load_fixture
assert digest(preview/'joint-drag-v071.js')=='0c22e57b3d99185c0952cea625472267d32c8504aa0b96ebb9481cb3ff4501ef'
from pathlib import Path
from load_e23_integer_slider_fixture import load
material,receipt=load(Path(os.environ['DIRECTION_CONTROL_FIXTURE']),closedfaces)
geo=receipt['fixtureSourceGeometrySha256']
def pack(a):return base64.b64encode(np.ascontiguousarray(a,dtype='<f8').tobytes()).decode()
vertices={f'closed:23,{p}':pack(x*scale+c) for p,x in material.items()}
shapeFaces={'closed':closedfaces.reshape(-1).tolist()}
proof=H(('e23-whole-degree-user-slider|'+geo).encode())
raw=json.dumps(dict(vertices=vertices,faces=shapeFaces,candidate=proof),separators=(',',':'))
cameras={
 'back': dict(zoom=7.615189629796814,target=[.42250482466785355,.766213820445925,.00496879356812166],yaw=0,pitch=.12),
 'oblique': dict(zoom=7.020372303691905,target=[-.02525276088939632,.7073246965076685,-.37325138310752354],yaw=2.4504422698000385,pitch=.1)}
probe="""
const __pilotData=DATA_PAYLOAD;
const __directionDecoded = new Map();
function __directionPoints(key){
 if(!__directionDecoded.has(key)){
  const src=atob(__pilotData.vertices[key]);
  const bytes=Uint8Array.from(src,c=>c.charCodeAt(0));
  const d=new DataView(bytes.buffer), pts=[];
  for(let i=0;i<bytes.length;i+=24)pts.push([d.getFloat64(i,true),d.getFloat64(i+8,true),d.getFloat64(i+16,true)]);
  __directionDecoded.set(key,pts);
 }
 return __directionDecoded.get(key);
}
let __directionCapture=null;
let __sliderMode='ordinary';
const __directionMuscles=new Set(),__sliderTrace=[];
for(const type of ['keydown','input','change','keyup']){
 $('plane').addEventListener(type,e=>__sliderTrace.push({type:e.type,isTrusted:e.isTrusted,key:e.key??null,value:Number(e.target.value)}));
}
window.__sliderStart=(arg)=>{
 const e=$('elev'),p=$('plane');
 if(p.hasAttribute('step'))throw Error('original slider step changed');
 __sliderMode=arg.mode;window.__pilotActive=arg.mode!=='ordinary';window.__directionSource='closed';
 e.value='23';p.value='63';update();request();__sliderTrace.length=0;
};
window.__sliderTrace=()=>__sliderTrace.slice();
window.__sliderSnapshot=()=>new Promise((resolve,reject)=>{
 if(__directionCapture!==null)throw Error('duplicate capture');
 window.__pilotObserved=null;window.__regularTrapDrawn=false;__directionMuscles.clear();
 __directionCapture=()=>{
  __directionCapture=null;
  const r=window.__pilotRead(),w=canvas.width,h=canvas.height;
  if(r.diag.enabled||r.diag.suppressed||!$('v56Back').checked||__directionMuscles.size<2||v572Moving){
   reject(Error(JSON.stringify({r,w,h,moving:v572Moving,muscles:[...__directionMuscles]})));return;
  }
  const img=document.createElement('canvas');img.width=530;img.height=455;
  const ctx=img.getContext('2d',{alpha:false});
  ctx.drawImage(canvas,320*w/1170,360*h/1992,530*w/1170,455*h/1992,0,0,530,455);
  resolve({r,framebuffer:[w,h],bones:window.__dualBones(),otherMuscles:[...__directionMuscles].sort(),
   cervical:{skullParts:window.__labCervicalV073().skullParts,neckMuscles:window.__labCervicalV073().neckMuscles},camera:window.__labCamera(),shownPlane:$('planeV').textContent,mode:__sliderMode,trace:__sliderTrace.slice(),
   stepUnchanged:!$('plane').hasAttribute('step'),autoFitOff:!$('cameraAuto').checked&&!$('v572Fit').checked,
   image:img.toDataURL('image/png')});
 };
 request();
});
window.__dualBones=()=>Object.fromEntries(['clavicle','scapula','humerus'].map(name=>[name,v58Anchor(name)]));
const __pilotGPU=new Map();
window.__pilotActive=false;
window.__pilotObserved=null;
window.__regularTrapDrawn=false;
window.__pilotCamera=c=>{state.zoom=c.zoom;state.target=c.target;state.yaw=c.yaw;state.pitch=c.pitch;autoFit=false;request();};
window.__pilotSet=(arg)=>{
 window.__pilotActive=arg.candidate;
 window.__pilotObserved=null;
 window.__regularTrapDrawn=false;
 const enabled=$('normalTrapEnable');
 if(enabled.checked!==arg.preview){enabled.checked=arg.preview;enabled.dispatchEvent(new Event('change',{bubbles:true}));}
 for(const [k,v] of [['elev',arg.elev],['plane',arg.plane]])$(k).value=String(v);
 update();
 request();
};
window.__pilotRead=()=>({elev:settings.elev,plane:settings.plane,axial:settings.axial,diag:window.__labNormalTrapReference(),observed:window.__pilotObserved,ordinaryTrapDrawn:window.__regularTrapDrawn});
function __pilotAt(side){
 if(!window.__pilotActive||side!=='right'||$('normalTrapEnable').checked||!realReady||SOFTWARE||!settings.sync||
    settings.axial!==0||v73NeckAngleValue()!==0||(__sliderMode==='partial'&&![65,66].includes(settings.plane))||!Object.hasOwn(__pilotData.vertices,window.__directionSource+':'+settings.elev+','+settings.plane))return null;
 const p=shoulderPoseFor(settings.elev,settings.plane,0,settings.sync);
 const m=(actual,calibrated)=>actual&&calibrated&&['p','rest','q'].every(k=>
   actual[k].length===calibrated[k].length&&actual[k].every((v,i)=>Number.isFinite(v)&&Math.abs(v-calibrated[k][i])<=1e-8));
 if(p.diagnostics.backend!=='validated-field'||v76ShoulderModel().field?.signature!=='fnv1a32-6fa804f7'||atlasScale!==0.00555||
    !m(v58Anchor('clavicle'),p.bones.clavicle)||!m(v58Anchor('scapula'),p.bones.scapula))return null;
 return window.__directionSource+':'+settings.elev+','+settings.plane;
}
function __pilotBounds(i){
 const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(const p of __directionPoints(i))for(let j=0;j<3;j++){lo[j]=Math.min(lo[j],p[j]);hi[j]=Math.max(hi[j],p[j]);}
 return [lo,hi];
}
""".replace('DATA_PAYLOAD',raw)
def replace(src,old,new):
 assert src.count(old)==1,old
 return src.replace(old,new,1)
def route_fn(route):
 response=route.fetch(); source=response.text()
 source=replace(source,'function v77TrapSuppress(spec,side){',probe+'\nfunction v77TrapSuppress(spec,side){')
 source=replace(source,'v601Record(v601Now()-v601Started,v572Moving)}',
    'v601Record(v601Now()-v601Started,v572Moving);if(__directionCapture)__directionCapture()}')
 old="drawPart(m.g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1,[v58AnchorMatrix(v58Anchor(spec.a)),v58AnchorMatrix(v58Anchor(spec.b))])}continue}"
 source=replace(source,old,old.replace("}continue}","}if(!v56DrawMirror){if(spec.id==='v59TrapUpper')window.__regularTrapDrawn=true;else __directionMuscles.add(spec.id)}continue}"))
 mark=" if(spec.id!=='v59TrapUpper'||v56DrawMirror||!v73Enabled())return false;"
 source=replace(source,mark,mark+"""
 const pilot=__pilotAt('right');
 if(pilot!==null){
  if(!__pilotGPU.has(pilot))__pilotGPU.set(pilot,gpu(mesh(__directionPoints(pilot),__pilotData.faces[pilot.split(':')[0]])));
  gl.useProgram(program);
  drawPart(__pilotGPU.get(pilot),ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);
  window.__pilotObserved={angle:settings.elev,plane:settings.plane,key:pilot,candidate:__pilotData.candidate};
  v77TrapRendered=true;return true;
 }""")
 source=replace(source,'function v77TrapBounds(spec,side){',"""function v77TrapBounds(spec,side){
 if(spec.id==='v59TrapUpper'){
  const pilot=__pilotAt(side);
  if(pilot!==null)return __pilotBounds(pilot);
 }""")
 route.fulfill(response=response,body=source)
class Silent(SimpleHTTPRequestHandler):
 def log_message(self,*a):pass
server=ThreadingHTTPServer(('127.0.0.1',0),partial(Silent,directory=preview))
Thread(target=server.serve_forever,daemon=True).start()
url=f'http://127.0.0.1:{server.server_port}/'
rows=[]
path=[64,65,66,67,68,67,66,65,64,63]
with sync_playwright() as pw:
 b=pw.webkit.launch()
 device=dict(pw.devices['iPhone 13']);device.pop('default_browser_type',None)
 page=b.new_page(**device);page.set_default_timeout(180000);errors=[]
 page.route(url,route_fn);page.on('pageerror',lambda e:(errors.append(str(e)),print('page error',e,flush=True)))
 page.goto(url,wait_until='domcontentloaded');print('browser initialized',flush=True)
 page.wait_for_function("typeof window.__sliderSnapshot==='function' && typeof window.__labNormalTrapReference==='function'")
 page.locator('#v56Back').evaluate("e=>{e.checked=true;e.dispatchEvent(new Event('change',{bubbles:true}));}")
 assert not page.locator('#normalTrapEnable').is_checked()
 page.wait_for_function("""()=>{const t=document.querySelector('#v58Status')?.textContent??'';return t.includes('取得済み')&&!t.includes('取得中')&&!t.includes('未取得')}""",timeout=180000)
 page.wait_for_function("()=>{const a=window.__labCervicalV073();return a.skullParts===22&&a.neckMuscles===6&&!a.failed.length}",timeout=180000)
 assert page.locator('#v73HeadVisible').is_checked() and page.locator('#v73NeckMusclesVisible').is_checked()
 print('fully verified model loaded',flush=True)
 if page.evaluate("document.body.classList.contains('edge-ui')&&!document.body.classList.contains('drawer-open')"):
  page.locator('#edgeMenuButton').click()
 controls=page.get_by_text('肩・肘・前腕',exact=True)
 if not page.locator('#plane').is_visible():controls.click()
 slider=page.locator('#plane')
 assert slider.is_visible() and slider.get_attribute('step') is None
 for view,c in cameras.items():
  if view!=os.environ['DIRECTION_VIEW']:continue
  page.evaluate('c=>window.__pilotCamera(c)',c)
  for mode in ('partial','extended'):
   page.evaluate('mode=>window.__sliderStart({mode})',mode)
   slider.focus();assert page.evaluate("document.activeElement.id")== 'plane'
   last=63;seen=0
   for i,target in enumerate(path):
    key='ArrowRight' if target>last else 'ArrowLeft';last=target
    slider.press(key)
    page.wait_for_function("""p=>{const r=window.__pilotRead();return r.elev===23&&r.plane===p&&!window.__labPerformance().moving}""",arg=target,timeout=30000)
    x=page.evaluate('window.__sliderSnapshot()');trace=x.pop('trace')
    delta=trace[seen:];seen=len(trace)
    assert any(z['type']=='input' and z['isTrusted'] and z['value']==target for z in delta),delta
    assert any(z['type']=='keydown' and z['isTrusted'] and z['key']==key for z in delta)
    r=x['r']; enabled=(mode=='extended' and 64<=target<=67) or (mode=='partial' and target in (65,66))
    assert x['cervical']=={'skullParts':22,'neckMuscles':6}
    assert x.pop('mode')==mode and x['shownPlane']==f'{target}°' and x['autoFitOff'] and x['stepUnchanged']
    assert r['elev']==23 and r['plane']==target and r['axial']==0 and not r['diag']['enabled'] and not r['diag']['suppressed']
    if enabled:assert r['observed']['key']==f'closed:23,{target}' and r['diag']['rendered'] and not r['ordinaryTrapDrawn']
    else:assert r['observed'] is None and r['ordinaryTrapDrawn']
    name=f'{view}-{mode}-{i:02}-{target}.png';png=base64.b64decode(x.pop('image').split(',',1)[1],validate=True)
    (out/name).write_bytes(png)
    rows.append(dict(view=view,mode=mode,position=target,tag=('outbound' if i<5 else 'return'),key=key,trace=delta,file=name,sha=H(png),**x))
    (out/'frames.json').write_text(json.dumps(rows,indent=2)+'\n')
   print(view,mode,'10 trusted inputs',flush=True)
 highlight=[]
 for mode in ('partial','extended'):
  page.evaluate('mode=>window.__sliderStart({mode})',mode)
  slider.press('ArrowRight');slider.press('ArrowRight')
  page.wait_for_function("()=>window.__pilotRead().plane===65&&!window.__labPerformance().moving",timeout=30000)
  select=page.locator('#muscleHighlightSelect')
  if not select.is_visible():page.get_by_text('筋肉ハイライト',exact=True).click()
  assert select.is_visible()
  page.locator('#muscleHighlightSide').select_option('right');select.select_option('atlas:v59TrapUpper')
  page.wait_for_function("()=>{const h=window.__labMuscleHighlight();return h.selected==='atlas:v59TrapUpper'&&h.side==='right'&&h.drawn===1}",timeout=25000)
  h=page.evaluate('window.__labMuscleHighlight()')
  assert set(h['parts'])=={'v59TrapUpper','v56TrapUpper'} and h['drawn']==1 and not h['activation']
  highlight.append(dict(mode=mode,selection=h,normalDraw=page.evaluate('window.__pilotRead()')['diag']))
  select.select_option('')
  page.wait_for_function("()=>window.__labMuscleHighlight().selected===''&&window.__labMuscleHighlight().drawn===0")
 print('right upper trapezius highlight preserved',flush=True)
 assert not errors,errors;b.close()
assert len(rows)==20
def load(r):return Image.open(out/r['file']).convert('RGB')
def diff(a,b):return int((np.abs(np.asarray(load(a),dtype=np.int16)-np.asarray(load(b),dtype=np.int16)).max(axis=2)>20).sum())
m=Image.new('RGB',(4*338,2*306),'white');d=ImageDraw.Draw(m)
summary={}
for k,view in enumerate([os.environ['DIRECTION_VIEW']]):
 a=[x for x in rows if x['view']==view]
 for mode in ('partial','extended'):
  for p in [64,65,66,67]:
   u,v=[x for x in a if x['mode']==mode and x['position']==p]
   assert u['bones']==v['bones'] and load(u).tobytes()==load(v).tobytes(),(view,mode,p)
 def at(m,p):
  return next(x for x in a if x['mode']==m and x['position']==p)
 for p in [63,65,66,68]:
  x,y=at('partial',p),at('extended',p)
  assert x['bones']==y['bones'] and x['otherMuscles']==y['otherMuscles'] and load(x).tobytes()==load(y).tobytes()
 for j,p in enumerate([64,65,66,67]):
  for i,mode in enumerate(['partial','extended']):
   q=at(mode,p);y=(k*2+i)*306;x=j*338
   d.text((x+3,y+4),f'{view} | plane {p} | {mode}',fill='black')
   m.paste(load(q).resize((337,289),Image.Resampling.LANCZOS),(x,y+15))
 summary[view]={
  'partialAdjacentCropDifferencePixels':[diff(at('partial',i),at('partial',i+1)) for i in [64,65,66]],
  'extendedAdjacentCropDifferencePixels':[diff(at('extended',i),at('extended',i+1)) for i in [64,65,66]],
  'extendedOuterFallbackCropDifferencePixels':[diff(at('extended',i),at('extended',i+1)) for i in [63,67]]
 }
m.save(out/'slider-before-after.jpg',quality=94)
(o:=out/'summary.json').write_text(json.dumps(dict(scope='Linux WebKit receives trusted keyboard inputs on the application’s original one-degree slider, interval E23 P64–67. Settled canvas frames only; no touch, real device, broad acceptance or publication.',proof=proof,geometryReceiptSha256=geo,atlasManifest='the existing pinned app references, all 22 skull and 6 neck muscles individually loaded',
  trackedPath=path,frames=len(rows),trustedInputEvents=len(rows),fullHeadMeshes=22,cervicalMuscleMeshes=6,highlight=highlight,rangeInputStepUntouched=True,views=summary,releaseEligible=False),ensure_ascii=False,indent=2)+'\n')
print(o.read_text())
