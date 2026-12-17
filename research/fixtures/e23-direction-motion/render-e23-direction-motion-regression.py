"""Test-only controlled motion regression; no runtime or release changes."""
from pathlib import Path
from functools import partial
from http.server import ThreadingHTTPServer,SimpleHTTPRequestHandler
from threading import Thread
from hashlib import sha256
import json,os,base64
import numpy as np
from PIL import Image,ImageChops,ImageDraw
from playwright.sync_api import sync_playwright
root=Path.cwd(); out=root/os.getenv('DIRECTION_OUT','corridor-e23-direction-motion');out.mkdir(exist_ok=True)
preview=Path(os.getenv('DIRECTION_PREVIEW',str(root.parent/'preview-direction-motion')))
digest=lambda path:sha256(Path(path).read_bytes()).hexdigest()
assert digest(preview/'index.html')=='acfcc678ce2372d6955c82cefd22412ba708b9a873fe22c1ab10b87eb578823a'
base=preview/'research/trap-preview/data'
p=base/'manifest.json'
assert digest(p)=='49098e83e00b3d6a0dc344546f07efc97866168a4e5a5dfe62be34b872abcfab'
m=json.loads(p.read_text()); c=np.asarray(m['worldCenter']); scale=m['worldUnitsPerMm']
t=np.fromfile(base/'triangles.u32le',dtype='<u4').reshape(-1,3)
from load_e23_direction_fixture import SOURCE_SHA, H, load_fixture
assert digest(preview/'joint-drag-v071.js')=='0c22e57b3d99185c0952cea625472267d32c8504aa0b96ebb9481cb3ff4501ef'
source=root/'cross-e23-plane65to66-projected.npz'
material=load_fixture(source,t,Path(os.getenv('DIRECTION_FIXTURES','e23-direction-fixture-parts')),
 root/'mid-start-shape-touch-23-fixture.gz','d2291ea0920a87a7f477076d1b9e02067588501987fcff73555cb499fafddbc6')
vertices={}
for i in range(33):
 x=material[i//2] if i%2==0 else .5*(material[i//2]+material[i//2+1])
 world=np.ascontiguousarray(x*scale+c,dtype='<f8')
 vertices['23,'+format(65+i/32,'.8g')]=base64.b64encode(world.tobytes()).decode()
proof=H(('e23-direction-33-knot-midpoint|'+SOURCE_SHA).encode())
raw=json.dumps(dict(vertices=vertices,faces=t.reshape(-1).tolist(),candidate=proof),separators=(',',':'))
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
let __directionCapture=null, __directionBeforeFrame=null;
const __directionMuscles=new Set();
window.__directionPath=(path)=>new Promise((resolve,reject)=>{
 if(__directionCapture!==null||__directionBeforeFrame!==null)throw Error('duplicate capture');
 const p=$('plane');p.step='any';$('elev').value='23';window.__pilotActive=true;
 const img=document.createElement('canvas');img.width=530;img.height=455;
 const ctx=img.getContext('2d',{alpha:false});let cursor=0;const records=[];
 function next(){
  __directionBeforeFrame=null;
  if(cursor===path.length){__directionCapture=null;resolve(records);return;}
  const step=path[cursor];
  window.__pilotActive=step.useCandidate;
  window.__pilotObserved=null;window.__regularTrapDrawn=false;__directionMuscles.clear();
  p.value=String(step.plane);
  if(Number(p.value)!==step.plane){__directionCapture=null;reject(Error('rounded fractional plane'));return;}
  __directionCapture=()=>{
   if(settings.elev!==23||settings.plane!==step.plane){__directionCapture=null;reject(Error('stale rendered pose '+settings.elev+','+settings.plane));return;}
   const r=window.__pilotRead();
   if(r.diag.enabled||r.diag.suppressed||(!$('v56Back').checked)||__directionMuscles.size<2||!$('muscles').checked||!v572Moving){
    __directionCapture=null;reject(Error('unexpected renderer state '+JSON.stringify({r,moving:v572Moving,muscles:[...__directionMuscles]})));return;
   }
   const predicted=step.useCandidate&&step.plane>=65&&step.plane<=66;
   if(predicted?(!r.diag.rendered||r.observed?.key!==('23,'+step.plane)||r.ordinaryTrapDrawn):(!r.ordinaryTrapDrawn||r.observed!==null)){
    __directionCapture=null;reject(Error('wrong rendered muscle '+JSON.stringify(r)));return;
   }
   // Capture after the real draw in the same animation frame before the GL buffer is cleared.
   const w=canvas.width,h=canvas.height;
   ctx.drawImage(canvas,320*w/1170,360*h/1992,530*w/1170,455*h/1992,0,0,530,455);
   records.push({step:cursor,tag:step.tag,plane:step.plane,useCandidate:step.useCandidate,
    pose:r,ts:performance.now(),moving:v572Moving,backVisible:$('v56Back').checked,otherMuscles:[...__directionMuscles].sort(),framebuffer:[w,h],bones:window.__dualBones(),
    image:img.toDataURL('image/png')});
   cursor++;if(cursor%8===0)console.log('direction frame '+cursor+'/'+path.length);
   __directionCapture=null;__directionBeforeFrame=next;
  };
  p.dispatchEvent(new Event('input',{bubbles:true}));
 }
 __directionBeforeFrame=next;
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
    settings.axial!==0||v73NeckAngleValue()!==0||!Object.hasOwn(__pilotData.vertices,settings.elev+','+settings.plane))return null;
 const p=shoulderPoseFor(settings.elev,settings.plane,0,settings.sync);
 const m=(actual,calibrated)=>actual&&calibrated&&['p','rest','q'].every(k=>
   actual[k].length===calibrated[k].length&&actual[k].every((v,i)=>Number.isFinite(v)&&Math.abs(v-calibrated[k][i])<=1e-8));
 if(p.diagnostics.backend!=='validated-field'||v76ShoulderModel().field?.signature!=='fnv1a32-6fa804f7'||atlasScale!==0.00555||
    !m(v58Anchor('clavicle'),p.bones.clavicle)||!m(v58Anchor('scapula'),p.bones.scapula))return null;
 return settings.elev+','+settings.plane;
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
 source=replace(source,'function frame(){v572FlushPose();','function frame(){if(__directionBeforeFrame)__directionBeforeFrame();v572FlushPose();')
 source=replace(source,'v601Record(v601Now()-v601Started,v572Moving)}',
    'v601Record(v601Now()-v601Started,v572Moving);if(__directionCapture)__directionCapture()}')
 old="drawPart(m.g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1,[v58AnchorMatrix(v58Anchor(spec.a)),v58AnchorMatrix(v58Anchor(spec.b))])}continue}"
 source=replace(source,old,old.replace("}continue}","}if(!v56DrawMirror){if(spec.id==='v59TrapUpper')window.__regularTrapDrawn=true;else __directionMuscles.add(spec.id)}continue}"))
 mark=" if(spec.id!=='v59TrapUpper'||v56DrawMirror||!v73Enabled())return false;"
 source=replace(source,mark,mark+"""
 const pilot=__pilotAt('right');
 if(pilot!==null){
  if(!__pilotGPU.has(pilot))__pilotGPU.set(pilot,gpu(mesh(__directionPoints(pilot),__pilotData.faces)));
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
sample=os.getenv('DIRECTION_CI_SAMPLE','0')=='1'
steps=8 if sample else 32
directions=[65+i/steps for i in range(steps+1)]
path=[dict(tag='ordinary-before',plane=p,useCandidate=False) for p in [64.96875,65,65.5,66]]
path+= [dict(tag='checked-forward',plane=p,useCandidate=True) for p in directions]
path+= [dict(tag='outside-right',plane=66.03125,useCandidate=True)]
path+= [dict(tag='checked-backward',plane=p,useCandidate=True) for p in directions[::-1]]
path+= [dict(tag='outside-left',plane=64.96875,useCandidate=True)]
path+= [dict(tag='ordinary-after',plane=p,useCandidate=False) for p in [65,65.5,66,66.03125]]
engine=os.getenv('DIRECTION_BROWSER','webkit')
print('ready fixture',SOURCE_SHA,proof,flush=True)
page_errors=[]
with sync_playwright() as pw:
 b=(pw.webkit.launch() if engine=='webkit' else pw.chromium.launch(executable_path='/usr/bin/chromium',
    args=['--no-sandbox','--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader','--disable-dev-shm-usage']))
 for view,c in cameras.items():
  if os.getenv('DIRECTION_VIEW',view)!=view:continue
  device=dict(pw.devices['iPhone 13']);device.pop('default_browser_type',None)
  page=b.new_page(**device);page.set_default_timeout(200000)
  page.route(url,route_fn);errors=[];page.on('pageerror',lambda e:(errors.append(str(e)),print('page error',e,flush=True)))
  page.on('console',lambda e:print(view,e.text,flush=True) if e.text.startswith('direction frame ') else None)
  print('open',view,url,flush=True)
  page.goto(url,wait_until='domcontentloaded')
  page.wait_for_function("typeof window.__directionPath==='function' && typeof window.__labNormalTrapReference==='function'")
  page.locator('#v56Back').evaluate("e=>{e.checked=true;e.dispatchEvent(new Event('change',{bubbles:true}));}")
  assert not page.locator('#normalTrapEnable').is_checked()
  page.wait_for_function("""()=>{const t=document.querySelector('#v58Status')?.textContent??'';return t.includes('取得済み')&&!t.includes('取得中')&&!t.includes('未取得')}""",timeout=180000)
  page.evaluate('c=>window.__pilotCamera(c)',c)
  print('play',view,flush=True)
  r=page.evaluate('''({path,ms})=>Promise.race([window.__directionPath(path),new Promise((_,reject)=>setTimeout(()=>reject(Error('render sequence timeout '+ms)),ms))])''',dict(path=path,ms=510000 if sample else 1080000))
  print('captured',view,len(r),flush=True)
  assert len(r)==len(path) and not errors,errors
  for j,(step,x) in enumerate(zip(path,r)):
   assert x['step']==j and x['tag']==step['tag'] and x['plane']==step['plane']
   img=base64.b64decode(x.pop('image').split(',',1)[1],validate=True)
   assert img.startswith(b'\x89PNG')
   name=f'{view}-{j:02}-{step["tag"]}.png'
   (out/name).write_bytes(img)
   rows.append(dict(view=view,file=name,sha256=H(img),**x))
  (out/'frames.json').write_text(json.dumps(rows,indent=2)+'\n')
  page.close()
 b.close()

def load(r):
 return Image.open(out/r['file']).convert('RGB')
views=sorted({r['view'] for r in rows})
details={}
for view in views:
 run=[r for r in rows if r['view']==view]
 forward=[r for r in run if r['tag']=='checked-forward']
 backward=[r for r in run if r['tag']=='checked-backward']
 assert [r['plane'] for r in forward]==directions==[r['plane'] for r in backward[::-1]]
 assert all(a['ts']<b['ts'] for a,b in zip(run,run[1:]))
 assert all(r['moving'] and r['backVisible'] and len(r['otherMuscles'])>=2 and not r['pose']['diag']['suppressed'] and not r['pose']['diag']['enabled'] for r in run)
 for a,b in zip(forward,backward[::-1]):
  assert a['bones']==b['bones'] and a['otherMuscles']==b['otherMuscles'],(view,a['plane'])
  assert load(a).tobytes()==load(b).tobytes(),(view,a['plane'],'direction dependent contour')
 for q in [65,65.5,66]:
  base=[r for r in run if r['plane']==q and not r['useCandidate']]
  a=next(r for r in forward if r['plane']==q)
  assert len(base)==2 and all(r['bones']==a['bones'] for r in base)
  assert load(base[0]).tobytes()==load(base[1]).tobytes()
  assert ImageChops.difference(load(base[0]),load(a)).getbbox() is not None
 for r in run:
  if r['tag'].startswith('outside-'):
   base=next(x for x in run if x['plane']==r['plane'] and not x['useCandidate'])
   assert r['pose']['observed'] is None and r['pose']['ordinaryTrapDrawn'] and r['bones']==base['bones']
   assert load(r).tobytes()==load(base).tobytes()
 def delta(a,b):
  x=np.abs(np.asarray(load(a),dtype=np.int16)-np.asarray(load(b),dtype=np.int16))
  return int((x.max(axis=2)>20).sum())
 diffs=[delta(a,b) for a,b in zip(forward,forward[1:])]
 details[view]={'adjacentChangedPixelsAbove20':diffs,'poses':len(forward),
    'peakAdjacentPixelCount':max(diffs),'matchedReciprocalPixels':True,'matchedOutsideToOrdinary':True}
 sheet=Image.new('RGB',(6*266,6*244),'white');pen=ImageDraw.Draw(sheet)
 for j,r in enumerate(forward):
  a=(j%6)*266;b=(j//6)*244
  pen.text((a+4,b+1),str(r['plane']),fill='black')
  sheet.paste(load(r).resize((265,227),Image.Resampling.LANCZOS),(a,b+15))
 sheet.save(out/f'{view}-forward-contact-sheet.jpg',quality=93)
(out/'summary.json').write_text(json.dumps(dict(scope='Test driver dispatches fractional slider input immediately before native queued pose flush in each animation-frame callback, then captures that normal draw. No touch gesture, timing performance, actual device, broader ROM or release claim.',engine=engine,coverage=('CI-nine-position-smoke' if sample else 'full-33-position-strip'),elevation=23,directions=directions,frames=len(rows),candidate=proof,materialSha256=SOURCE_SHA,views=details,releaseEligible=False),indent=2)+'\n')
print((out/'summary.json').read_text())
