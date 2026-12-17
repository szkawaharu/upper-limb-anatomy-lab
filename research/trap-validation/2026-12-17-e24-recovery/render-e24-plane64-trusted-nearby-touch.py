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
root=Path.cwd(); out=root/'e24-plane64-trusted-nearby-touch';out.mkdir(exist_ok=True)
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
import re,sys
folder=Path('e24-plane64-candidate')
baseline='--baseline' in sys.argv
if baseline:out=root/'e24-recovery-ordinary-baseline-pinned';out.mkdir(exist_ok=True)
def pack(a):return base64.b64encode(np.ascontiguousarray(a,dtype='<f8').tobytes()).decode()
shapeFaces={'closed':closedfaces.reshape(-1).tolist()}
vertices={}
proof=None
if not baseline:
 cert=folder/'independent'/'summary.json'
 rec=json.loads(cert.read_text())
 assert rec['allThreeGeometryChecksPassed'] and not rec['releaseEligible']
 qp=folder/'path.npz';assert digest(qp)==rec['pathSha256']
 with np.load(qp,allow_pickle=False) as q:
  np.testing.assert_array_equal(q['sourceFaces'],closedfaces)
  vertices['closed:24,64']=pack(q['nodes'][-1]*scale+c)
 strip=Path('cross-e23-plane65to66-projected.npz')
 assert digest(strip)=='06976e18854acfe15b027e21d569defa97eec79e0b57cb92c16a632a74619d31'
 with np.load(strip,allow_pickle=False) as q:
  np.testing.assert_array_equal(q['sourceFaces'],closedfaces)
  vertices['closed:23,66']=pack(q['nodes'][-1]*scale+c)
 proof=H(('e24-plane64 trusted native|'+digest(cert)).encode())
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
  window.__pilotActive=step.source!=='ordinary';window.__directionSource=step.source;
  window.__pilotObserved=null;window.__regularTrapDrawn=false;__directionMuscles.clear();
  p.value=String(step.plane);
  if(Number(p.value)!==step.plane){__directionCapture=null;reject(Error('rounded fractional plane'));return;}
  __directionCapture=()=>{
   if(settings.elev!==23||settings.plane!==step.plane){__directionCapture=null;reject(Error('stale rendered pose '+settings.elev+','+settings.plane));return;}
   const r=window.__pilotRead();
   if(r.diag.enabled||r.diag.suppressed||(!$('v56Back').checked)||__directionMuscles.size<2||!$('muscles').checked||!v572Moving){
    __directionCapture=null;reject(Error('unexpected renderer state '+JSON.stringify({r,moving:v572Moving,muscles:[...__directionMuscles]})));return;
   }
   const predicted=step.source!=='ordinary';
   if(predicted?(!r.diag.rendered||r.observed?.key!==(step.source+':23,'+step.plane)||r.ordinaryTrapDrawn):(!r.ordinaryTrapDrawn||r.observed!==null)){
    __directionCapture=null;reject(Error('wrong rendered muscle '+JSON.stringify(r)));return;
   }
   // Capture after the real draw in the same animation frame before the GL buffer is cleared.
   const w=canvas.width,h=canvas.height;
   ctx.drawImage(canvas,320*w/1170,360*h/1992,530*w/1170,455*h/1992,0,0,530,455);
   records.push({step:cursor,tag:step.tag,plane:step.plane,source:step.source,
    pose:r,ts:performance.now(),moving:v572Moving,backVisible:$('v56Back').checked,otherMuscles:[...__directionMuscles].sort(),framebuffer:[w,h],bones:window.__dualBones(),
    image:img.toDataURL('image/png')});
   cursor++;if(cursor%8===0)console.log('direction frame '+cursor+'/'+path.length);
   __directionCapture=null;__directionBeforeFrame=next;
  };
  p.dispatchEvent(new Event('input',{bubbles:true}));
 }
 __directionBeforeFrame=next;
});

window.__route={events:[],at24:false};
window.__routeRender=()=>new Promise(r=>{request();requestAnimationFrame(()=>requestAnimationFrame(r));});
for(const type of ['pointerdown','pointermove','pointerup','pointercancel'])canvas.addEventListener(type,e=>
 window.__route.events.push({type:e.type,trusted:e.isTrusted,kind:e.pointerType,x:e.clientX,y:e.clientY}));
window.__routePick=xy=>({picked:v621Pick(...xy),canvas:document.elementFromPoint(...xy)===canvas,both:$('v56Both').checked,twoAxis:$('v58Drag2D').checked});
window.__routeRead=()=>({pose:window.__pilotRead(),bones:window.__dualBones(),drag:directDrag&&{side:directDrag.side,field:directDrag.field}});
window.__dualBones=()=>Object.fromEntries(['clavicle','scapula','humerus'].map(name=>[name,v58Anchor(name)]));
const __pilotGPU=new Map();
window.__pilotActive=false;
window.__pilotObserved=null;
window.__regularTrapDrawn=false;
window.__pilotCamera=c=>{state.zoom=c.zoom;state.target=c.target;state.yaw=c.yaw;state.pitch=c.pitch;autoFit=false;request();};
window.__pilotSet=(arg)=>{
 window.__pilotActive=arg.candidate;window.__directionSource='closed';
 window.__pilotObserved=null;
 window.__regularTrapDrawn=false;
 const enabled=$('normalTrapEnable');
 if(enabled.checked!==arg.preview){enabled.checked=arg.preview;enabled.dispatchEvent(new Event('change',{bubbles:true}));}
 for(const [k,v] of [['elev',arg.elev],['plane',arg.plane]])$(k).value=String(v);
 update();
 request();
};
window.__pilotRead=()=>({rightOtherMuscles:[...__directionMuscles].sort(),elev:settings.elev,plane:settings.plane,axial:settings.axial,diag:window.__labNormalTrapReference(),observed:window.__pilotObserved,ordinaryTrapDrawn:window.__regularTrapDrawn});
function __pilotAt(side){
 if(settings.elev===24&&!window.__route.at24)return null;
 if(!window.__pilotActive||side!=='right'||$('normalTrapEnable').checked||!realReady||SOFTWARE||!settings.sync||
    settings.axial!==0||v73NeckAngleValue()!==0||!Object.hasOwn(__pilotData.vertices,window.__directionSource+':'+settings.elev+','+settings.plane))return null;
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
 for a in (
  "'https://cdn.jsdelivr.net/gh/Kevin-Mattheus-Moerman/BodyParts3D@2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/'",
  "'https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/'",
  "'https://cdn.jsdelivr.net/gh/Kevin-Mattheus-Moerman/BodyParts3D@'+V57_SOURCE+'/assets/BodyParts3D_data/stl/'",
  "'https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/'+V57_SOURCE+'/assets/BodyParts3D_data/stl/'",
 ):
  source=replace(source,a,"'/__trusted_atlas/'")
 source=replace(source,'function v77TrapSuppress(spec,side){',probe+'\nfunction v77TrapSuppress(spec,side){')
 source=replace(source,'function frame(){v572FlushPose();','function frame(){if(__directionBeforeFrame)__directionBeforeFrame();v572FlushPose();')
 source=replace(source,'if(dirty){dirty=false;render()}','if(dirty){dirty=false;window.__pilotObserved=null;window.__regularTrapDrawn=false;render()}')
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
assetRoots=[root/'corridor-shadow-atlas',root/'e24-recovery-cervical-atlas']
assets={}
for atl in assetRoots:
 for a,sha in json.loads((atl/'manifest.json').read_text()).items():
  assert re.fullmatch(r'(?:FMA|BP)[0-9]+\.stl',a) and digest(atl/a)==sha
  if a in assets:assert digest(assets[a])==sha
  assets[a]=atl/a
for f0 in ('index.html','anatomy/cervical-data.js'):
 assert set(re.findall(r'(?:FMA|BP)\d+\.stl',(preview/f0).read_text())).issubset(assets)
class Silent(SimpleHTTPRequestHandler):
 def log_message(self,*a):pass
 def translate_path(self,path):
  mm=re.fullmatch(r'/__trusted_atlas/((?:FMA|BP)[0-9]+\.stl)',path)
  if mm and mm[1] in assets:return str(assets[mm[1]])
  return super().translate_path(path)
server=ThreadingHTTPServer(('127.0.0.1',0),partial(Silent,directory=preview))
Thread(target=server.serve_forever,daemon=True).start()
url=f'http://127.0.0.1:{server.server_port}/'
rows=[]
# Trusted pointer locations are from the earlier both-arm tests, not guessed in this pass.
assert not baseline
cam=dict(zoom=5.4,target=[0.42250482466785355,0.766213820445925,0.00496879356812166],yaw=0,pitch=.12)
xy=[115,301]
xs=[2,3,4,5,6,7,8,7,6,5,4,3,2,0]
plan=[(x,2 if x>=6 else 0) for x in xs]
allowed={'23,66','24,64'}
with sync_playwright() as pw:
 b=pw.chromium.launch(args=['--no-sandbox','--enable-unsafe-swiftshader','--use-gl=angle','--use-angle=swiftshader'])
 device=dict(pw.devices['iPhone 13']);device.pop('default_browser_type',None)
 page=b.new_page(**device);page.set_default_timeout(180000); errors=[]
 cdp=page.context.new_cdp_session(page)
 page.route(url,route_fn);page.on('pageerror',lambda e:(errors.append(str(e)),print('error',e,flush=True)))
 page.goto(url,wait_until='domcontentloaded')
 page.wait_for_function("typeof window.__routePick==='function'")
 page.locator('#v56Back').evaluate("e=>{e.checked=true;e.dispatchEvent(new Event('change',{bubbles:true}));}")
 page.wait_for_function("""()=>{const t=document.querySelector('#v58Status')?.textContent??'';return t.includes('取得済み')&&!t.includes('取得中')&&!t.includes('未取得')}""")
 page.wait_for_function("()=>{const a=window.__labCervicalV073();return a.skullParts===22&&a.neckMuscles===6&&!a.failed.length}")
 page.evaluate('''()=>{const e=document.getElementById('directJointChoice');e.value='elev';e.dispatchEvent(new Event('change',{bubbles:true}));const g=document.getElementById('edgeQuickGrab');if(g.getAttribute('aria-pressed')!=='true')g.click()}''')
 page.evaluate('c=>window.__pilotCamera(c)',cam)
 for mode in (False,True):
  page.evaluate('''mode=>{window.__route.at24=mode;window.__pilotSet({elev:23,plane:66,candidate:true,preview:false})}''',mode)
  page.wait_for_function('()=>!window.__labPerformance().moving')
  start=page.evaluate('window.__routeRead()')
  pick=page.evaluate('xy=>window.__routePick(xy)',xy)
  assert pick['picked']=={'side':'right','field':'elev'} and pick['canvas'] and pick['both'] and pick['twoAxis'],pick
  page.evaluate('window.__route.events.length=0')
  def send(t,q):
   cdp.send('Input.dispatchTouchEvent',dict(type=t,touchPoints=[] if q is None else [dict(x=q[0],y=q[1],id=1)]))
   page.evaluate('()=>window.__routeRender()')
  send('touchStart',xy); records=[]
  for j,d in enumerate(plan):
   send('touchMove',[xy[i]+d[i] for i in range(2)])
   r=page.evaluate('window.__routeRead()'); a=r['pose']
   k=f"{a['elev']},{a['plane']}"
   assert r['drag']=={'side':'right','field':'elev'} and k in allowed,(j,k,r)
   assert not a['diag']['enabled'] and not a['diag']['suppressed']
   if k=='23,66' or mode and k=='24,64':
    assert a['observed'] and a['observed']['key']=='closed:'+k and a['observed']['candidate']==proof and a['diag']['rendered'],(mode,j,k,a)
   else:assert a['observed'] is None and a['ordinaryTrapDrawn'],(mode,j,k,a)
   records.append(dict(key=k,readout=r))
  send('touchEnd',None);page.wait_for_function('()=>!window.__labPerformance().moving')
  last=page.evaluate('window.__routeRead()')
  assert last['drag'] is None and last['bones']==start['bones']
  events=page.evaluate('window.__route.events')
  assert len(events)==16 and [x['type'] for x in events]==['pointerdown']+['pointermove']*14+['pointerup']
  assert all(e['trusted'] and e['kind']=='touch' for e in events)
  rows.append(dict(mode=mode,readouts=records,events=events,returnMatches=True))
  (out/'frames.json').write_text(json.dumps(rows,indent=2)+'\n')
  print('candidate enabled for E24:',mode,'verified 16 trusted events',flush=True)
 assert not errors
 assert rows[0]['events']==rows[1]['events']
 assert all(a['readout']['bones']==c['readout']['bones'] and a['key']==c['key'] for a,c in zip(rows[0]['readouts'],rows[1]['readouts']))
 by=lambda z,k:sum(v['readout']['pose']['observed'] is None and v['key']==k for v in z['readouts'])
 outrec=dict(scope='Trusted Chromium touch input on both arms, checked render-branch readouts only; no live pixel or device claim. This verifies display selection at E24/P64 on one real browser touch input; not certification of the continuous diagonal between E23/P66 and E24/P64.',geometryReceipt=digest(cert),sameTrace=True,framesPerMode=14,candidateActiveFor='24,64',fallbackBeforeOnNewPose=by(rows[0],'24,64'),fallbackAfterOnNewPose=by(rows[1],'24,64'),renderSamplesAtNewPose=sum(v['key']=='24,64' for v in rows[1]['readouts']),releaseEligible=False)
 assert (outrec['fallbackBeforeOnNewPose'],outrec['fallbackAfterOnNewPose'],outrec['renderSamplesAtNewPose'])==(7,0,7)
 (out/'summary.json').write_text(json.dumps(outrec,indent=2)+'\n')
 print(json.dumps(outrec),flush=True)
 b.close()
