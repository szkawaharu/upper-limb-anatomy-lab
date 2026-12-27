import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve('test-results/v077-mesh-gesture-0830'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/upper-limb-atlas');fs.mkdirSync(OUT,{recursive:true});
const H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');
const original=b.toString(),at=original.lastIndexOf('})();');assert(at>0);
const hook=fs.readFileSync('research/mesh-pack-0830-v077.js','utf8')+"\n// Trusted pointer test using the app's original picker and camera projection.\nwindow.__qa83.prepareGesture=function(mode){\n this.mode(mode);$('v572Quality').value='auto';setEdgeWorkspace(true);if(v56Side!=='left')v56ChooseSide('left');\n for(const m of V60_ALL)$(m.id).checked=true;for(const k of ['v56Back','deltoid','scapularMuscles','muscles','v56Both','rib'])$(k).checked=true;\n $('cuffOnly').checked=false;$('v62Mode').value='common';medicalFocus=null;\n for(const [k,v]of Object.entries({elev:0,plane:90,axial:0,elbow:0,pronation:0,wristFlex:0,fingerCurl:0})){$(k).step='any';$(k).value=String(v)}\n $('cameraAuto').checked=false;$('v572Fit').checked=false;$('v58Drag2D').checked=true;$('directJointChoice').value='auto';if(!grabMode)$('grabModeToggle').click();\n v572Moving=false;v572Pending=false;update();state.yaw=2.4504422698000385;state.pitch=.1;state.target=[-.02525276088939632,-1.7834504135985016,-.37325138310752354];state.zoom=7.02;\n render();gl.finish();const r=canvas.getBoundingClientRect(),x=r.left+241.13467698303992,y=r.top+68,hit=v621Pick(x,y,false);return {x,y,rect:[r.left,r.top,r.width,r.height],hit};\n};\nwindow.__qa83.gestureRows=()=>qa83Rows.slice();\nwindow.__qa83.gestureState=()=>({elev:settings.elev,requested:+$('elev').value,plane:settings.plane,moving:v572Moving,field:directDrag?.field||null,side:v56Side,last:qa83Last});\n";const html=original.slice(0,at)+hook+'\n'+original.slice(at);
const atlasExpected=new Map();for(const m of original.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-runtime.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});

const report={scope:'Real ordinary WebKit1 iPhone-equivalent, trusted canvas pointer swipe with original full model and exact CPU normal/packing candidate. No physical touch proof or product release.',motion:[],errors:[],atlasFallback:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2));
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));browser=await webkit.launch({headless:true});const c=await browser.newContext(devices['iPhone 13']),page=await c.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error('PAGEERROR',String(e))});
 const fallback=new Map();await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{let b;if(fs.existsSync(file))b=fs.readFileSync(file);else{
 if(!fallback.has(name))fallback.set(name,(async()=>{const u='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/'+encodeURIComponent(name);let r;for(let i=0;i<3;i++){try{r=await fetch(u,{signal:AbortSignal.timeout(30000)});if(r.ok)break}catch{}}if(!r?.ok)throw Error('source missing '+name);let a=Buffer.from(await r.arrayBuffer());assert(a.length>=84&&a.length===84+50*a.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(a),atlasExpected.get(name));report.atlasFallback.push({name,sha:G(a)});return a})());b=await fallback.get(name)}
 assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-runtime.html',{waitUntil:'domcontentloaded',timeout:120000});

 const ready=()=>page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});try{await ready()}catch(e){report.startupRetry=String(e);save();await page.reload({waitUntil:'domcontentloaded',timeout:90000});await ready()}
 report.ready=await page.evaluate(()=>__qa83.status());assert(!report.ready.software);console.log('READY',report.ready);

 const trials=[['base',63,16],['fast',63,16],['fast',63,16],['base',63,16],['base',40,16],['fast',40,16]];
 for(const [i,[mode,distance,delay]]of trials.entries()){
  const p=await page.evaluate(m=>__qa83.prepareGesture(m),mode);assert.equal(p.hit?.field,'elev');assert.equal(p.hit?.side,'left');
  await page.mouse.move(p.x,p.y);await page.evaluate(m=>__qa83.mode(m),mode);let t=Date.now();
  await page.mouse.down();const steps=[];
  for(let k=1;k<=8;k++){await page.mouse.move(p.x,p.y-distance*k/8);if(delay)await page.waitForTimeout(delay);steps.push(await page.evaluate(()=>__qa83.gestureState()))}
  const release=Date.now();await page.mouse.up();await page.waitForFunction(()=>{const s=__qa83.gestureState();return !s.moving&&s.elev===180&&s.requested===180},{},{timeout:60000});const end=Date.now();
  const frames=await page.evaluate(()=>__qa83.gestureRows()),final=await page.evaluate(()=>__qa83.capture());const png='gesture-'+i+'-'+mode+'-'+distance+'.png';fs.writeFileSync(path.join(OUT,png),Buffer.from(final.png.split(',')[1],'base64'));delete final.png;
  const moving=frames.filter(f=>f.moving),distinct=new Set(moving.map(f=>f.angle)).size,first=moving[0]?.angle??null;
  report.motion.push({i,mode,distance,delay,p,steps,frames,elapsedMs:end-t,settleMs:end-release,movingFrames:moving.length,distinctAngles:distinct,firstAngle:first,final,png});save();console.log('GESTURE',mode,distance,end-t,distinct,first,final.sha,final.totals);
  assert(final.err===0&&final.pose===180&&final.requested===180&&final.visible.length===17&&!final.auto);
 }
 report.complete=report.motion.length===trials.length&&report.motion.every(x=>x.final.sha===report.motion[0].final.sha)&&report.errors.length===0;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}

