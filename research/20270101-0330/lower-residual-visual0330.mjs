import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {createRequire} from 'node:module';const {webkit,chromium,devices}=createRequire(import.meta.url)('playwright');
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-alpha5-2130'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const original=b.toString(),orig=original.replace('attribute vec3 pos;attribute vec3 normal;','attribute vec3 pos;attribute vec3 qa1530Residual;attribute vec3 normal;').replace('W=wp.xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p;','W=(wp+model*vec4(qa1530Residual,0.0)).xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p+mvp*vec4(qa1530Residual,0.0);'),ix=orig.lastIndexOf('})();');assert(orig!==original);assert(ix>0);
const marked=orig.replace('uniform vec3 color;uniform float opacity;uniform float kind;','uniform float qa0130IdPass;uniform vec3 color;uniform float opacity;uniform float kind;').replace('gl_FragColor=vec4(rgb,opacity);','gl_FragColor=vec4(qa0130IdPass>0.5?color:rgb,opacity);');assert(marked!==orig);const idx=marked.lastIndexOf('})();');const html=marked.slice(0,idx)+['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js','research/20261230-1430/typed-upload-hook1430.js','research/20270101-0330/lower-residual-visual-hook0330.js','research/20270101-0130/visible-structure-hook0130.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+'\n'+marked.slice(idx);
const pd=path.resolve(process.env.QA_PAYLOAD||'../grid1400/actual-alpha5-2130'),payload=new Map(fs.readdirSync(pd).map(f=>[f,fs.readFileSync(pd+'/'+f)]));

const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){let b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Four measured broad angles of source-exact raw lower chart versus residual source-conforming LOD; diagnostic only. Ordinary browser diagnostic, not physical-device evidence; no release.',frames:[],rigSamples:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,executablePath:process.env.QA_CHROMIUM_PATH||'/usr/bin/chromium',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});

 report.uploads=await page.evaluate(()=>__qa1400.load());save();
 const close={target:[.25,1.12,.40],zoom:1.65,pitch:.075};const cases=[];
 for(const a of [30,60,90,171])for(const yaw of [0,315])for(const mode of ['raw'+a,'lod'+a])cases.push({a,yaw,mode});
 for(let i=0;i<cases.length;i++){
  const {a,yaw,mode}=cases[i];for(const pass of ['normal','identifier','return']){
   if(pass==='return'&&i!==0&&i!==1&&i!==4&&i!==5&&i!==8&&i!==9&&i!==12&&i!==13)continue;
   await page.evaluate(on=>__qa0130.set(on),pass==='identifier');
   const r=await page.evaluate(({a,yaw,mode,close})=>__qa1400.frame(a,yaw,mode,close),{a,yaw,mode,close});
   assert(r.fullPose.elev===a&&r.fullPose.plane===90&&r.visible.length===17&&r.capture.err===0&&!r.capture.software&&!r.capture.webgl2);
   assert.equal(r.guard,mode!=='stock');assert.equal(r.draws.length,mode==='stock'?0:1);if(mode!=='stock')assert.equal(r.draws[0].kind,'v59TrapLower');
   const n='visible-'+a+'-'+yaw+'-'+mode+'-'+pass;savePNG(n,r.capture);r.pass=pass;r.name=n;report.frames.push(r);save();console.log('ID',n,r.capture.sha)
  }
 }
 report.legend=await page.evaluate(()=>__qa0130.legend());assert(Object.keys(report.legend).some(k=>k.endsWith(':scapula')));assert(Object.keys(report.legend).some(k=>k.endsWith(':v59TrapLower')));
 for(const a of [30,60,90,171])for(const mode of ['raw'+a,'lod'+a]){const x=report.frames.find(x=>x.name==='visible-'+a+'-0-'+mode+'-normal');const y=report.frames.find(x=>x.name==='visible-'+a+'-0-'+mode+'-return');assert.equal(x.capture.sha,y.capture.sha)}
 report.complete=report.frames.length===40&&!report.errors.length;save();assert(report.complete)
}finally{save();if(browser)await browser.close();server.close()}
