import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {createRequire} from 'node:module';const {webkit,chromium,devices}=createRequire(import.meta.url)('playwright');
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-alpha5-2130'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const original=b.toString(),orig=original.replace('attribute vec3 pos;attribute vec3 normal;','attribute vec3 pos;attribute vec3 qa1530Residual;attribute vec3 normal;').replace('W=wp.xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p;','W=(wp+model*vec4(qa1530Residual,0.0)).xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p+mvp*vec4(qa1530Residual,0.0);'),ix=orig.lastIndexOf('})();');assert(orig!==original);assert(ix>0);
const marked=orig.replace('uniform vec3 color;uniform float opacity;uniform float kind;','uniform float qa0130IdPass;uniform vec3 color;uniform float opacity;uniform float kind;').replace('gl_FragColor=vec4(rgb,opacity);','gl_FragColor=vec4(qa0130IdPass>0.5?color:rgb,opacity);');assert(marked!==orig);const idx=marked.lastIndexOf('})();');let hooks=['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js','research/20261230-1430/typed-upload-hook1430.js','research/20270101-0600/middle-visible-hook0600.js','research/20270101-0130/visible-structure-hook0130.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n');

hooks=hooks.replace("['base135','gap135','clear135'].includes(qt1400Mode)","['upper135','upper-middle135','three-traps135','clear135'].includes(qt1400Mode)");
hooks=hooks.replace("const qaMode=spec.id==='v59TrapMiddle'&&qt1400Mode==='clear135'?'middle-clear135':['v59TrapUpper','v59TrapMiddle','v59TrapLower'].includes(spec.id)?'raw135':['v60DeltMid','v60DeltPost'].includes(spec.id)?'pose-135':'stock';",`
 const chosen=qt1400Mode==='upper135'?['v59TrapUpper']:qt1400Mode==='upper-middle135'?['v59TrapUpper','v59TrapMiddle']:qt1400Mode==='three-traps135'?['v59TrapUpper','v59TrapMiddle','v59TrapLower']:qt1400Mode==='clear135'?['v59TrapUpper','v59TrapMiddle','v59TrapLower','v60DeltMid','v60DeltPost']:[];
 const qaMode=!chosen.includes(spec.id)?'stock':spec.id==='v59TrapMiddle'?'middle-clear135':['v59TrapUpper','v59TrapLower'].includes(spec.id)?'raw135':'pose-135';`);
hooks=hooks.replace('return {sha,err,w:canvas.width,h:canvas.height,png,js,finish,','const chunks=[];for(let i=0;i<raw.length;i+=30000)chunks.push(String.fromCharCode(...raw.subarray(i,i+30000)));return {sha,raw64:btoa(chunks.join("")),err,w:canvas.width,h:canvas.height,png,js,finish,');
assert(hooks.includes("const chosen=qt1400Mode")&&hooks.includes("raw64:btoa")&&hooks.includes("'three-traps135'"));const html=marked.slice(0,idx)+hooks+'\n'+marked.slice(idx);

const pd=path.resolve(process.env.QA_PAYLOAD||'../grid1400/actual-alpha5-2130'),payload=new Map(fs.readdirSync(pd).map(f=>[f,fs.readFileSync(pd+'/'+f)]));

const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){let b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Measured135 same 17-muscle body incremental comparison: stock, upper only, upper plus D3 middle, three traps, prior five-muscle diagnostic. Not new source shape or device/release/clinical claim.',frames:[],rigSamples:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{const raw=Buffer.from(x.raw64,'base64');assert.equal(H(raw),x.sha);assert.equal(raw.length,x.w*x.h*4);fs.writeFileSync(path.join(OUT,n+'.rgba'),raw);fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;delete x.raw64;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,executablePath:process.env.QA_CHROMIUM_PATH||'/usr/bin/chromium',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});


 report.uploads=await page.evaluate(()=>__qa1400.load());save();
 const close={target:[.84391375,1.88301677,.36147245],zoom:.80,pitch:.075},modes=['stock','upper135','upper-middle135','three-traps135','clear135'],sets=[[],['v59TrapUpper'],['v59TrapUpper','v59TrapMiddle'],['v59TrapUpper','v59TrapMiddle','v59TrapLower'],['v59TrapUpper','v59TrapMiddle','v59TrapLower','v60DeltMid','v60DeltPost']];
 const yaws=(process.env.QA_YAWS||'45,90').split(',').map(Number);assert(yaws.every(y=>[0,45,90,315].includes(y)));
 for(const yaw of yaws){let ref;for(const mode of modes){for(const pass of ['normal','identifier']){
  await page.evaluate(on=>__qa0130.set(on),pass==='identifier');
  const r=await page.evaluate(({yaw,mode,close})=>__qa1400.frame(135,yaw,mode,close),{yaw,mode,close});const want=sets[modes.indexOf(mode)];
  assert(r.fullPose.elev===135&&r.fullPose.plane===90&&r.visible.length===17&&r.capture.err===0&&!r.capture.software&&!r.capture.webgl2);assert.equal(r.guard,mode!=='stock');assert.deepEqual(r.draws.map(x=>x.kind).sort(),want.slice().sort());
  if(!ref)ref=r;else for(const key of ['camera','bones','fullPose','visible'])assert.deepEqual(r[key],ref[key]);
  const n='shoulder-'+yaw+'-'+mode+'-'+pass;savePNG(n,r.capture);r.pass=pass;r.name=n;report.frames.push(r);report.legend=await page.evaluate(()=>__qa0130.legend());save();console.log(n,r.capture.sha);
 }}const ret=await page.evaluate(({yaw,close})=>{__qa0130.set(false);return __qa1400.frame(135,yaw,'upper-middle135',close)},{yaw,close});
 assert.equal(ret.capture.sha,report.frames.find(x=>x.name==='shoulder-'+yaw+'-upper-middle135-normal').capture.sha);savePNG('shoulder-'+yaw+'-upper-middle135-return',ret.capture);ret.pass='return';ret.name='shoulder-'+yaw+'-upper-middle135-return';report.frames.push(ret);save();}
 report.complete=report.frames.length===yaws.length*11&&!report.errors.length;save();assert(report.complete);

}finally{save();if(browser)await browser.close();server.close()}
