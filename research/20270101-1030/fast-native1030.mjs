import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {createRequire} from 'node:module';const {webkit,chromium,devices}=createRequire(import.meta.url)('playwright');
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-alpha5-2130'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const original=b.toString(),orig=original.replace('attribute vec3 pos;attribute vec3 normal;','attribute vec3 pos;attribute vec3 qa1530Residual;attribute vec3 normal;').replace('W=wp.xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p;','W=(wp+model*vec4(qa1530Residual,0.0)).xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p+mvp*vec4(qa1530Residual,0.0);'),ix=orig.lastIndexOf('})();');assert(orig!==original);assert(ix>0);
const linear=orig.replace('varying vec3 N;varying vec3 W;','uniform float qa1030LinearNormal;varying vec3 N;varying vec3 W;').replace('N=normalize(mat3(model)*n);','N=qa1030LinearNormal>0.5?mat3(model)*n:normalize(mat3(model)*n);');assert(linear!==orig&&linear.includes('N=qa1030LinearNormal'));const marked=linear.replace('uniform vec3 color;uniform float opacity;uniform float kind;','uniform float qa0130IdPass;uniform vec3 color;uniform float opacity;uniform float kind;').replace('gl_FragColor=vec4(rgb,opacity);','gl_FragColor=vec4(qa0130IdPass>0.5?color:rgb,opacity);');assert(marked!==orig);const idx=marked.lastIndexOf('})();');let hooks=['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js','research/20261230-1430/typed-upload-hook1430.js','research/20270101-0600/middle-visible-hook0600.js','research/20270101-0130/visible-structure-hook0130.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n');

hooks=hooks.replace("['base135','gap135','clear135'].includes(qt1400Mode)","['full-area','full-fast','sparse-area','sparse-fast'].includes(qt1400Mode)");
hooks=hooks.replace('&&p.elev===135&&','&&[134.5,134.75,135].includes(p.elev)&&');
hooks=hooks.replace("const qaMode=spec.id==='v59TrapMiddle'&&qt1400Mode==='clear135'?'middle-clear135':['v59TrapUpper','v59TrapMiddle','v59TrapLower'].includes(spec.id)?'raw135':['v60DeltMid','v60DeltPost'].includes(spec.id)?'pose-135':'stock';",`const upperMode=({'full-area':'lip100135','full-fast':'lip100135-fast','sparse-area':'sparse135','sparse-fast':'sparse135-fast'})[qt1400Mode];const qaMode=spec.id==='v59TrapUpper'?upperMode:'stock';`);
hooks=hooks.replace('return {sha,err,w:canvas.width,h:canvas.height,png,js,finish,','const chunks=[];for(let i=0;i<raw.length;i+=30000)chunks.push(String.fromCharCode(...raw.subarray(i,i+30000)));return {sha,raw64:btoa(chunks.join("")),err,w:canvas.width,h:canvas.height,png,js,finish,');
hooks=hooks.replace("gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qt1400Draws.push({kind:spec.id,mode:qt1400Mode,indexCount:g.count});", `gl.useProgram(program);const lin=gl.getUniformLocation(program,'qa1030LinearNormal');if(!lin)throw Error('linear normal uniform missing');const enabled=qt1400Mode.endsWith('-fast');gl.uniform1f(lin,enabled?1:0);const actual=gl.getUniform(program,lin);if(actual!==Number(enabled))throw Error('linear normal uniform mismatch');try{drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1)}finally{gl.uniform1f(lin,0)}qt1400Draws.push({kind:spec.id,mode:qt1400Mode,indexCount:g.count,linearNormal:actual});`);
hooks=hooks.replace('const receipts=[];',`const receipts=[];const bench=[];const b=qt1400Manifest.boundary;
 const fetchBoundary=async(k,T)=>{const x=new T(await(await fetch('/payload/'+b[k].file)).arrayBuffer());if(await sha1730(x)!==b[k].sha||x.byteLength!==b[k].bytes)throw Error('boundary identity '+k);return x};
 const ids=await fetchBoundary('ids',Uint32Array),corners=await fetchBoundary('corners',Uint32Array),weights=await fetchBoundary('weights',Float64Array);if(ids.length!==20||corners.length!==60||weights.length!==60||!corners.every(x=>x<159926))throw Error('boundary dimensions');
 const fast=N=>{for(let i=0;i<ids.length;i++){const a=corners[i*3]*3,b=corners[i*3+1]*3,c=corners[i*3+2]*3,q=ids[i]*3;for(let k=0;k<3;k++)N[q+k]=weights[i*3]*N[a+k]+weights[i*3+1]*N[b+k]+weights[i*3+2]*N[c+k]}return N};
`);
hooks=hooks.replace("const calculated=qa1430TypedNormal(Z,F).slice();const normal=row.normal?new Float32Array(await(await fetch('/payload/'+row.normal)).arrayBuffer()):calculated;const normalSHA=await sha1730(normal);",`
 const calcStart=performance.now(),calculated=qa1430TypedNormal(Z,F).slice(),initialNormalMs=performance.now()-calcStart;
 const im=row.mode.replace(/-fast$/,''),independent=new Float32Array(await(await fetch('/payload/'+im+'-independent-normal.bin')).arrayBuffer());
 if(await sha1730(independent)!==qt1400Manifest.independentNormalSHA[im]||independent.length!==calculated.length)throw Error('independent normal identity');
 let maxNormalDelta=0;for(let i=0;i<independent.length;i++)maxNormalDelta=Math.max(maxNormalDelta,Math.abs(independent[i]-calculated[i]));if(maxNormalDelta>1e-6)throw Error('independent normal mismatch');
 const expected=row.normal?new Float32Array(await(await fetch('/payload/'+row.normal)).arrayBuffer()):calculated;if(row.normal&&await sha1730(expected)!==row.normalSHA)throw Error('expected coherent normal hash');
 const normal=row.rebuildFast?fast(calculated):expected;let maxFastNormalDelta=0;if(row.rebuildFast)for(let i=0;i<normal.length;i++)maxFastNormalDelta=Math.max(maxFastNormalDelta,Math.abs(normal[i]-expected[i]));if(maxFastNormalDelta>1e-6)throw Error('fast normal mismatch');
 const normalSHA=await sha1730(normal);`);
hooks=hooks.replace("if(normal.length!==hi.length||row.normal&&normalSHA!==row.normalSHA)", "if(normal.length!==hi.length||row.normal&&!row.rebuildFast&&normalSHA!==row.normalSHA)");
hooks=hooks.replace('receipts.push({...row,actualNormalSHA:normalSHA,','bench.push({row,Z,F,hi,lo,normal,vbo,nbo,res,raw:new Float64Array(Z.length),scratch:new Float32Array(Z.length)});receipts.push({...row,maxNormalDelta,maxFastNormalDelta,initialNormalMs,actualNormalSHA:normalSHA,');
hooks=hooks.replace('}return receipts\n },',`}
const timing=[];const bb=bench.filter(x=>!x.row.normal||x.row.rebuildFast);
for(let i=0;i<24;i++){for(const b of(i%2?bb.slice().reverse():bb)){qa1430Raw=b.raw;qa1430Normals=b.scratch;let t=performance.now();const n=qa1430TypedNormal(b.Z,b.F);if(b.row.rebuildFast)fast(n);const normalMs=performance.now()-t;t=performance.now();
 for(const [buf,data]of[[b.vbo,b.hi],[b.nbo,n],[b.res,b.lo]]){gl.bindBuffer(gl.ARRAY_BUFFER,buf);gl.bufferSubData(gl.ARRAY_BUFFER,0,data)}
 const uploadSubmitMs=performance.now()-t;gl.finish();const uploadFinishMs=performance.now()-t;if(gl.getError())throw Error('benchmark upload');
 if(i>=4)timing.push({round:i,order:i%2,mode:b.row.mode,normalMs,uploadSubmitMs,uploadFinishMs,combinedMs:normalMs+uploadFinishMs,positionNormalResidualBytes:b.hi.byteLength+b.lo.byteLength+n.byteLength,indexBytes:b.F.byteLength});
}}
for(const b of bb)if(await sha1730(b.scratch)!==await sha1730(b.normal))throw Error('repeated normal mismatch');
return {receipts,timing,boundaryCount:ids.length}
 },`);
assert(hooks.includes("const upperMode=")&&hooks.includes("raw64:btoa")&&hooks.includes("maxFastNormalDelta")&&hooks.includes("positionNormalResidualBytes")&&hooks.includes("[134.5,134.75,135].includes(p.elev)"));const html=marked.slice(0,idx)+hooks+'\n'+marked.slice(idx);

const pd=path.resolve(process.env.QA_PAYLOAD||'../grid1400/actual-alpha5-2130'),payload=new Map(fs.readdirSync(pd).map(f=>[f,fs.readFileSync(pd+'/'+f)]));

const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){let b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Exact same body, full and sparse fast-coherent normal field, static browser buffer timing and three measured anchor render samples, not continuous-motion or physical-device qualification.',frames:[],rigSamples:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{const raw=Buffer.from(x.raw64,'base64');assert.equal(H(raw),x.sha);assert.equal(raw.length,x.w*x.h*4);fs.writeFileSync(path.join(OUT,n+'.rgba'),raw);fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;delete x.raw64;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,...(process.env.QA_CHROMIUM_PATH?{executablePath:process.env.QA_CHROMIUM_PATH}:{}),args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});


 const loaded=await page.evaluate(()=>__qa1400.load());report.uploads=loaded.receipts;report.timing=loaded.timing;report.boundaryCount=loaded.boundaryCount;assert.equal(loaded.boundaryCount,20);save();
 const close={target:[.84391375,1.88301677,.36147245],zoom:.80,pitch:.075},modes=['full-area','full-fast','sparse-area','sparse-fast'],sets=modes.map(()=>['v59TrapUpper']);
 const yaws=(process.env.QA_YAWS||'45,90').split(',').map(Number);assert(yaws.every(y=>[0,45,90,315].includes(y)));
 const anchorsOnly=process.env.QA_ANCHORS_ONLY==='1',skipAnchors=process.env.QA_SKIP_ANCHORS==='1';report.legend=await page.evaluate(()=>__qa0130.legend());
 for(const yaw of anchorsOnly?[]:yaws){let ref;for(const mode of modes){for(const pass of ['normal','identifier']){
  await page.evaluate(on=>__qa0130.set(on),pass==='identifier');
  const r=await page.evaluate(({yaw,mode,close})=>__qa1400.frame(135,yaw,mode,close),{yaw,mode,close});const want=sets[modes.indexOf(mode)];
  assert(r.fullPose.elev===135&&r.fullPose.plane===90&&r.visible.length===17&&r.capture.err===0&&!r.capture.software&&!r.capture.webgl2);assert(r.guard);assert(r.draws[0].linearNormal===Number(mode.endsWith('-fast')));assert.deepEqual(r.draws.map(x=>x.kind).sort(),want.slice().sort());
  if(!ref)ref=r;else for(const key of ['camera','bones','fullPose','visible'])assert.deepEqual(r[key],ref[key]);
  const n='lip-'+yaw+'-'+mode+'-'+pass;savePNG(n,r.capture);r.pass=pass;r.name=n;report.frames.push(r);report.legend=await page.evaluate(()=>__qa0130.legend());save();console.log(n,r.capture.sha);
 }}const ret=await page.evaluate(({yaw,close})=>{__qa0130.set(false);return __qa1400.frame(135,yaw,'full-fast',close)},{yaw,close});
 assert.equal(ret.capture.sha,report.frames.find(x=>x.name==='lip-'+yaw+'-full-fast-normal').capture.sha);savePNG('lip-'+yaw+'-full-fast-return',ret.capture);ret.pass='return';ret.name='lip-'+yaw+'-full-fast-return';report.frames.push(ret);save();}
 if(yaws.includes(0)&&!skipAnchors){
  report.anchorFrames=[];const rig=JSON.parse(payload.get('manifest.json')).rig,seen=new Map;
  // These are measured finite anchor samples through the ordinary native draw path.
  // No claim that arbitrary in-between positions or operation gesture was verified.
  for(const [index,angle]of [134.5,134.75,135,134.75,134.5].entries()){
   const r=await page.evaluate(({angle,close})=>{__qa0130.set(false);return __qa1400.frame(angle,0,'sparse-fast',close)},{angle,close});
   assert(r.guard&&r.draws.length===1&&r.draws[0].linearNormal===1&&r.fullPose.elev===angle&&r.visible.length===17&&!r.capture.software&&!r.capture.webgl2&&r.capture.err===0);for(const [name,b]of Object.entries(rig[String(angle)]))for(const [k,x]of Object.entries(b))for(const [i,v]of x.entries())assert(Math.abs(v-r.bones[name][k][i])<=1e-12);
   if(seen.has(angle))assert.equal(r.capture.sha,seen.get(angle));else seen.set(angle,r.capture.sha);
   const name='sample-'+index+'-'+angle;savePNG(name,r.capture);r.name=name;report.anchorFrames.push(r);save();
  }
 }
 report.browser=local?'chromium':'webkit';report.complete=report.frames.length===(anchorsOnly?0:yaws.length*9)&&!report.errors.length&&(!yaws.includes(0)||skipAnchors||report.anchorFrames.length===5);save();assert(report.complete);

}finally{save();if(browser)await browser.close();server.close()}
