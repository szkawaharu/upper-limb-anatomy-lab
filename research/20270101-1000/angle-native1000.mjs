import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {createRequire} from 'node:module';const {webkit,chromium,devices}=createRequire(import.meta.url)('playwright');
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-alpha5-2130'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const original=b.toString(),orig=original.replace('attribute vec3 pos;attribute vec3 normal;','attribute vec3 pos;attribute vec3 qa1530Residual;attribute vec3 normal;').replace('W=wp.xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p;','W=(wp+model*vec4(qa1530Residual,0.0)).xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p+mvp*vec4(qa1530Residual,0.0);'),ix=orig.lastIndexOf('})();');assert(orig!==original);assert(ix>0);
const linear=orig.replace('varying vec3 N;varying vec3 W;','uniform float qa1000LinearNormal;varying vec3 N;varying vec3 W;').replace('N=normalize(mat3(model)*n);','N=qa1000LinearNormal>0.5?mat3(model)*n:normalize(mat3(model)*n);');assert(linear!==orig&&linear.includes('N=qa1000LinearNormal'));const marked=linear.replace('uniform vec3 color;uniform float opacity;uniform float kind;','uniform float qa0130IdPass;uniform vec3 color;uniform float opacity;uniform float kind;').replace('gl_FragColor=vec4(rgb,opacity);','gl_FragColor=vec4(qa0130IdPass>0.5?color:rgb,opacity);');assert(marked!==orig);const idx=marked.lastIndexOf('})();');let hooks=['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js','research/20261230-1430/typed-upload-hook1430.js','research/20270101-0600/middle-visible-hook0600.js','research/20270101-0130/visible-structure-hook0130.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n');

hooks=hooks.replace("['base135','gap135','clear135'].includes(qt1400Mode)","['full-area','full-angle','full-coherent','sparse-area','sparse-angle','sparse-coherent'].includes(qt1400Mode)");
hooks=hooks.replace("const qaMode=spec.id==='v59TrapMiddle'&&qt1400Mode==='clear135'?'middle-clear135':['v59TrapUpper','v59TrapMiddle','v59TrapLower'].includes(spec.id)?'raw135':['v60DeltMid','v60DeltPost'].includes(spec.id)?'pose-135':'stock';",`const upperMode=({'full-area':'lip100135','full-angle':'lip100135-angle','full-coherent':'lip100135-coherent','sparse-area':'sparse135','sparse-angle':'sparse135-angle','sparse-coherent':'sparse135-coherent'})[qt1400Mode];const qaMode=spec.id==='v59TrapUpper'?upperMode:'stock';`);
hooks=hooks.replace('return {sha,err,w:canvas.width,h:canvas.height,png,js,finish,','const chunks=[];for(let i=0;i<raw.length;i+=30000)chunks.push(String.fromCharCode(...raw.subarray(i,i+30000)));return {sha,raw64:btoa(chunks.join("")),err,w:canvas.width,h:canvas.height,png,js,finish,');
hooks=hooks.replace("gl.useProgram(program);drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1);qt1400Draws.push({kind:spec.id,mode:qt1400Mode,indexCount:g.count});", `gl.useProgram(program);const lin=gl.getUniformLocation(program,'qa1000LinearNormal');if(!lin)throw Error('linear normal uniform missing');const enabled=qt1400Mode.endsWith('-coherent');gl.uniform1f(lin,enabled?1:0);const actual=gl.getUniform(program,lin);if(actual!==Number(enabled))throw Error('linear normal uniform mismatch');try{drawPart(g,ID,OR,highlightColor(spec.id,[.67,.26,.30]),1,1)}finally{gl.uniform1f(lin,0)}qt1400Draws.push({kind:spec.id,mode:qt1400Mode,indexCount:g.count,linearNormal:actual});`);
hooks+=`
// Corner-angle normals are invariant to splitting a coplanar corner.
// Measured pose shading diagnostic only; no vertex changes, no production hook.
function qa1000AngleNormal(P,F,raw,norm){
 raw.fill(0);
 for(let i=0;i<F.length;i+=3){
  const a=F[i]*3,b=F[i+1]*3,c=F[i+2]*3;
  const ux=P[b]-P[a],uy=P[b+1]-P[a+1],uz=P[b+2]-P[a+2],vx=P[c]-P[a],vy=P[c+1]-P[a+1],vz=P[c+2]-P[a+2];
  const wx=P[c]-P[b],wy=P[c+1]-P[b+1],wz=P[c+2]-P[b+2];
  const x=uy*vz-uz*vy,y=uz*vx-ux*vz,z=ux*vy-uy*vx,L=Math.hypot(x,y,z);
  if(!L)throw Error('degenerate face');
  const A=Math.atan2(L,ux*vx+uy*vy+uz*vz)/L,B=Math.atan2(L,-ux*wx-uy*wy-uz*wz)/L,C=Math.atan2(L,vx*wx+vy*wy+vz*wz)/L;
  raw[a]+=x*A;raw[a+1]+=y*A;raw[a+2]+=z*A;raw[b]+=x*B;raw[b+1]+=y*B;raw[b+2]+=z*B;raw[c]+=x*C;raw[c+1]+=y*C;raw[c+2]+=z*C;
 }
 for(let i=0;i<raw.length;i+=3){let x=raw[i],y=raw[i+1],z=raw[i+2],k=1/(Math.hypot(x,y,z)||1);norm[i]=x*k;norm[i+1]=y*k;norm[i+2]=z*k}
 return norm;
}
window.__qa1000={async normals(){
 const result=[];
 for(const row of qt1400Manifest.rows.filter(r=>r.angleWeighted)){
  const hi=new Float32Array(await(await fetch('/payload/'+row.hi)).arrayBuffer()),lo=new Float32Array(await(await fetch('/payload/'+row.lo)).arrayBuffer()),F=new Uint32Array(await(await fetch('/payload/'+row.f)).arrayBuffer()),expected=new Float32Array(await(await fetch('/payload/'+row.normal)).arrayBuffer());
  if(await sha1730(expected)!==row.normalSHA)throw Error('angle expected identity');
  const Z=new Float64Array(hi.length),raw=new Float64Array(hi.length),n=new Float32Array(hi.length);for(let i=0;i<Z.length;i++)Z[i]=hi[i]+lo[i];
  let t=performance.now();const calc=qa1000AngleNormal(Z,F,raw,n),initialAngleMs=performance.now()-t,firstSHA=await sha1730(calc);let max=0;
  for(let i=0;i<n.length;i++)max=Math.max(max,Math.abs(expected[i]-calc[i]));if(max>1e-6)throw Error('independent angle normal mismatch '+max);
  const samples=[];qa1430Raw=new Float64Array(Z.length);qa1430Normals=new Float32Array(Z.length);
  for(let i=0;i<12;i++){
   for(const mode of (i%2?['angle','area']:['area','angle'])){
    t=performance.now();if(mode==='angle')qa1000AngleNormal(Z,F,raw,n);else qa1430TypedNormal(Z,F);let ms=performance.now()-t;if(i>=3)samples.push({round:i,mode,ms});
   }
  }
  if(await sha1730(n)!==firstSHA)throw Error('repeat angle mismatch');
  result.push({mode:row.mode,maxComponentDelta:max,independentSHA:await sha1730(n),providedSHA:row.normalSHA,initialAngleMs,samples});
 }
 return result;
}};
`;
assert(hooks.includes("const upperMode=")&&hooks.includes("raw64:btoa")&&hooks.includes("qa1000AngleNormal")&&hooks.includes("linearNormal:actual"));const html=marked.slice(0,idx)+hooks+'\n'+marked.slice(idx);

const pd=path.resolve(process.env.QA_PAYLOAD||'../grid1400/actual-alpha5-2130'),payload=new Map(fs.readdirSync(pd).map(f=>[f,fs.readFileSync(pd+'/'+f)]));

const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){let b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Measured135 same body: exact full/sparse geometry, area/angle weighted normals. Shading diagnostic only, no clinical/device release.',frames:[],rigSamples:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{const raw=Buffer.from(x.raw64,'base64');assert.equal(H(raw),x.sha);assert.equal(raw.length,x.w*x.h*4);fs.writeFileSync(path.join(OUT,n+'.rgba'),raw);fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;delete x.raw64;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,...(process.env.QA_CHROMIUM_PATH?{executablePath:process.env.QA_CHROMIUM_PATH}:{}),args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});


 report.uploads=await page.evaluate(()=>__qa1400.load());report.independentNormals=await page.evaluate(()=>__qa1000.normals());save();
 const close={target:[.84391375,1.88301677,.36147245],zoom:.80,pitch:.075},modes=['full-area','full-angle','full-coherent','sparse-area','sparse-angle','sparse-coherent'],sets=modes.map(()=>['v59TrapUpper']);
 const yaws=(process.env.QA_YAWS||'45,90').split(',').map(Number);assert(yaws.every(y=>[0,45,90,315].includes(y)));
 for(const yaw of yaws){let ref;for(const mode of modes){for(const pass of ['normal','identifier']){
  await page.evaluate(on=>__qa0130.set(on),pass==='identifier');
  const r=await page.evaluate(({yaw,mode,close})=>__qa1400.frame(135,yaw,mode,close),{yaw,mode,close});const want=sets[modes.indexOf(mode)];
  assert(r.fullPose.elev===135&&r.fullPose.plane===90&&r.visible.length===17&&r.capture.err===0&&!r.capture.software&&!r.capture.webgl2);assert(r.guard);assert.deepEqual(r.draws.map(x=>x.kind).sort(),want.slice().sort());assert(r.draws[0].linearNormal===Number(mode.endsWith('-coherent')));
  if(!ref)ref=r;else for(const key of ['camera','bones','fullPose','visible'])assert.deepEqual(r[key],ref[key]);
  const n='lip-'+yaw+'-'+mode+'-'+pass;savePNG(n,r.capture);r.pass=pass;r.name=n;report.frames.push(r);report.legend=await page.evaluate(()=>__qa0130.legend());save();console.log(n,r.capture.sha);
 }}const ret=await page.evaluate(({yaw,close})=>{__qa0130.set(false);return __qa1400.frame(135,yaw,'full-coherent',close)},{yaw,close});
 assert.equal(ret.capture.sha,report.frames.find(x=>x.name==='lip-'+yaw+'-full-coherent-normal').capture.sha);savePNG('lip-'+yaw+'-full-coherent-return',ret.capture);ret.pass='return';ret.name='lip-'+yaw+'-full-coherent-return';report.frames.push(ret);save();}
 report.browser=local?'chromium':'webkit';report.complete=report.frames.length===yaws.length*13&&!report.errors.length;save();assert(report.complete);

}finally{save();if(browser)await browser.close();server.close()}
