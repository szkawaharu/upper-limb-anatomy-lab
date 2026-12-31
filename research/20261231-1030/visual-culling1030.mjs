import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,chromium,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-visual-culling1030'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const original=b.toString(),orig=original.replace('attribute vec3 pos;attribute vec3 normal;','attribute vec3 pos;attribute vec3 qa1530Residual;attribute vec3 normal;').replace('W=wp.xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p;','W=(wp+model*vec4(qa1530Residual,0.0)).xyz;N=normalize(mat3(model)*n);gl_Position=mvp*p+mvp*vec4(qa1530Residual,0.0);'),ix=orig.lastIndexOf('})();');assert(orig!==original);assert(ix>0);
const html=orig.slice(0,ix)+['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js','research/20261230-1100/neutral-display-hook1100.js','research/20261230-1430/typed-upload-hook1430.js','research/20261230-2000/actual-hook-93752000.js','research/20261231-1030/visual-culling-hook1030.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+'\n'+orig.slice(ix);
const pd=path.resolve(process.env.QA_PAYLOAD || '../grid1000/actual-display');const payload=new Map(fs.readdirSync(pd).map(f=>[f,fs.readFileSync(pd+'/'+f)])),manifest=JSON.parse(payload.get('manifest.json'));
const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){const b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Research-only actual sampled rig and direct split-field rendering; no all-direction continuum or real phone acceptance.',manifest,frames:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,executablePath:'/usr/bin/chromium',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});
 report.dynamic=await page.evaluate(()=>__qa1600.load());save();
 report.culling=[];report.boneReferences=[];
 for(const view of ['oblique','default315','lateral']){
  await page.evaluate(()=>__qa1030Visual.config(false,true));
  const bon=await page.evaluate(view=>__qa0730.frame(view,'stock',90,90),view);savePNG('bone-'+view,bon.capture);
  const bs=await page.evaluate(()=>__qa1030Visual.stats());assert(bs.boneOnly&&bs.bone>0&&bs.skipped>0&&!bs.cullEnabled&&bon.capture.err===0);
  report.boneReferences.push({view,r:bon,stats:bs});save();
  await page.evaluate(()=>__qa1030Visual.config(false,false));
  const stock=await page.evaluate(view=>__qa0730.frame(view,'stock',90,90),view);savePNG('stock-'+view,stock.capture);
  assert(stock.visible.length===17&&stock.capture.err===0&&stock.camera&&stock.bones);
  report.boneReferences.push({view,mode:'stock',r:stock});save()
  for(const mode of ['fixed','slide']){
   for(const cull of [false,true]){
    await page.evaluate(cull=>__qa1030Visual.config(cull,false),cull);
    const x=await page.evaluate(({mode,view})=>__qa1600.step(mode,90,view,true),{mode,view}),stats=await page.evaluate(()=>__qa1030Visual.stats());
    savePNG(view+'-'+mode+'-'+(cull?'cull':'normal'),x.r.capture);
    const f=manifest.rows.find(r=>r.mode===mode&&r.angle===90);assert.equal(x.highSHA,f.highSHA);assert.equal(x.lowSHA,f.lowSHA);assert.equal(x.decodedSHA,f.decodedSHA);assert.equal(x.indexSHA,f.fSHA);
    assert(x.r.guard&&x.r.guardInfo.boneMatch&&x.r.visible.length===17&&x.r.draws.length===1&&x.r.capture.err===0&&!stats.cullEnabled);
    if(cull)assert(stats.culled>0);else assert(!stats.culled);
    report.culling.push({...x,cull,stats});save()
   }
  }
 }
 await page.evaluate(()=>__qa1030Visual.config(false,false));
 report.complete=report.culling.length===12&&report.boneReferences.length===6&&!report.errors.length;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
