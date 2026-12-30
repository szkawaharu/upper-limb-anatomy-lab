import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,chromium,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-raw-deltoid-0830'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const before=b.toString(),needle='realPose={scapula:[qS,AC],clavicle:[qC,realAnchors.SC],humerus:[qH,GH]';assert.equal(before.split(needle).length,2);const orig=before.replace(needle,'realPose={scapula:[qS,AC],clavicle:[qC,shoulder.SC||realAnchors.SC],humerus:[qH,GH]'),ix=orig.lastIndexOf('})();');assert(ix>0);
const html=orig.slice(0,ix)+['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js','research/20261231-0800/gh-composite-hook0800.js','research/20261231-0830/raw-hook0830.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+'\n'+orig.slice(ix);
const rows=JSON.parse(fs.readFileSync('research/20261231-0830/composite-input0830.json')).rows,source=JSON.parse(fs.readFileSync('research/20261231-0800/gh-transport-curves0800.json'));
const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const payload=new Map(fs.readdirSync('/tmp/raw-render0830').map(f=>[f,fs.readFileSync('/tmp/raw-render0830/'+f)]));
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname.startsWith('/payload/')){let b=payload.get(path.basename(u.pathname));if(!b){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(u.pathname)]||'application/octet-stream','Content-Length':b.length});return res.end(b)}if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Research-only selected combined articular motion candidate in normal body and all 17 muscles; actual browser, not physical device.',rows:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,executablePath:'/usr/bin/chromium',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('console',m=>{if(m.text().startsWith('GH_STAGE'))console.log(m.text())});page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});


 await page.evaluate(({rows,source})=>__qaGH0800.load(rows,source),{rows,source});
 report.uploads=await page.evaluate(()=>__qaRaw0830.load());save();
 const cases=[{mode:'stock',rigMode:'stock',yaw:315},...['stock','groupLift','arap0.05','arap0.05vol'].map(mode=>({mode,rigMode:'compositeSelected',yaw:315})),{mode:'groupLift',rigMode:'stock',yaw:315},{mode:'groupLift',rigMode:'compositeSelected',yaw:315}];
 for(let i=0;i<cases.length;i++){
  const c=cases[i];console.log('RAW_CASE',i,c);
  let t;const r=await Promise.race([page.evaluate(c=>__qaRaw0830.frame(c.mode,c.rigMode,c.yaw),c),new Promise((_,rej)=>{t=setTimeout(()=>rej(Error('raw evaluation timeout')),120000)})]).finally(()=>clearTimeout(t));
  assert.equal(r.fullPose.elev,135);assert.equal(r.fullPose.plane,90);assert.equal(r.fullPose.axial,0);assert.equal(r.visible.length,17);assert.equal(r.capture.err,0);
  const exp=c.rigMode==='stock'?rows[0].baseBones:rows[0].bones;
  for(const k of Object.keys(exp))for(const n of ['q','p','rest'])for(let j=0;j<exp[k][n].length;j++)assert(Math.abs(exp[k][n][j]-r.bones[k][n][j])<=1e-12);
  assert.equal(r.guard,c.rigMode==='compositeSelected');const expected=c.mode!=='stock'&&r.guard?['v60DeltAnt','v60DeltMid','v60DeltPost']:[];assert.deepEqual([...new Set(r.draws.map(x=>x.kind))].sort(),expected.sort());
  savePNG('raw-'+i,r.capture);report.rows.push(r);save();console.log('RAW_FRAME',i,r.capture.sha,r.draws.length);
 }
 assert.equal(report.rows[0].capture.sha,report.rows[5].capture.sha);assert.equal(report.rows[2].capture.sha,report.rows[6].capture.sha);
 report.complete=report.rows.length===cases.length&&!report.errors.length;save();assert(report.complete);

}finally{save();if(browser)await browser.close();server.close()}
