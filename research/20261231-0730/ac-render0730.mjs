import fs from 'node:fs';import path from 'node:path';import http from 'node:http';import crypto from 'node:crypto';import assert from 'node:assert/strict';import {webkit,chromium,devices} from 'playwright';
const ROOT=process.cwd(),OUT=path.resolve(process.env.QA_OUT||'test-results/v077-ac-0730'),CACHE=path.resolve(process.env.ATLAS_CACHE||'/tmp/atlas0530');fs.mkdirSync(OUT,{recursive:true});
const P=process.env.QA_SCRIPTS||'../../work0730/results',H=b=>crypto.createHash('sha256').update(b).digest('hex'),G=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const b=fs.readFileSync('index.html');assert.equal(G(b),'abbdf9effd7523650f8ceb4fc3f40468f90dead3');const orig=b.toString(),ix=orig.lastIndexOf('})();');assert(ix>0);
const html=orig.slice(0,ix)+['research/mesh-pack-0830-v077.js','research/native-lat-webgl1-hook-0230.js','research/20261231-0730/ac-rig-hook0730.js'].map(f=>fs.readFileSync(f,'utf8')).join('\n')+'\n'+orig.slice(ix);
const rows=JSON.parse(fs.readFileSync('research/20261231-0730/ac-render-rows0730.json'));
const atlasExpected=new Map;for(const m of orig.matchAll(/"file":"([^"]+\.stl)".{0,180}?"sha":"([0-9a-f]{40})"/g))atlasExpected.set(m[1],m[2]);
const types={'.html':'text/html; charset=utf-8','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.stl':'application/octet-stream','.png':'image/png','.css':'text/css'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://127.0.0.1');if(u.pathname==='/__qa-webgl1.html'){res.writeHead(200,{'Content-Type':types['.html']});return res.end(html)}const file=path.resolve(ROOT,'.'+decodeURIComponent(u.pathname));if(!file.startsWith(ROOT+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);return res.end()}res.writeHead(200,{'Content-Type':types[path.extname(file)]||'application/octet-stream','Content-Length':fs.statSync(file).size});fs.createReadStream(file).pipe(res)});
const report={scope:'Research-only linked original SC–AC–GH candidate in normal body and all 17 muscles; actual browser, not physical device.',rows:[],errors:[],releaseReady:false};
const save=()=>fs.writeFileSync(path.join(OUT,'receipt.json'),JSON.stringify(report,null,2)),savePNG=(n,x)=>{fs.writeFileSync(path.join(OUT,n+'.png'),Buffer.from(x.png.split(',')[1],'base64'));delete x.png;return x};
let browser;
try{
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const local=process.env.QA_BROWSER==='chromium';browser=await(local?chromium:webkit).launch(local?{headless:true,executablePath:'/usr/bin/chromium',args:['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader']}:{headless:true});
 const context=await browser.newContext(devices['iPhone 13']),page=await context.newPage();page.on('pageerror',e=>{report.errors.push(String(e));console.error(String(e))});
 await page.route('**/*.stl',async route=>{const name=new URL(route.request().url()).pathname.split('/').at(-1),file=path.join(CACHE,name);try{const b=fs.readFileSync(file);assert(b.length>=84&&b.length===84+50*b.readUInt32LE(80));if(atlasExpected.has(name))assert.equal(G(b),atlasExpected.get(name));await route.fulfill({body:b,contentType:'application/octet-stream',headers:{'access-control-allow-origin':'*'}})}catch(e){report.errors.push(String(e));await route.abort()}});
 await page.goto('http://127.0.0.1:'+server.address().port+'/__qa-webgl1.html',{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__qa83?.status()?.torso===79&&window.__qa83?.status()?.head===22&&window.__qa83?.status()?.neckParts===6,{},{timeout:120000});

 await page.evaluate(rows=>__qaAC0730.load(rows),rows);
 const cases=[];
 for(const a of [60,90,135,170])for(const mode of ['stock','1'])cases.push({a,plane:90,yaw:315,mode,hashes:true});
 for(const yaw of [270,225])for(const mode of ['stock','1'])cases.push({a:135,plane:90,yaw,mode,hashes:false});
 for(const mode of ['stock','fixed-clavicle','1'])cases.push({a:135,plane:90,yaw:315,mode,hashes:mode==='fixed-clavicle'});
 for(const mode of ['stock','1'])cases.push({a:45,plane:90,yaw:315,mode,hashes:false});
 for(let i=0;i<cases.length;i++){
  const c=cases[i],r=await page.evaluate(c=>__qaAC0730.frame(c.a,c.plane,c.mode,c.yaw,c.hashes),c);
  assert.equal(r.fullPose.elev,c.a);assert.equal(r.fullPose.plane,c.plane);assert.equal(r.visible.length,17);assert.equal(r.capture.err,0);
  const row=rows.find(v=>v.angle===c.a&&v.plane===c.plane),v=row?.variants.find(v=>String(v.mode)===c.mode);
  const exp=v?.bones||row?.baseBones;if(exp)for(const k of Object.keys(exp))for(const n of ['q','p','rest'])for(let j=0;j<exp[k][n].length;j++)assert(Math.abs(exp[k][n][j]-r.bones[k][n][j])<=1e-12);
  assert.equal(r.guardHits>0,Boolean(v));for(const n of ['scGapMm','acGapMm','ghGapMm'])assert(r.connections[n]<1e-8);
  if(c.hashes)assert.equal(r.muscles.length,17);
  savePNG('ac-'+i,r.capture);report.rows.push({...c,...r});save();console.log('AC_FRAME',i,c,r.capture.sha,r.guardHits);
 }
 assert.equal(report.rows[4].capture.sha,report.rows[12].capture.sha);
 assert.equal(report.rows[5].capture.sha,report.rows[14].capture.sha);
 assert.equal(report.rows[15].capture.sha,report.rows[16].capture.sha);
 report.complete=report.rows.length===cases.length&&!report.errors.length;save();assert(report.complete);
}finally{save();if(browser)await browser.close();server.close()}
