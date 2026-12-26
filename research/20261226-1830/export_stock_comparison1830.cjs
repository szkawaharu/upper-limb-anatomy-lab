/* Real local WebKit render + trusted pointer regression, iPhone profile not a physical device. */
const fs=require('fs'),path=require('path'),http=require('http'),assert=require('assert'),crypto=require('crypto');
const {inprocess}=require(path.dirname(require.resolve('playwright-core'))+'/lib/coreBundle.js');const p=inprocess.createInProcessPlaywright();
const root=path.resolve('user-review-1222/2300/v7-code-fixture/dist'),out=path.resolve('recovery1226-1830/work/p90-stock-comparison');fs.mkdirSync(out,{recursive:true});
const types={'.html':'text/html','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.gz':'application/octet-stream','.png':'image/png','.stl':'application/octet-stream','.bin':'application/octet-stream'};
const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://localhost'),f=path.resolve(root,'.'+decodeURIComponent(u.pathname));if(!f.startsWith(root+path.sep)||!fs.existsSync(f)||!fs.statSync(f).isFile()){res.writeHead(404);res.end();return;}res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Content-Length':fs.statSync(f).size});fs.createReadStream(f).pipe(res)});
const H=p=>crypto.createHash('sha256').update(fs.readFileSync(p)).digest('hex');
(async()=>{await new Promise((r,reject)=>{server.once('error',reject);server.listen(38184,'127.0.0.1',r)});const browser=await p.webkit.launch({executablePath:path.resolve('recovery1930/pw-browsers/webkit-2336/pw_run.sh'),headless:true});const c=await browser.newContext(p.devices['iPhone 13']),page=await c.newPage(),errs=[],bad=[];page.on('pageerror',e=>{errs.push(String(e));console.log('pageerror',String(e))});page.on('response',r=>{if(r.status()>=400)bad.push([r.status(),r.url()])});const t=Date.now();
await page.goto('http://127.0.0.1:38184/diagnostic-1300-p90-stock-projection.html',{waitUntil:'domcontentloaded',timeout:120000});
let lt;while(true){lt=await page.evaluate(()=>({loading:document.querySelector('#v63Loading')?.hidden,detail:document.querySelector('#v63LoadDetail')?.innerText,realReady:window.__labMuscles?.()?.realReady,deep:window.__labDeepMuscles?.()}));console.log('load',Math.round((Date.now()-t)/1000),lt.detail,'atlas',lt.deep?.loaded?.length,'gpu',lt.deep?.gpuSkinning);if(lt.loading===true&&lt.realReady&&lt.deep?.loaded?.length===17&&lt.deep?.gpuSkinning)break;if(Date.now()-t>420000)throw Error('load timeout');await page.waitForTimeout(5000)}
await page.locator('#q65-private-setup51').tap();await page.evaluate(()=>{for(const id of ['plane','elev'])document.getElementById(id).step='any';for(const id of ['q65-private-review','edge-trial-panel']){let e=document.getElementById(id);if(e)e.style.display='none'}const e=document.getElementById('muscleHighlightSelect');e.value=e.options[0].value;e.dispatchEvent(new Event('change',{bubbles:true}));});


const report={scope:'Readiness-gated stock neighbor source, p90 posed CPU reference and actual ordinary renderer snapshots; numerical cross survey separate. Same exact active rig and camera. iPhone profile not physical device.',fixtureSHA:H(path.join(root,'diagnostic-1300-p90-stock-projection.html')),rows:[],gestures:[],scopeChecks:[],errors:errs,bad,atlasReady:lt};
const save=()=>fs.writeFileSync(path.join(out,'progress.json'),JSON.stringify(report,null,2));save();
const set=async(id,value)=>{await page.evaluate(({id,value})=>{const e=document.getElementById(id);e.value=String(value);e.dispatchEvent(new Event('input',{bubbles:true}));e.dispatchEvent(new Event('change',{bubbles:true}))},{id,value});await page.waitForTimeout(120)};
const ready=async(a)=>page.waitForFunction(a=>{const t=__dy1530.status(),k=a<=79.5?['mid','post','trap']:a<=80?['mid','post']:[];return k.every(k=>t.last[k]?.angle===a&&t.last[k].glError===0)&&(!Object.keys(t.pending).length)},a,{timeout:60000});
const status=()=>page.evaluate(()=>({dy:__dy1530.status(),dom:+document.getElementById('elev').value,pose:__q65Runtime.pose(),perf:__labPerformance()}));
await set('plane',90);await page.evaluate(()=>{__q65Runtime.enable(false);__ac1500.mode('base');__ac1500.camera(225*Math.PI/180,true)});
const samples=[20,40,60,65,70,75,80], allids=['v59TrapUpper','v58Levator','v59TrapMiddle','v58RhomboidMajor','v58RhomboidMinor'];
for(const a of samples){await set('elev',a);let snap=await page.evaluate(()=>__ac1500.snapshot());assert.equal(snap.elev,a);assert.equal(snap.plane,90);assert.equal(snap.mode,'base');
 const row={angle:a,snapshot:snap,files:{}};const ids=samples.includes(a)?allids:['v60PecAbd'];
 for(const id of ids){const u=await page.evaluate(({id,rest})=>__ac1500.export(id,rest),{id,rest:a===samples[0]});const x={vertexCount:u.vertexCount,triangleCount:u.triangleCount,fixed:u.fixed,pinMaxMm:u.pinMaxMm};
 for(const k of ['positions','rest','faces','weights'])if(u[k]){const fn=id+'-'+(k==='positions'?a:'source-'+k)+'.bin';fs.writeFileSync(path.join(out,fn),Buffer.from(u[k],'base64'));x[k]={name:fn,SHA:H(path.join(out,fn))}}
 row.files[id]=x;
 }
 const w={angle:a,plane:90,mode:'base'};await page.evaluate(w=>__ac1500.capture(w),w);await page.waitForFunction(()=>__ac1500.status()!==null,{},{timeout:30000});const r=await page.evaluate(()=>__ac1500.status());assert.equal(r.glError,0);assert.equal(r.drawn.length,17);const fn='stock-'+a+'.png';fs.writeFileSync(path.join(out,fn),Buffer.from(r.canvas.split(',')[1],'base64'));row.image={name:fn,SHA:H(path.join(out,fn))};row.projection=r.projection;assert(r.projection.pv.length===16&&r.projection.model.length===16);
 report.rows.push(row);save();console.log('ANGLE',a)
}
report.allPassed=report.rows.length===samples.length&&!errs.length&&!bad.length;fs.writeFileSync(path.join(out,'receipt.json'),JSON.stringify(report,null,2));await c.close();await browser.close();server.close();console.log('COMPLETE',report.allPassed);})().catch(e=>{console.error(e);server.close();process.exit(1)});
