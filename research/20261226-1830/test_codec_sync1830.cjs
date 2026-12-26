/* Actual ordinary WebKit same-body, current exact final 0–80 native chart.
 * Old and new workers independently load through the actual app cache.
 * Physical iPhone not tested. */
const fs=require('fs'),path=require('path'),http=require('http'),assert=require('assert'),crypto=require('crypto'),zlib=require('zlib');
const {inprocess}=require(path.dirname(require.resolve('playwright-core'))+'/lib/coreBundle.js');const p=inprocess.createInProcessPlaywright();
const root=path.resolve('user-review-1222/2300/v7-code-fixture/dist'),out=path.resolve('recovery1226-1830/work');const H=b=>crypto.createHash('sha256').update(b).digest('hex'),F=f=>H(fs.readFileSync(f));
const types={'.html':'text/html','.js':'application/javascript','.mjs':'application/javascript','.json':'application/json','.gz':'application/octet-stream','.png':'image/png','.stl':'application/octet-stream','.bin':'application/octet-stream'};
let faults=new Map(),requests=[];const server=http.createServer((req,res)=>{const u=new URL(req.url,'http://localhost'),f=path.resolve(root,'.'+decodeURIComponent(u.pathname));if(faults.has(u.pathname)){const b=faults.get(u.pathname);res.writeHead(200,{'Content-Type':'application/octet-stream','Content-Length':b.length});res.end(b);return}if(!f.startsWith(root+path.sep)||!fs.existsSync(f)||!fs.statSync(f).isFile()){res.writeHead(404);res.end();return;}const n=fs.statSync(f).size;requests.push({file:u.pathname,bytes:n});res.writeHead(200,{'Content-Type':types[path.extname(f)]||'application/octet-stream','Content-Length':n});fs.createReadStream(f).pipe(res)});
const previous=JSON.parse(fs.readFileSync(path.join(out,'1830-codec-integration-proof.json')));const R={scope:'Exact final 0–80 native body chart, ordinary WebKit iphone-equivalent profile, old vs guarded new codec. Not actual device or release.',fixtures:{old:previous.fixtures.old},comparisons:[],negative:[]};const save=()=>fs.writeFileSync(path.join(out,'1830-codec-integration-sync-proof.json'),JSON.stringify(R,null,2));
(async()=>{
 await new Promise((r,reject)=>{server.once('error',reject);server.listen(38190,'127.0.0.1',r)});
 const browser=await p.webkit.launch({executablePath:path.resolve('recovery1930/pw-browsers/webkit-2336/pw_run.sh'),headless:true});
 for(const variant of ['new']){
 const c=await browser.newContext(p.devices['iPhone 13']),page=await c.newPage(),errors=[],bad=[];page.on('pageerror',e=>{errors.push(String(e));console.log('pageerror',String(e))});page.on('response',r=>{if(r.status()>=400)bad.push([r.status(),r.url()])});
 const file='diagnostic-1830-codec-sync.html',manifest=path.join(root,'ac-1830-p90-codec-'+variant,'manifest.json'),v=JSON.parse(fs.readFileSync(manifest)).charts.trap;const rep=R.fixtures[variant]={fileSHA:F(path.join(root,file)),manifestSHA:F(manifest),sourceSHA:v.sourceSHA,packedBytes:v.positions.packedBytes,errors,bad,rows:[]};save();
 const start=Date.now();requests=[];
 await page.goto('http://127.0.0.1:38190/'+file,{waitUntil:'domcontentloaded',timeout:120000});
 await page.waitForFunction(()=>document.querySelector('#v63Loading')?.hidden===true&&window.__labMuscles?.()?.realReady&&window.__labDeepMuscles?.()?.loaded?.length===17&&window.__labDeepMuscles?.()?.gpuSkinning,{},{timeout:420000,polling:2000});
 console.log(variant,'loaded',Date.now()-start);
 await page.locator('#q65-private-setup51').tap();await page.evaluate(()=>{for(const id of ['plane','elev'])document.getElementById(id).step='any';for(const id of ['q65-private-review','edge-trial-panel']){let e=document.getElementById(id);if(e)e.style.display='none'}const e=document.getElementById('muscleHighlightSelect');e.value=e.options[0].value;e.dispatchEvent(new Event('change',{bubbles:true}));});
 const set=async(id,value)=>page.evaluate(({id,value})=>{const e=document.getElementById(id);e.value=String(value);e.dispatchEvent(new Event('input',{bubbles:true}));e.dispatchEvent(new Event('change',{bubbles:true}))},{id,value});
 await set('plane',90);await page.evaluate(async()=>{await __dy1530.enable();await __dy1530.prewarm(75,80);__dy1530.camera(225*Math.PI/180,true)});const started=Date.now();
 for(const [e,m,yaw] of [[75,'candidate',225],[77.53125,'candidate',225],[78,'candidate',225],[79.125,'candidate',270],[80,'candidate',225],[80.03125,'candidate',225],[75,'stock',225],[0,'candidate',225],[15.125,'candidate',225]]){
 console.log('start pose',variant,e,m);const t=Date.now(),keys=m==='candidate'&&e<=80?['trap']:[];
 await page.evaluate(m=>__pec0900.mode(m),m);await set('elev',e);await page.waitForFunction(({e,keys,m})=>{let t=__dy1530.status(),l=__lazy1030.status();return l.mode===m&&l.bodyAngle===e&&Number(document.getElementById('elev').value)===e&&t.gate.admitted===e&&keys.every(k=>t.last[k]?.angle===e&&t.last[k].glError===0)&&!Object.keys(t.pending).length&&Object.keys(t.last).sort().join(',')===keys.sort().join(',')},{e,keys,m},{timeout:45000}).catch(async err=>{console.log('READY FAILED',e,JSON.stringify(await page.evaluate(()=>({status:__lazy1030.status(),dy:__dy1530.status(),worker:__fast2030Stats()}))));throw err});
 console.log('ready',e);await page.evaluate(y=>__dy1530.camera(y*Math.PI/180,true),yaw);
 const w={angle:e,plane:90};await page.evaluate(w=>__dy1530.capture(w),w);await page.waitForFunction(()=>__dy1530.captured()!==null,{},{timeout:45000}).catch(async err=>{console.log('CAPTURE FAILED',e,JSON.stringify(await page.evaluate(()=>({status:__lazy1030.status(),dy:__dy1530.status(),worker:__fast2030Stats()}))));throw err});const r=await page.evaluate(()=>__dy1530.captured());assert.deepStrictEqual(r.wanted,w);assert.equal(r.glError,0);assert.equal(r.all.length,17);assert.deepStrictEqual(Object.keys(r.rows).sort(),keys.sort());
 const png=Buffer.from(r.canvas.split(',')[1],'base64'),stem='sync-'+variant+'-'+e+'-'+m+'-'+yaw;fs.writeFileSync(path.join(out,stem+'.png'),png);
 let pos=null;if(keys.length){const b=Buffer.from(await page.evaluate(()=>__dy1530.positions('trap')),'base64');pos=H(b);fs.writeFileSync(path.join(out,stem+'.f32'),b)}
 const row={e,m,yaw,canvasSHA:H(png),positionSHA:pos,bodyRig:r.snapshot.bones,all:r.all,ms:Date.now()-t,glError:r.glError};rep.rows.push(row);save();console.log(variant,e,m,'ms',row.ms,row.canvasSHA.slice(0,8),pos?.slice(0,8));
 }
 rep.operationMs=Date.now()-started;rep.cache=await page.evaluate(()=>__lazy1030.status());rep.worker=await page.evaluate(()=>__fast2030Stats());rep.shardRequests=requests.filter(x=>x.file.endsWith('.gz'));assert.equal(errors.length,0);assert.equal(bad.length,0);save();
 if(variant==='new'){
 const sample=v.positions.shards[0],oldv=JSON.parse(fs.readFileSync(path.join(root,'ac-1830-p90-codec-old','manifest.json'))).charts.trap;
 const decode=async s=>page.evaluate(async({s,stride})=>{try{let a=await __codec1830Decode(s,stride);return {sha:Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',a.buffer)),v=>v.toString(16).padStart(2,'0')).join('')}}catch(e){return {error:String(e)}}},{s,stride:v.freeStride});
 const good=await decode(oldv.positions.shards[0]);assert.equal(good.sha,sample.rawSHA);R.negative.push({case:'original delta spatial mode fallback',passed:true,sha:good.sha});
 const packed=fs.readFileSync(path.resolve(root,sample.file)),corrupt=Buffer.from(packed);corrupt[0]^=1;const f='/fault1830.gz';faults.set(f,corrupt);let s={...sample,file:f};let r=await decode(s);assert.match(r.error,/packed asset integrity/);R.negative.push({case:'corrupt packed',passed:true,error:r.error});
 r=await decode({...sample,rawSHA:'0'.repeat(64)});assert.match(r.error,/decoded asset integrity/);R.negative.push({case:'corrupt decoded SHA',passed:true,error:r.error});
 r=await decode({...sample,encoding:'nonsense'});assert.match(r.error,/unsupported codec/);R.negative.push({case:'unknown encoding',passed:true,error:r.error});
 const overflow=zlib.gzipSync(Buffer.alloc(sample.rawBytes+1));faults.set(f,overflow);r=await decode({...sample,file:f,sha:H(overflow),bytes:overflow.length});assert.match(r.error,/bounded decompression overflow/);R.negative.push({case:'valid gzip over declared raw length',passed:true,error:r.error});
 const short=zlib.gzipSync(Buffer.alloc(sample.rawBytes-4));faults.set(f,short);r=await decode({...sample,file:f,sha:H(short),bytes:short.length});assert.match(r.error,/unpacked layout/);R.negative.push({case:'short decoded length',passed:true,error:r.error});
 // Synthetic legacy XOR encodings against actual raw shard bits reconstructed via original codec.
 const raw=await page.evaluate(async s=>{let a=await __codec1830Decode(s,s.rawBytes/s.count/4);let u=new Uint8Array(a.buffer),v='';for(let i=0;i<u.length;i+=32768)v+=String.fromCharCode(...u.subarray(i,i+32768));return btoa(v)},sample);
 const rawB=Buffer.from(raw,'base64'),orig=new Uint32Array(rawB.buffer,rawB.byteOffset,rawB.length/4),xor=new Uint32Array(orig);for(let i=xor.length-1;i>=v.freeStride;i--)xor[i]^=xor[i-v.freeStride];
 for(const enc of ['xor-gzip','xor-shuffle-gzip']){let b=Buffer.from(xor.buffer);if(enc.includes('shuffle')){const a=Buffer.alloc(b.length),n=b.length/4;for(let i=0;i<n;i++)for(let j=0;j<4;j++)a[j*n+i]=b[4*i+j];b=a}const zip=zlib.gzipSync(b);faults.set(f,zip);r=await decode({...sample,file:f,sha:H(zip),bytes:zip.length,encoding:enc});assert.equal(r.sha,sample.rawSHA);R.negative.push({case:enc+' legacy fallback',passed:true,sha:r.sha})}
 save();
 }
 await c.close();
 }
 const a=R.fixtures.old,b=R.fixtures.new;assert.equal(a.sourceSHA,b.sourceSHA);for(let i=0;i<a.rows.length;i++){const x=a.rows[i],y=b.rows[i];assert.equal(x.e,y.e);assert.equal(x.m,y.m);assert.equal(x.yaw,y.yaw);assert.deepStrictEqual(x.bodyRig,y.bodyRig);assert.deepStrictEqual(x.all,y.all);const r={e:x.e,m:x.m,yaw:x.yaw,exactPixels:x.canvasSHA===y.canvasSHA,exactPositions:x.positionSHA===y.positionSHA,exactRig:true};R.comparisons.push(r);save();assert(r.exactPixels&&r.exactPositions)}
 R.allPassed=true;save();console.log('PASS exact pixels and buffers',R.comparisons.length,'controls',R.negative.length,'packed',a.packedBytes,b.packedBytes);await browser.close();server.close();
})().catch(e=>{console.error(e);R.failure=String(e);save();server.close();process.exit(1)});
