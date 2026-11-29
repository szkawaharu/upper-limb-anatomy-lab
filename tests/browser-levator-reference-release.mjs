import assert from 'node:assert/strict';
import {chromium} from 'playwright';
import {createServer} from 'node:http';
import {readFile} from 'node:fs/promises';
import {resolve,extname,sep} from 'node:path';
const root=resolve('_site');
const server=createServer(async(req,res)=>{
 try{
  const path=resolve(root,'.'+new URL(req.url,'http://localhost').pathname);
  if(!path.startsWith(root+sep)){res.writeHead(403).end();return;}
  const type={'.html':'text/html','.mjs':'text/javascript','.js':'text/javascript','.json':'application/json'}[extname(path)]||'application/octet-stream';
  const b=await readFile(path);res.writeHead(200,{'Content-Type':type,'Cache-Control':'no-store'});res.end(b);
 }catch{res.writeHead(404).end();}
});
await new Promise(r=>server.listen(0,'127.0.0.1',r));
let browser;
try{
 browser=await chromium.launch({headless:true,args:['--enable-unsafe-swiftshader']});
 const page=await browser.newPage({viewport:{width:390,height:844}});
 const errors=[];page.on('pageerror',e=>errors.push(String(e)));
 await page.goto('http://127.0.0.1:'+server.address().port+'/levator-reference.html');
 await page.waitForFunction(()=>!document.querySelector('#angle').disabled,{},{timeout:60000});
 const extended=process.env.QA_REFERENCE_MODE==='extended';
 const poses=extended?[33,36,40.125,48,54,57]:[0,15,33,40.125,48,57,60];
 const checked=[];
 for(const e of poses){
  await page.locator('#angle').evaluate((el,x)=>{el.value=x;el.dispatchEvent(new Event('input'));},e);
  await page.waitForFunction(x=>window.__labLevatorReference()?.elev===x,e);
  const report=await page.evaluate(()=>window.__labLevatorReference());
  assert.equal(report.boneDraws,5);assert.equal(report.muscleDraws,1);
  assert.equal(report.productAccepted,false);
  assert.equal(await page.locator('#value').textContent(),e.toFixed(3)+'°');
  assert.equal(await page.locator('#angle').isDisabled(),false);
  checked.push(report);
 }
 await page.locator('#bones').uncheck();
 await page.waitForFunction(()=>window.__labLevatorReference()?.boneDraws===0);
 await page.locator('#bones').check();
 await page.waitForFunction(()=>window.__labLevatorReference()?.boneDraws===5);
 await page.locator('#play').click();
 await page.waitForFunction(end=>Number(document.querySelector('#angle').value)!==end,poses.at(-1));
 await page.locator('#play').click();
 await page.locator('#reset').click();
 assert.deepEqual(errors,[]);
 console.log('LEVATOR_REFERENCE_VIEWER_REPORT '+JSON.stringify({frames:extended?65:161,checked,sourceBoneVisibility:true,playback:true,mobileViewport:true,errors,realDeviceTested:false,productAccepted:false}));
}finally{await browser?.close();await new Promise(r=>server.close(r));}
