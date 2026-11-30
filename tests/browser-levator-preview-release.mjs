import {chromium} from 'playwright';
import assert from 'node:assert/strict';
import {createServer} from 'node:http';
import {readFile} from 'node:fs/promises';
import {resolve,extname,sep} from 'node:path';
const root=resolve('_site');
const server=createServer(async(req,res)=>{
 try{
  const path=resolve(root,'.'+new URL(req.url,'http://localhost').pathname);
  if(!path.startsWith(root+sep)){res.writeHead(403).end();return;}
  const type={'.html':'text/html','.mjs':'text/javascript','.js':'text/javascript','.json':'application/json'}[extname(path)]||'application/octet-stream';
  res.writeHead(200,{'Content-Type':type});res.end(await readFile(path));
 }catch{res.writeHead(404).end();}
});
await new Promise(r=>server.listen(0,'127.0.0.1',r));
let browser;
try{
 browser=await chromium.launch({headless:true,args:['--enable-unsafe-swiftshader']});
 const page=await browser.newPage({viewport:{width:390,height:844}});
 const errors=[];page.on('pageerror',e=>errors.push(String(e)));
 await page.goto('http://127.0.0.1:'+server.address().port+'/levator-preview.html');
 await page.waitForFunction(()=>!document.querySelector('#angle').disabled,{},{timeout:30000});
 const results=[];
 for(const v of [33,37.5,40.125,48]){
  await page.locator('#angle').evaluate((el,x)=>{el.value=x;el.dispatchEvent(new Event('input'));},v);
  assert.equal(await page.locator('#value').textContent(),v.toFixed(3)+'°');
  const d=await page.evaluate(()=>({disabled:document.querySelector('#angle').disabled,status:document.querySelector('#status').textContent,canvas:[document.querySelector('canvas').width,document.querySelector('canvas').height]}));
  assert.equal(d.disabled,false);assert.ok(d.canvas.every(x=>x>0));assert.ok(!d.status.includes('再生できません'));results.push(d);
 }
 await page.locator('#play').click();await page.waitForFunction(()=>Number(document.querySelector('#angle').value)!==48);await page.locator('#play').click();
 await page.locator('#reset').click();assert.deepEqual(errors,[]);
 const info=JSON.parse(await readFile(resolve(root,'build-info.json'),'utf8'));assert.equal(info.version,'0.76.0');
 console.log('LEVATOR_RELEASE_PREVIEW_REPORT '+JSON.stringify({version:info.version,poses:results.length,mobileViewport:true,playback:true,errors,productAccepted:false}));
}finally{await browser?.close();await new Promise(r=>server.close(r));}
