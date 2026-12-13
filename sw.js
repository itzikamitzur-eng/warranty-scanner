// Opens from the phone's copy at once, then checks for a newer version in the
// background and tells the page when one is ready.
const C='ws-v24';
// scripts carry ?v= so a new page never runs with an old copy of a scanner file
const PRE=['./','index.html','manifest.json','icon-192.png','zxing.min.js?v=24','carton-worker.js?v=24','dense128.js?v=24','ocr.js?v=24'];
// OCR engine files are big (about 7 MB) and change rarely: their own cache, kept across app versions, filled on first use
const OCRC='ocr-5.1.1';
const LIBS=/^https:\/\/(www\.gstatic\.com\/firebasejs\/|fonts\.googleapis\.com\/|fonts\.gstatic\.com\/)/;
self.addEventListener('install',e=>{self.skipWaiting();e.waitUntil(caches.open(C).then(c=>Promise.all(PRE.map(u=>c.add(new Request(u,{cache:'reload'})).catch(()=>{})))))});
self.addEventListener('activate',e=>e.waitUntil(caches.keys().then(ks=>Promise.all(ks.filter(k=>(k.startsWith('ws-')&&k!==C)||(k.startsWith('ocr-')&&k!==OCRC)).map(k=>caches.delete(k)))).then(()=>self.clients.claim())));
function tell(){return self.clients.matchAll({type:'window'}).then(cs=>cs.forEach(c=>c.postMessage('ws-update')))}
async function page(req){
  const c=await caches.open(C);const hit=await c.match('index.html');
  const net=fetch(req.url.split('#')[0],{cache:'no-cache',credentials:'same-origin'}).then(async r=>{
    if(r.redirected)r=new Response(await r.blob(),{status:r.status,statusText:r.statusText,headers:r.headers});
    if(r.ok&&(r.type==='basic'||r.type==='default')){const fresh=await r.clone().text();await c.put('index.html',r.clone());
      if(hit){const old=await hit.clone().text();if(old!==fresh)await tell()}}
    return r});
  if(hit)return {res:hit,bg:net.catch(()=>{})};
  return {res:net.catch(()=>c.match('index.html').then(x=>x||Response.error()))};
}
async function asset(req){
  const c=await caches.open(C);const hit=await c.match(req);
  const net=fetch(req).then(r=>{if(r.ok)c.put(req,r.clone());return r});
  if(hit)return {res:hit,bg:net.catch(()=>{})};
  return {res:net.catch(()=>Response.error())};
}
async function lib(req){
  const c=await caches.open(C);const hit=await c.match(req);if(hit)return {res:hit};
  const r=await fetch(req);if(r.ok)c.put(req,r.clone()).catch(()=>{});return {res:r};
}
async function ocrFile(req){
  const c=await caches.open(OCRC);const hit=await c.match(req);if(hit)return {res:hit};
  const r=await fetch(req);if(r.ok&&r.status===200)c.put(req,r.clone()).catch(()=>{});return {res:r};
}
self.addEventListener('fetch',e=>{
  const req=e.request;if(req.method!=='GET')return;
  const u=new URL(req.url);let job=null;
  if(u.origin===location.origin){
    const scope=new URL(self.registration.scope).pathname;
    if(u.pathname===scope||u.pathname===scope+'index.html')job=page(req);
    else if(u.pathname.startsWith(scope+'ocr/'))job=ocrFile(req);
    else if(req.mode!=='navigate')job=asset(req);
  }else if(LIBS.test(req.url))job=lib(req);
  if(!job)return;
  e.respondWith(job.then(j=>{if(j.bg)e.waitUntil(j.bg);return j.res}));
});
