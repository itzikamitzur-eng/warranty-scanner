/* v21: when the bars of a label can't be decoded (a soft or blurry photo), read the serial printed
   under them. OCR has no check digit, so a code is kept only when several readings agree, and the
   app marks it for the user to check. Tesseract (Apache-2.0) is hosted in ocr/ and loads only when needed. */
var OCR=(function(){
  var wp=null,ROOT=null;
  function abs(p){return new URL(p,ROOT||location.href).href}
  function lib(){return new Promise(function(ok,no){if(self.Tesseract)return ok();var s=document.createElement('script');s.src=abs('ocr/tesseract.min.js');s.onload=ok;s.onerror=no;document.head.appendChild(s)})}
  function worker(){return wp=wp||lib().then(function(){
      return Tesseract.createWorker('eng',1,{workerPath:abs('ocr/worker.min.js'),corePath:abs('ocr/'),langPath:abs('ocr'),workerBlobURL:false})
    }).then(function(w){return w.setParameters({tessedit_char_whitelist:'ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789',tessedit_pageseg_mode:'7'}).then(function(){return w})})
    .catch(function(e){wp=null;throw e})}
  // grey crop of one text line, scaled so the letters are about px tall, as a PGM file (Tesseract reads it as is)
  function pgm(L,W,H,R,px){var h0=R[3]-R[1],sc=px/h0,pad=Math.round(h0*0.5),x1=R[0],x2=R[2],y1=Math.max(0,R[1]-pad),y2=Math.min(H,R[3]+pad);
    var w=Math.round((x2-x1)*sc),h=Math.round((y2-y1)*sc),hd='P5\n'+w+' '+h+'\n255\n',o=new Uint8Array(hd.length+w*h);
    for(var i=0;i<hd.length;i++)o[i]=hd.charCodeAt(i);var b=hd.length;
    for(var y=0;y<h;y++){var fy=y/sc+y1,y0=Math.min(H-2,Math.floor(fy)),ay=fy-y0;
      for(var x=0;x<w;x++){var fx=x/sc+x1,x0=Math.min(W-2,Math.floor(fx)),ax=fx-x0,i0=y0*W+x0;
        o[b+y*w+x]=(L[i0]*(1-ax)+L[i0+1]*ax)*(1-ay)+(L[i0+W]*(1-ax)+L[i0+W+1]*ax)*ay}}
    return o}
  // letters then 10 digits (VQR2026010162, VXRG2026020180). Fix the usual letter/digit mix-ups.
  function fix(s){s=String(s||'').replace(/[^A-Z0-9]/g,'');var m=s.match(/([A-Z0-9]{2,5})([0-9OIQDSBZG]{10})$/);if(!m)return null;
    var dg=m[2].replace(/[OQD]/g,'0').replace(/I/g,'1').replace(/S/g,'5').replace(/B/g,'8').replace(/Z/g,'2').replace(/G/g,'6');
    var pre=m[1].replace(/0/g,'O').replace(/1/g,'I').replace(/5/g,'S').replace(/8/g,'B').replace(/2/g,'Z');
    return /^[A-Z]{2,5}$/.test(pre)?pre+dg:null}
  var SER=/^([A-Z]{2,5})(\d{10})$/;
  function ham(a,b){if(a.length!==b.length)return 99;var k=0;for(var i=0;i<a.length;i++)if(a[i]!==b[i])k++;return k}
  // codes read on one photo share a prefix. Trim stray letters read in front of it; drop a reading whose prefix
  // is one letter off the others (a misread X/Y, Q/O): that label is better scanned again than saved wrong.
  function pick(reads,known){var cnt={},out=[];
    known.concat(known,reads).forEach(function(c){var m=SER.exec(c);if(m)cnt[m[1]]=(cnt[m[1]]||0)+1});
    var P=null;Object.keys(cnt).forEach(function(p){if(!P||cnt[p]>cnt[P])P=p});
    reads.forEach(function(c){var m=SER.exec(c);if(!m)return;var p=m[1];
      if(P&&p!==P){if(p.length>P.length&&p.slice(-P.length)===P)c=P+m[2];else if(ham(p,P)<=1)return}
      if(out.indexOf(c)<0&&known.indexOf(c)<0)out.push(c)});
    return out}
  // one text line, read at three sizes: keep it when two agree and none says otherwise
  function one(L,W,H,R,rec){var got=[];return [32,40,56].reduce(function(pr,px){return pr.then(function(){return rec(pgm(L,W,H,R,px)).then(function(t){got.push(fix(t))},function(){got.push(null)})})},Promise.resolve())
    .then(function(){var v=got.filter(Boolean),c={};v.forEach(function(x){c[x]=(c[x]||0)+1});var k=Object.keys(c);return k.length===1&&c[k[0]]>=2?k[0]:null})}
  // lines: text-line boxes from D128.lines; known: codes already read from the bars of this photo
  function read(L,W,H,lines,known,onLine,rec){
    rec=rec||function(img){return worker().then(function(w){return w.recognize(img)}).then(function(r){return r.data.text})};
    var reads=[];return lines.reduce(function(pr,R,i){return pr.then(function(){return one(L,W,H,R,rec).then(function(c){if(c)reads.push(c);onLine&&onLine(i+1,lines.length)})})},Promise.resolve())
      .then(function(){return pick(reads,known||[])})}
  function stop(){if(wp){var p=wp;wp=null;p.then(function(w){w.terminate()},function(){})}}
  return {read:read,stop:stop,fix:fix,pick:pick,pgm:pgm,warm:function(){return worker()},root:function(r){ROOT=r}}
})();
if(typeof module!=='undefined')module.exports=OCR;
