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
  // R may carry a slope and its centre (tilted labels): sample along the slant
  function pgm(L,W,H,R,px){var h0=R[3]-R[1],sc=px/h0,pad=Math.round(h0*0.5),x1=R[0],x2=R[2],y1=R[1]-pad,y2=R[3]+pad,sl=R[4]||0,cx=R[5]||0;
    var w=Math.round((x2-x1)*sc),h=Math.round((y2-y1)*sc),hd='P5\n'+w+' '+h+'\n255\n',o=new Uint8Array(hd.length+w*h);
    for(var i=0;i<hd.length;i++)o[i]=hd.charCodeAt(i);var b=hd.length;
    for(var y=0;y<h;y++){var fy0=y/sc+y1;
      for(var x=0;x<w;x++){var fx=x/sc+x1,fy=Math.min(H-1.001,Math.max(0,fy0+sl*(fx-cx))),y0=Math.min(H-2,Math.floor(fy)),ay=fy-y0,x0=Math.min(W-2,Math.floor(fx)),ax=fx-x0,i0=y0*W+x0;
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
  // one text line, read at a few sizes; the readings are returned cleaned up, for the vote in decide()
  function one(L,W,H,R,rec,pxs){var raw=[];return pxs.reduce(function(pr,px){return pr.then(function(){return rec(pgm(L,W,H,R,px)).then(function(t){raw.push(String(t||'').toUpperCase().replace(/[^A-Z0-9]/g,''))},function(){raw.push('')})})},Promise.resolve()).then(function(){return raw})}
  // the vote. Three readings: keep it when two agree and none says otherwise. Six readings (a line that was not
  // settled by three): keep it when at least four agree and the rest are at most half of that.
  // With h (the photo's shared start, below), a reading of the wrong length (a letter doubled or split) may not
  // outvote a clean one, but it doesn't veto either.
  function decide(raw,h,six){var c={},clean={},n=h?h.length+4:0,got=0;
    raw.forEach(function(r){var a=h?align(r,h):fix(r);if(!a)return;got++;c[a]=(c[a]||0)+1;if(!h||r.length===n)clean[a]=1});
    var ks=Object.keys(c).sort(function(a,b){return c[b]-c[a]}),w=ks[0],rest=0;if(!w)return {code:null,got:0};ks.slice(1).forEach(function(k){rest+=c[k]});
    var okk=six?c[w]>=4&&rest*2<=c[w]:c[w]>=2&&!ks.slice(1).some(function(k){return clean[k]||c[k]>=c[w]});
    return {code:okk?w:null,got:got}}
  // v24: labels on one carton photo share the product letters and the date part (VQB 202601 ....); only the last
  // 4 digits change. Blurry print turns V into Y, Q into A, 6 into 0 the same way at every size, so agreement
  // alone can't catch it. When most labels agree on that shared start, a line that differs from it only by such
  // look-alike characters or an extra character (at most 3 in all; every character of the start must be there)
  // is read as that start plus its own last 4 digits. A different letter that
  // is not a look-alike (VQR next to VQB) is never changed.
  var LIKE={};('VY QA QO Q0 O0 D0 QD XY XK 60 6G 68 8B 80 83 5S 56 1I 17 7T 2Z 27 0U 0C').split(' ').forEach(function(p){LIKE[p]=LIKE[p[1]+p[0]]=1});
  var DIG={O:'0',Q:'0',D:'0',U:'0',C:'0',I:'1',T:'7',Z:'2',S:'5',G:'6',B:'8'};
  function head(c){var m=SER.exec(c);return m?m[1]+m[2].slice(0,6):null}
  function align(r,h){var n=r.length,m=h.length;if(n<m+4)return null;var D=[];for(var i=0;i<=n;i++){D.push(new Array(m+1).fill(99));}
    for(var i=0;i<=n;i++)for(var j=0;j<=m;j++){if(!i&&!j){D[0][0]=0;continue}var v=99;
      if(i&&j)v=Math.min(v,D[i-1][j-1]+(r[i-1]===h[j-1]?0:LIKE[r[i-1]+h[j-1]]?1:4));
      if(i)v=Math.min(v,D[i-1][j]+1);D[i][j]=v}
    var i=n-4,t=r.slice(i);if(i<0||D[i][m]>3)return null;t=t.replace(/[A-Z]/g,function(ch){return DIG[ch]||'x'});return /^\d{4}$/.test(t)?h+t:null}
  function family(res,known){var cnt={};known.concat(known,res.map(function(x){return x.code}).filter(Boolean)).forEach(function(c){var h=head(c);if(h)cnt[h]=(cnt[h]||0)+1});
    var hs=Object.keys(cnt).sort(function(a,b){return cnt[b]-cnt[a]});if(!hs.length||cnt[hs[0]]<2||(hs[1]&&cnt[hs[1]]>=cnt[hs[0]]))return null;return hs[0]}
  // lines: text-line boxes from D128.lines; known: codes already read from the bars of this photo
  function read(L,W,H,lines,known,onLine,rec){known=known||[];
    rec=rec||function(img){return worker().then(function(w){return w.recognize(img)}).then(function(r){return r.data.text})};
    var res=[];return lines.reduce(function(pr,R,i){return pr.then(function(){return one(L,W,H,R,rec,[32,40,56]).then(function(raw){res.push({raw:raw,code:decide(raw,null).code});onLine&&onLine(i+1,lines.length)})})},Promise.resolve())
      .then(function(){var h=family(res,known),reads=[];
        return res.reduce(function(pr,x,i){return pr.then(function(){var d=decide(x.raw,h);
          if(d.code||d.got<2){if(d.code)reads.push(d.code);else if(x.code)reads.push(x.code);return}
          // not settled: read three more sizes and vote again
          return one(L,W,H,lines[i],rec,[24,48,64]).then(function(more){var e=decide(x.raw.concat(more),h,true);if(e.code)reads.push(e.code);else if(x.code)reads.push(x.code)})})},Promise.resolve())
        .then(function(){return pick(reads,known)})})}
  function stop(){if(wp){var p=wp;wp=null;p.then(function(w){w.terminate()},function(){})}}
  return {read:read,stop:stop,fix:fix,pick:pick,align:align,pgm:pgm,warm:function(){return worker()},root:function(r){ROOT=r}}
})();
if(typeof module!=='undefined')module.exports=OCR;
