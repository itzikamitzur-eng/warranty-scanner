/* carton scanner: finds many barcodes in one photo. Runs as a Web Worker, or in the page as a fallback. */
const CW_VER='24';
if(typeof importScripts==='function'&&typeof window==='undefined'){const q=self.location.search||'';importScripts('zxing.min.js'+q,'dense128.js'+q)}
function findBoxes(L,W,H,vertical,target){
  const s=Math.max(1,Math.round(Math.max(W,H)/(target||1000))),w=Math.floor(W/s),h=Math.floor(H/s),g=new Float32Array(w*h);
  for(let y=1;y<h-1;y++)for(let x=1;x<w-1;x++){const X=x*s,Y=y*s,gx=Math.abs(L[Y*W+X+s]-L[Y*W+X-s]),gy=Math.abs(L[(Y+s)*W+X]-L[(Y-s)*W+X]);g[y*w+x]=Math.max(0,vertical?gy-gx:gx-gy)}
  const rx=vertical?Math.max(2,Math.round(w/250)):Math.max(3,Math.round(w/120)),ry=vertical?Math.max(3,Math.round(w/120)):Math.max(2,Math.round(w/250)),b=new Float32Array(w*h),b2=new Float32Array(w*h);
  for(let y=0;y<h;y++){let a=0;for(let x=0;x<w;x++){a+=g[y*w+x];if(x>2*rx)a-=g[y*w+x-2*rx-1];b[y*w+Math.max(0,x-rx)]=a}}
  for(let x=0;x<w;x++){let a=0;for(let y=0;y<h;y++){a+=b[y*w+x];if(y>2*ry)a-=b[(y-2*ry-1)*w+x];b2[Math.max(0,y-ry)*w+x]=a}}
  let mean=0;for(let i=0;i<b2.length;i++)mean+=b2[i];mean/=b2.length;let sd=0;for(let i=0;i<b2.length;i++)sd+=(b2[i]-mean)**2;sd=Math.sqrt(sd/b2.length);
  const th=mean+sd,m=new Uint8Array(w*h);for(let i=0;i<w*h;i++)m[i]=b2[i]>th?1:0;
  const lab=new Int32Array(w*h),boxes=[],st=[];let n=0;
  for(let i=0;i<w*h;i++){if(!m[i]||lab[i])continue;n++;let x1=1e9,y1=1e9,x2=-1,y2=-1,cnt=0;st.push(i);lab[i]=n;
    while(st.length){const j=st.pop(),x=j%w,y=(j/w)|0;cnt++;if(x<x1)x1=x;if(x>x2)x2=x;if(y<y1)y1=y;if(y>y2)y2=y;
      for(const k of [j-1,j+1,j-w,j+w]){if(k>=0&&k<w*h&&m[k]&&!lab[k]&&Math.abs((k%w)-x)<=1){lab[k]=n;st.push(k)}}}
    const bw=x2-x1+1,bh=y2-y1+1,long=vertical?bh:bw,short=vertical?bw:bh,dim=vertical?h:w;
    if(cnt>40&&long>dim*0.06&&long>short*1.3)boxes.push([x1*s,y1*s,x2*s+s,y2*s+s])}
  return boxes}
function decode1(L,W,H,x1,y1,x2,y2,rot,fx,fy){
  const a=rot?(y2-y1):(x2-x1),c=rot?(x2-x1):(y2-y1),pa=a*fx,pc=c*fy;
  if(rot){y1-=pa;y2+=pa;x1-=pc;x2+=pc}else{x1-=pa;x2+=pa;y1-=pc;y2+=pc}
  x1=Math.max(0,x1|0);x2=Math.min(W,x2|0);y1=Math.max(0,y1|0);y2=Math.min(H,y2|0);
  let w=x2-x1,h=y2-y1;if(w<8||h<8)return null;let t=new Uint8ClampedArray(w*h);for(let y=0;y<h;y++)t.set(L.subarray((y1+y)*W+x1,(y1+y)*W+x2),y*w);
  if(rot){const r=new Uint8ClampedArray(w*h);for(let y=0;y<h;y++)for(let x=0;x<w;x++)r[x*h+(h-1-y)]=t[y*w+x];t=r;const q=w;w=h;h=q}
  const rd=new ZXing.MultiFormatReader();rd.setHints(new Map([[ZXing.DecodeHintType.TRY_HARDER,true]]));
  for(const B of [ZXing.HybridBinarizer,ZXing.GlobalHistogramBinarizer]){try{return rd.decode(new ZXing.BinaryBitmap(new B(new ZXing.RGBLuminanceSource(t,w,h)))).getText()}catch(e){}}return null}
// analysis-by-synthesis Code128: match blurred ideal symbol templates against a 1D profile (handles blur, faded thin bars, low resolution)
const C128T=new Map();
function c128Synth(p){
  const P=ZXing.Code128Reader.CODE_PATTERNS,n=p.length;if(n<40)return null;
  const srt=Array.from(p).sort((a,b)=>a-b),lo=srt[(n*0.03)|0],hi=srt[(n*0.97)|0];if(hi-lo<30)return null;
  const d=Float32Array.from(p,v=>Math.min(1,Math.max(0,(hi-v)/(hi-lo))));
  let x0=-1,xe=-1;for(let i=0;i<n;i++)if(d[i]>0.5){x0=i;break}for(let i=n-1;i>=0;i--)if(d[i]>0.5){xe=i+1;break}if(x0<0||xe-x0<30)return null;
  const erf=x=>{const t=1/(1+0.3275911*Math.abs(x)),y=1-(((((1.061405429*t-1.453152027)*t)+1.421413741)*t-0.284496736)*t+0.254829592)*t*Math.exp(-x*x);return x>=0?y:-y};
  const at=x=>{if(x<=0)return d[0];if(x>=n-1)return d[n-1];const q=x|0,r=x-q;return d[q]*(1-r)+d[q+1]*r};
  const tmpl=(pat,mw,s,N)=>{const A=new Float32Array(N);let m=0;for(let i=0;i<N;i++){const x=i+0.5;let v=0,pos=0;for(let k=0;k<pat.length;k+=2){const a=pos*mw,b=(pos+pat[k])*mw;v+=0.5*(erf((b-x)/(s*1.4142))-erf((a-x)/(s*1.4142)));pos+=pat[k]+(pat[k+1]||0)}A[i]=v;m+=v}
    m/=N;let q=0;for(let i=0;i<N;i++){A[i]-=m;q+=A[i]*A[i]}q=Math.sqrt(q)+1e-9;for(let i=0;i<N;i++)A[i]/=q;return A};
  let best=null;
  for(const S of [6,10,7,8,9,11,12,5,4,13,14]){const tot=11*S+13,mw0=(xe-x0)/tot;if(mw0<0.9)continue;
    for(const sg of [0.45,0.7]){const s=sg*mw0,mfs=[0.97,1,1.03],T=mfs.map(mf=>{const mw=Math.round(mw0*mf*50)/50,N=Math.round(11*mw),key=mw+'|'+sg+'|';return {mf:mw/mw0,N,t:c=>{const k=key+c;let v=C128T.get(k);if(!v){v=tmpl(P[c],mw,sg*mw,N);C128T.set(k,v)}return v}}});
      const look=(pos,c0,c1)=>{let bc=-1,bv=-2,bsh=0,bmw=mw0;
        for(const sh of [-0.4,-0.2,0,0.2,0.4])for(const {mf,N,t} of T){const st=pos+sh*mw0,B=new Float32Array(N);let m=0;for(let i=0;i<N;i++){B[i]=at(st+i+0.5);m+=B[i]}m/=N;let q=0;for(let i=0;i<N;i++){B[i]-=m;q+=B[i]*B[i]}q=Math.sqrt(q)+1e-9;
          for(let c=c0;c<c1;c++){const A=t(c);let r=0;for(let i=0;i<N;i++)r+=A[i]*B[i];r/=q;if(r>bv){bv=r;bc=c;bsh=sh;bmw=mw0*mf}}}
        return {bc,bv,next:pos+bsh*mw0+11*bmw}};
      let pos=x0,codes=[],score=0,minv=1,chkPos=0,chkV=0;
      let bad=false;for(let k=0;k<S;k++){if(k===S-1)chkPos=pos;const r=look(pos,k===0?103:0,k===0?106:103);if(r.bv<(k===0?0.8:0.6)){bad=true;break}codes.push(r.bc);score+=r.bv;if(k<S-1)minv=Math.min(minv,r.bv);else chkV=r.bv;pos=r.next}
      const N=Math.round(13*mw0),A=tmpl(P[106],mw0,s,N),B=new Float32Array(N);let m=0;for(let i=0;i<N;i++){B[i]=at(pos+i+0.5);m+=B[i]}m/=N;let q=0,sr=0;for(let i=0;i<N;i++){B[i]-=m;q+=B[i]*B[i]}q=Math.sqrt(q)+1e-9;for(let i=0;i<N;i++)sr+=A[i]*B[i]/q;
      if(bad)continue;let sum=codes[0];for(let k=1;k<S-1;k++)sum+=codes[k]*k;
      if(sum%103!==codes[S-1]&&minv>0.85&&sr>0.8){const e=look(chkPos,sum%103,sum%103+1);if(e.bv>0.8&&e.bv>chkV-0.1){codes[S-1]=sum%103;score+=e.bv-chkV}}
      if(sum%103===codes[S-1]&&sr>0.6){const sc=(score+sr)/(S+1);if(!best||sc>best.sc)best={sc,codes:codes.slice(),S}}}
    if(best&&best.sc>0.9)break}
  if(!best||best.sc<0.85)return null;
  let set=best.codes[0]===105?'C':best.codes[0]===104?'B':'A',out='';
  for(const c of best.codes.slice(1,-1)){if(set==='C'){if(c<100)out+=String(c).padStart(2,'0');else if(c===100)set='B';else if(c===101)set='A'}
    else{if(c===99)set='C';else if(c===100&&set==='A')set='B';else if(c===101&&set==='B')set='A';else if(c<96)out+=String.fromCharCode(set==='B'?c+32:(c<64?c+32:c-64))}}
  return out||null}
function decodeSynth(L,W,H,x1,y1,x2,y2,rot,fx){
  const a=rot?(y2-y1):(x2-x1),c=rot?(x2-x1):(y2-y1),pa=a*fx;
  const A1=Math.max(0,((rot?y1:x1)-pa)|0),A2=Math.min(rot?H:W,((rot?y2:x2)+pa)|0),C1=(rot?x1:y1)|0,n=A2-A1;if(n<40||c<6)return null;
  const at=(i,j)=>rot?L[(A1+i)*W+C1+j]:L[(C1+j)*W+A1+i];
  for(const [b1,b2] of [[0.2,0.8],[0.05,0.5],[0.5,0.95]]){const j1=Math.floor(c*b1),j2=Math.max(j1+2,Math.ceil(c*b2)),col=new Array(j2-j1),p=new Float32Array(n);
    for(let i=0;i<n;i++){for(let j=j1;j<j2;j++)col[j-j1]=at(i,j);col.sort((u,v)=>u-v);p[i]=col[col.length>>1]}
    let r=c128Synth(p);if(r)return r;r=c128Synth(p.slice().reverse());if(r)return r}
  return null}
function cartonScan(L,W,H,onCode,onProgress,onLines,skip){
  const found=new Set(),jobs=[],seen=[];
  const iou=(a,b)=>{const x1=Math.max(a[0],b[0]),y1=Math.max(a[1],b[1]),x2=Math.min(a[2],b[2]),y2=Math.min(a[3],b[3]);const i=Math.max(0,x2-x1)*Math.max(0,y2-y1);return i/((a[2]-a[0])*(a[3]-a[1])+(b[2]-b[0])*(b[3]-b[1])-i)};
  const add=(b,v)=>{if(seen.some(o=>o[1]===v&&iou(o[0],b)>0.8))return;seen.push([b,v]);jobs.push([b,v])};
  for(const t of [1000,650,1500])for(const v of [false,true]){const bs=findBoxes(L,W,H,v,t);bs.forEach(b=>add(b,v));
    // a barcode split in two by a gap/scratch: also try the joined box
    for(const a of bs)for(const b of bs){if(a===b)continue;const A=v?[a[1],a[3],a[0],a[2]]:[a[0],a[2],a[1],a[3]],B=v?[b[1],b[3],b[0],b[2]]:[b[0],b[2],b[1],b[3]];
      const ov=Math.min(A[3],B[3])-Math.max(A[2],B[2]),gap=B[0]-A[1];if(gap>=0&&gap<(A[1]-A[0]+B[1]-B[0])*0.15&&ov>0.6*Math.min(A[3]-A[2],B[3]-B[2]))add([Math.min(a[0],b[0]),Math.min(a[1],b[1]),Math.max(a[2],b[2]),Math.max(a[3],b[3])],v)}}
  const hit=c=>{if(c&&!found.has(c)){found.add(c);onCode(c)}return !!c};
  // labels with faint thin bars (thermal printers): read along scanlines first
  const dBoxes=[],dCodes=[],zBoxes=[];
  if(typeof D128!=='undefined'){try{const got=c=>{dCodes.push(c);hit(c)};D128.scan(L,W,H,got,{boxes:dBoxes});if(!dCodes.length)D128.scan(L,W,H,got,{vertical:true,horizontal:false,boxes:dBoxes})}catch(e){}}
  onProgress(0.15);
  // a region already read by the line reader is not decoded again; another read of nearly the same text there is a misread
  const covered=b=>{const A=(b[2]-b[0])*(b[3]-b[1]);if(A<=0)return false;let c=0;for(const d of dBoxes){const x1=Math.max(b[0],d[0]-20),y1=Math.max(b[1],d[1]-20),x2=Math.min(b[2],d[2]+20),y2=Math.min(b[3],d[3]+20);if(x2>x1&&y2>y1)c+=(x2-x1)*(y2-y1)}return c>0.5*A};
  const near=c=>dCodes.some(d=>{if(d.length!==c.length)return false;let k=0;for(let i=0;i<c.length;i++)if(c[i]!==d[i])k++;return k>0&&k<=4});
  const touches=b=>dBoxes.some(d=>b[0]<d[2]+20&&d[0]-20<b[2]&&b[1]<d[3]+20&&d[1]-20<b[3]);
  const hit0=hit,hitZ=c=>c&&!near(c)?hit0(c):false;
  jobs.forEach(([b,v],i)=>{
    if(covered(b)){zBoxes.push(b);onProgress(0.15+0.85*(i+1)/jobs.length);return}
    const hit=touches(b)?hitZ:hit0;let ok=false;for(const [fx,fy] of [[0.05,0.15],[0,0.1],[-0.02,0.1],[-0.04,0.1],[0.02,0.3],[-0.06,0.1],[0.1,0.2],[0.15,0.5]]){if(hit(decode1(L,W,H,b[0],b[1],b[2],b[3],v,fx,fy))){ok=true;zBoxes.push(b);break}}
    if(!ok)for(const fx of [0.04])if(hit(decodeSynth(L,W,H,b[0],b[1],b[2],b[3],v,fx))){ok=true;zBoxes.push(b);break}
    // merged region (several labels stuck together): sweep thin strips across it
    const long=v?b[3]-b[1]:b[2]-b[0],short=v?b[2]-b[0]:b[3]-b[1];
    if(short>long*0.35){const th=long*0.22,step=long*0.07;for(let o=0;o+th<=short+step;o+=step){const bb=v?[b[0]+o,b[1],b[0]+o+th,b[3]]:[b[0],b[1]+o,b[2],b[1]+o+th];if(hit(decode1(L,W,H,bb[0],bb[1],bb[2],bb[3],v,0.05,0)))zBoxes.push(bb)}}
    onProgress(0.15+0.85*(i+1)/jobs.length)});
  // v21: printed serial lines next to bars that nothing could read: the page reads them with OCR
  if(onLines&&typeof D128!=='undefined'&&D128.lines){try{let ls=D128.lines(L,W,H,dBoxes.concat(zBoxes,skip||[]));if(ls.length)onLines(ls,0);
    // nothing at all: maybe the labels stand sideways in the photo. Look again a quarter turn round.
    else if(!found.size&&!(skip&&skip.length)&&D128.rot90){ls=D128.lines(D128.rot90(L,W,H),H,W,[]);if(ls.length)onLines(ls,90)}}catch(e){}}
  return jobs.length}
if(typeof window==='undefined'){onmessage=e=>{const {L,W,H,skip}=e.data;postMessage({ver:CW_VER});try{const n=cartonScan(L,W,H,c=>postMessage({code:c}),p=>postMessage({progress:p}),(ls,rot)=>postMessage({lines:ls,rot}),skip);postMessage({done:true,regions:n})}catch(err){postMessage({done:true,error:String(err&&err.message||err)})}}}
