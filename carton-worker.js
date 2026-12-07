/* carton scanner: finds many barcodes in one photo. Runs as a Web Worker, or in the page as a fallback. */
if(typeof importScripts==='function'&&typeof window==='undefined'){importScripts('zxing.min.js')}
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
function cartonScan(L,W,H,onCode,onProgress){
  const found=new Set(),jobs=[],seen=[];
  const iou=(a,b)=>{const x1=Math.max(a[0],b[0]),y1=Math.max(a[1],b[1]),x2=Math.min(a[2],b[2]),y2=Math.min(a[3],b[3]);const i=Math.max(0,x2-x1)*Math.max(0,y2-y1);return i/((a[2]-a[0])*(a[3]-a[1])+(b[2]-b[0])*(b[3]-b[1])-i)};
  for(const t of [1000,650,1500])for(const v of [false,true])for(const b of findBoxes(L,W,H,v,t)){if(seen.some(o=>o[1]===v&&iou(o[0],b)>0.5))continue;seen.push([b,v]);jobs.push([b,v])}
  const hit=c=>{if(c&&!found.has(c)){found.add(c);onCode(c)}return !!c};
  jobs.forEach(([b,v],i)=>{
    let ok=false;for(const [fx,fy] of [[0.05,0.15],[0,0.1],[-0.02,0.1],[-0.04,0.1],[0.02,0.3],[-0.06,0.1],[0.1,0.2],[0.15,0.5]]){if(hit(decode1(L,W,H,b[0],b[1],b[2],b[3],v,fx,fy))){ok=true;break}}
    // merged region (several labels stuck together): sweep thin strips across it
    const long=v?b[3]-b[1]:b[2]-b[0],short=v?b[2]-b[0]:b[3]-b[1];
    if(short>long*0.35){const th=long*0.22,step=long*0.07;for(let o=0;o+th<=short+step;o+=step){const bb=v?[b[0]+o,b[1],b[0]+o+th,b[3]]:[b[0],b[1]+o,b[2],b[1]+o+th];hit(decode1(L,W,H,bb[0],bb[1],bb[2],bb[3],v,0.05,0))}}
    onProgress((i+1)/jobs.length)});
  return jobs.length}
if(typeof window==='undefined'){onmessage=e=>{const {L,W,H}=e.data;try{const n=cartonScan(L,W,H,c=>postMessage({code:c}),p=>postMessage({progress:p}));postMessage({done:true,regions:n})}catch(err){postMessage({done:true,error:String(err&&err.message||err)})}}}
