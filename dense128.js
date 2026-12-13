/* dense128: reads Code 128 labels whose thin bars print faint or thin (thermal labels),
   which ZXing misses. Finds bar centres along scanlines and fits Code 128 symbols by
   bar position plus width, then checks the checksum. Works on a luminance array. */
var D128=(function(){
  var C=['212222','222122','222221','121223','121322','131222','122213','122312','132212','221213','221312','231212','112232','122132','122231','113222','123122','123221','223211','221132','221231','213212','223112','312131','311222','321122','321221','312212','322112','322211','212123','212321','232121','111323','131123','131321','112313','132113','132311','211313','231113','231311','112133','112331','132131','113123','113321','133121','313121','211331','231131','213113','213311','213131','311123','311321','331121','312113','312311','332111','314111','221411','431111','111224','111422','121124','121421','141122','141221','112214','112412','122114','122411','142112','142211','241211','221114','413111','241112','134111','111242','121142','121241','114212','124112','124211','411212','421112','421211','212141','214121','412121','111143','111341','131141','114113','114311','411113','411311','113141','114131','311141','411131','211412','211214','211232'];
  var P=C.map(function(s){var r=s.split('').map(Number);return {r:r,c:[r[0]/2,r[0]+r[1]+r[2]/2,r[0]+r[1]+r[2]+r[3]+r[4]/2]}});
  var STOPC=[1,6.5,9.5,12],STOPW=[2,3,1,2],NX=1,AMB=0,NEAR=0;
  function minima(p,a,b){var out=[];for(var i=Math.max(a,3);i<Math.min(b,p.length-3);i++){if(p[i]<=p[i-1]&&p[i]<p[i+1]){var lo=Math.max(0,i-7),hi=Math.min(p.length-1,i+7),mx=0;for(var k=lo;k<=hi;k++)if(p[k]>mx)mx=p[k];if(mx-p[i]>=14)out.push(i)}}return out}
  function bars(p,ms,white,black){
    var segs=[],ct=white-black;
    for(var t=0;t<ms.length;t++){var i=ms[t];
      if(segs.length){var last=segs[segs.length-1],j=last[last.length-1],mx=0;for(var k=j;k<=i;k++)if(p[k]>mx)mx=p[k];if(mx-Math.max(p[j],p[i])<0.06*ct){last.push(i);continue}}
      segs.push([i])}
    var bounds=[Math.max(0,segs[0][0]-10)];
    for(var s=0;s+1<segs.length;s++){var a=segs[s][segs[s].length-1],b=segs[s+1][0],bi=a,bv=-1;for(var k=a;k<=b;k++)if(p[k]>bv){bv=p[k];bi=k}bounds.push(bi)}
    bounds.push(Math.min(p.length-1,segs[segs.length-1][segs[segs.length-1].length-1]+10));
    var out=[];for(var s=0;s<segs.length;s++){var lo=bounds[s],hi=bounds[s+1],sum=0,mom=0;for(var k=lo;k<=hi;k++){var d=Math.max(0,white-p[k]);sum+=d;mom+=d*k}
      if(sum<=0)continue;out.push({c:mom/sum,w:sum/ct})}
    return out}
  function fitLine(X,Y){var sx=0,sy=0,sxx=0,sxy=0,N=X.length;for(var k=0;k<N;k++){sx+=X[k];sy+=Y[k];sxx+=X[k]*X[k];sxy+=X[k]*Y[k]}var m=(N*sxy-sx*sy)/(N*sxx-sx*sx);return [(sy-m*sx)/N,m]}
  function fitQuad(X,Y){var S=[0,0,0,0,0],T=[0,0,0];for(var k=0;k<X.length;k++){var u=X[k]/100,u2=u*u;S[0]++;S[1]+=u;S[2]+=u2;S[3]+=u2*u;S[4]+=u2*u2;T[0]+=Y[k];T[1]+=Y[k]*u;T[2]+=Y[k]*u2}
    var A=[[S[0],S[1],S[2],T[0]],[S[1],S[2],S[3],T[1]],[S[2],S[3],S[4],T[2]]];
    for(var i=0;i<3;i++){var mx=i;for(var k=i+1;k<3;k++)if(Math.abs(A[k][i])>Math.abs(A[mx][i]))mx=k;var t=A[i];A[i]=A[mx];A[mx]=t;if(!A[i][i])return null;for(var k=i+1;k<3;k++){var f=A[k][i]/A[i][i];for(var j=i;j<4;j++)A[k][j]-=f*A[i][j]}}
    var x=[0,0,0];for(var i=2;i>=0;i--){var t=A[i][3];for(var j=i+1;j<3;j++)t-=A[i][j]*x[j];x[i]=t/A[i][i]}return [x[0],x[1]/100,x[2]/10000]}
  function decodeWith(c,w,ns,x0,m){
    var cands,wa=1,wb=-0.5,qa=x0,qb=m,qc=0;
    function pos(u){return qa+qb*u+qc*u*u}
    for(var it=0;it<4;it++){cands=[];var X=[],Y=[],KX=[],KY=[];
      for(var s=0;s<ns;s++){var u0=11*s,base=pos(u0),mm=qb+2*qc*(u0+5.5),list=[];
        var c0=(c[3*s]-base)/mm,c1=(c[3*s+1]-base)/mm,c2=(c[3*s+2]-base)/mm,w0=(w[3*s]/mm-wb)/wa,w1=(w[3*s+1]/mm-wb)/wa,w2=(w[3*s+2]/mm-wb)/wa;
        for(var v=0;v<106;v++){var pt=P[v],pc=pt.c,pr=pt.r,a0=c0-pc[0],a1=c1-pc[1],a2=c2-pc[2],b0=w0-pr[0],b1=w1-pr[2],b2=w2-pr[4];
          var e=a0*a0+a1*a1+a2*a2+0.5*(b0*b0+b1*b1+b2*b2);
          if(list.length<5||e<list[list.length-1][0]){var q=list.length<5?list.length:4;while(q>0&&list[q-1][0]>e){list[q]=list[q-1];q--}list[q]=[e,v];if(list.length>5)list.length=5}}
        cands.push(list);
        var bp=P[list[0][1]];for(var j=0;j<3;j++){X.push(11*s+bp.c[j]);Y.push(c[3*s+j]);KX.push(bp.r[2*j]);KY.push(w[3*s+j]/mm)}}
      for(var j=0;j<4;j++){X.push(11*ns+STOPC[j]);Y.push(c[3*ns+j]);KX.push(STOPW[j]);KY.push(w[3*ns+j]/(qb+2*qc*(11*ns+6)))}
      if(it===0&&cands[0][0][0]>2.5)return null;
      var f=it===0?null:fitQuad(X,Y);if(f&&Math.abs(f[2]*11*ns)<0.15*f[1]){qa=f[0];qb=f[1];qc=f[2]}else{var g=fitLine(X,Y);qa=g[0];qb=g[1];qc=0}
      if(it<3){var g=fitLine(KX,KY);if(g[1]>0.6&&g[1]<1.3&&g[0]>-1.6&&g[0]<0.4){wa=g[1];wb=g[0]}}}
    x0=qa;m=qb;
    var se=0,mE=qb+2*qc*11*ns;for(var j=0;j<4;j++){var d=(c[3*ns+j]-pos(11*ns+STOPC[j]))/mE;se+=d*d}if(se>1.2)return null;NEAR=1;
    var best=null,starts=cands[0].filter(function(x){return x[1]>=103&&x[1]<=105&&x[0]<1.2});
    for(var t=0;t<starts.length;t++){var dp={};dp[starts[t][1]%103]=[starts[t][0],[starts[t][1]],0];
      for(var k=1;k<ns-1;k++){var nd={};for(var md in dp){var cur=dp[md];for(var q=0;q<cands[k].length;q++){var ce=cands[k][q][0],v=cands[k][q][1];if(v>=103||ce>1.2)continue;
          var nm=(Number(md)+k*v)%103,ne=cur[0]+ce,nx=cur[2]+(q>0?1:0);if(nx>NX)continue;if(!nd[nm]||ne<nd[nm][0])nd[nm]=[ne,cur[1].concat([v]),nx]}}dp=nd}
      var last=cands[ns-1];for(var q=0;q<last.length;q++){var ce=last[q][0],v=last[q][1];if(v>=103||ce>1.2)continue;var hit=dp[v];if(!hit)continue;var nx=hit[2]+(q>0?1:0);if(nx>NX)continue;
        var tot=hit[0]+ce;if(!best||tot<best[0])best=[tot,hit[1].concat([v])]}}
    if(!best||best[0]/ns>0.45)return null;return {vals:best[1],err:best[0]/ns}}
  function decodeBars(bs,rev){
    var n=bs.length;if(n<16||(n-4)%3)return null;var ns=(n-4)/3,M=11*ns+13;
    var c=new Array(n),w=new Array(n);for(var i=0;i<n;i++){var b=rev?bs[n-1-i]:bs[i];c[i]=rev?bs[n-1].c-b.c+bs[0].c:b.c;w[i]=b.w}
    var o=c[0];for(var i=0;i<n;i++)c[i]-=o;
    var inits=[],m0=(c[n-1]-c[0])/(M-2);inits.push([-m0,m0]);
    for(var st=103;st<=105;st++){var X=[],Y=[];for(var j=0;j<3;j++){X.push(P[st].c[j]);Y.push(c[j])}for(var j=0;j<4;j++){X.push(11*ns+STOPC[j]);Y.push(c[3*ns+j])}inits.push(fitLine(X,Y))}
    var best=null,tried={};NEAR=0;
    for(var pass=0;pass<2&&!best&&(pass===0||NEAR);pass++)for(var i=0;i<inits.length;i++){for(var d=pass?-2:0;d<=(pass?2:0);d++){if(pass&&!d)continue;var m=inits[i][1]*(1+d*0.003),x0=inits[i][0];var r=decodeWith(c,w,ns,x0,m);if(r){var k=r.vals.join(',');if(!tried[k])tried[k]=r;if(!best||r.err<best.err)best=r}}}
    if(!best)return null;
    for(var k in tried){var r=tried[k];if(r!==best&&r.err<best.err+AMB)return null}
    return best.vals}
  function text(vals){var cs={103:'A',104:'B',105:'C'}[vals[0]],out='';
    for(var i=1;i<vals.length-1;i++){var v=vals[i];if(v===99&&cs!=='C'){cs='C';continue}if(v===100&&cs!=='B'){cs='B';continue}if(v===101&&cs!=='A'){cs='A';continue}
      if(v>=96)continue;if(cs==='C')out+=(v<10?'0':'')+v;else if(cs==='B')out+=String.fromCharCode(v+32);else out+=v<64?String.fromCharCode(v+32):String.fromCharCode(v-64)}
    return out}
  function readProfile(p){
    // split the line into groups of bars separated by quiet zones, try each group
    var ms=minima(p,0,p.length);if(ms.length<16)return [];
    var gaps=[];for(var i=1;i<ms.length;i++)gaps.push(ms[i]-ms[i-1]);var sg=gaps.slice().sort(function(a,b){return a-b}),med=sg[sg.length>>1];
    var groups=[],g=[ms[0]];for(var i=1;i<ms.length;i++){if(ms[i]-ms[i-1]>Math.max(18,4*med)){groups.push(g);g=[]}g.push(ms[i])}groups.push(g);
    var res=[];
    for(var q=0;q<groups.length;q++){var G=groups[q];if(G.length<16)continue;
      var a=Math.max(0,G[0]-12),b=Math.min(p.length-1,G[G.length-1]+12),vals=[];for(var k=a;k<=b;k++)vals.push(p[k]);vals.sort(function(x,y){return x-y});
      var white=vals[Math.floor(vals.length*0.97)],black=vals[Math.floor(vals.length*0.03)];if(white-black<50)continue;
      var bs0=bars(p,G,white,black),variants=[bs0],cl=clean(bs0);if(cl.length!==bs0.length)variants.push(cl);
      for(var vi=0;vi<variants.length;vi++){var bs=variants[vi],ok=false;
      for(var drop=0;drop<3;drop++){var tries=drop===0?[bs]:drop===1?[bs.slice(1),bs.slice(0,-1)]:[bs.slice(1,-1),bs.slice(2),bs.slice(0,-2)];
        for(var t=0;t<tries.length&&!ok;t++){var arr=tries[t];if(arr.length<16||(arr.length-4)%3)continue;
          for(var rv=0;rv<2&&!ok;rv++){var r=decodeBars(arr,rv===1);if(r){var tx=text(r);if(tx){res.push(tx);res.where=res.where||[];res.where.push([a,b]);ok=true}}}}
        if(ok)break}
      if(ok)break}}
    return res}
  // drop specks that are much thinner than real bars, and join a bar that was split in two
  function clean(bs){if(bs.length<16)return bs;var ws=bs.map(function(b){return b.w}).sort(function(a,b){return a-b}),q=ws[Math.floor(ws.length*0.25)];
    var a=bs.filter(function(b){return b.w>=0.35*q});if(a.length<16)return bs;
    var m=(a[a.length-1].c-a[0].c)/((a.length-4)/3*11+11),out=[a[0]];
    for(var i=1;i<a.length;i++){var l=out[out.length-1];if(a[i].c-l.c<1.3*m){var W=l.w+a[i].w;out[out.length-1]={c:(l.c*l.w+a[i].c*a[i].w)/W,w:W}}else out.push(a[i])}
    return out}
  // scan a luminance image along horizontal bands (and vertical when asked). onCode(text) gets codes seen on 2+ bands.
  function scan(L,W,H,onCode,opt){opt=opt||{};var band=opt.band||8,step=opt.step||6,seen={},done={};
    var OK=opt.ok||/^[A-Za-z0-9\-]{4,40}$/,box={};
    // box[t]=[x1,y1,x2,y2] of where the code was read, for callers that want to skip that area
    function add(t,ab,o,vert){if(!OK.test(t))return;seen[t]=(seen[t]||0)+1;var r=vert?[o,ab[0],o+band,ab[1]]:[ab[0],o,ab[1],o+band],q=box[t];
      box[t]=q?[Math.min(q[0],r[0]),Math.min(q[1],r[1]),Math.max(q[2],r[2]),Math.max(q[3],r[3])]:r;
      if(seen[t]>=(opt.need||2)&&!done[t]){done[t]=1;onCode(t,box)}}
    var p=new Float32Array(W);
    if(opt.horizontal!==false)for(var y=0;y+band<=H;y+=step){p.fill(0);for(var r=y;r<y+band;r++){var o=r*W;for(var x=0;x<W;x++)p[x]+=L[o+x]}for(var x=0;x<W;x++)p[x]/=band;
      var rs=readProfile(p);for(var k=0;k<rs.length;k++)add(rs[k],rs.where[k],y,false)}
    if(opt.vertical){var q=new Float32Array(H);for(var x=0;x+band<=W;x+=step){q.fill(0);for(var cc=x;cc<x+band;cc++)for(var y=0;y<H;y++)q[y]+=L[y*W+cc];for(var y=0;y<H;y++)q[y]/=band;
      var rs=readProfile(q);for(var k=0;k<rs.length;k++)add(rs[k],rs.where[k],x,true)}}
    if(opt.boxes)opt.boxes.push.apply(opt.boxes,Object.keys(done).map(function(t){return box[t]}));
    return Object.keys(done)}
  return {set:function(o){if('NX' in o)NX=o.NX;if('AMB' in o)AMB=o.AMB},scan:scan,readProfile:readProfile,_:{minima:minima,bars:bars,decodeBars:decodeBars,text:text}};
})();
if(typeof module!=='undefined')module.exports=D128;
