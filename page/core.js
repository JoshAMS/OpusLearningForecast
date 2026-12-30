/* Decodes the GFS and Euro runs, blends them the way the plan says, and answers "what is it like here at this hour".
   Everything works on lists of points {n, la, lo}, so a map, a city or a whole table use the same code. */
(function(){
const RAD=Math.PI/180,W=720,H=360,wrap=x=>((x+180)%360+360)%360-180,clamp=(x,a,b)=>x<a?a:x>b?b:x;
const dist=(a,b,c,d)=>6371*Math.acos(clamp(Math.sin(a*RAD)*Math.sin(c*RAD)+Math.cos(a*RAD)*Math.cos(c*RAD)*Math.cos((b-d)*RAD),-1,1));
const O=window.OD={wrap,clamp,dist,ready:false};
const SC={T:[108/255,-60],U:[88/255,-50],P:[130/255,935],Z:[1800/255,8000]},LN=Math.log(300)/255;
// opens a saved picture. A bitmap can be closed after reading, so the browser does not keep 230 full-colour copies around
const pic=async u=>{if(window.createImageBitmap)try{const i=u.indexOf(','),b=atob(u.slice(i+1)),a=new Uint8Array(b.length);for(let k=0;k<a.length;k++)a[k]=b.charCodeAt(k);return await createImageBitmap(new Blob([a],{type:u.slice(5,u.indexOf(';'))}))}catch{}const im=new Image();im.src=u;await im.decode();return im},drop=im=>im.close?im.close():im.src='';
// no map of another model goes into the page: GFS, Euro, ICON and HRRR are only scored, in the runs. O.only says so (the parts that could blend them stay asleep)
const script=u=>new Promise((ok,no)=>{if(!document.head)return no(Error('no page'));const s=document.createElement('script');s.src=u;s.onload=()=>ok();s.onerror=()=>no(Error(u+' not read'));document.head.appendChild(s)});
O.load=async function(progress){const only=O.only=!window.OD_GFS;let N0=null;if(only){N0=O.coreNew?await O.coreNew:null;if(!N0){if(!window.OD_CORE)await script('coreown.js');N0=window.OD_CORE}O.run=O.base=O.start=Date.parse(N0.run)-12*36e5}else{O.run=Date.parse(window.OD_GFS.run);O.base=O.start=Date.parse(window.OD_GFS.start)}O.n=0;O.hlast=120;
  const c=document.createElement('canvas');c.width=W;c.height=H;const x=c.getContext('2d',{willReadFrequently:true});let done=0,all=0;
  const src=only?{}:{g:window.OD_GFS,e:window.OD_EURO},IC=window.OD_ICON;if(only)for(const m of 'ge')O[m]={sys:Array.from({length:21},()=>[]),pos:{}};for(const m in src)for(const v of 'TUPRZ')all+=src[m][v].length;all+=only?6:36+80+Object.keys(window.OD_HRRR?.f||{}).length;
  const dec=async u=>{const im=await pic(u);x.drawImage(im,0,0,W,H);const d=x.getImageData(0,0,W,H).data,o=new Uint8Array(W*H);for(let i=0;i<o.length;i++)o[i]=d[i*4];drop(im);progress(++done/all);return o};
  for(const m in src){const D=src[m],M=O[m]={sys:D.systems};for(const v of 'TUPRZ'){M[v]=[];for(const u of D[v])M[v].push(await dec(u))}
    for(const a of M.R)for(let i=0;i<a.length;i++)if(a[i]<7)a[i]=0;
    // five-day mean of each temperature field: only the departure from it moves with the storms, so coasts and mountains stay put
    for(const v of 'TU'){const s=new Float32Array(W*H);for(const a of M[v])for(let i=0;i<s.length;i++)s[i]+=a[i]/21;M[v+'m']=s}
    M.pos={};M.sys.forEach((f,k)=>f.forEach(s=>{(M.pos[s[6]]=M.pos[s[6]]||[])[k]=s}))}
  // ICON has temperature and rain only. Rain frames that could not be fetched are filled from their neighbours and count for less.
  {const I=O.i={T:[],R:[],A:[]};for(const v of 'TR')for(let k=0;k<21;k++)I[v][k]=IC?.[v]?.[k]?await dec(IC[v][k]):null;for(const a of I.R)if(a)for(let i=0;i<a.length;i++)if(a[i]<7)a[i]=0;
    for(let k=0;k<21;k++){I.A[k]=I.R[k]?1:0;if(!I.R[k]&&k>3&&I.R[k-1]&&I.R[k+1]&&I.A[k-1]===1){const a=I.R[k]=new Uint8Array(W*H);for(let i=0;i<a.length;i++)a[i]=(I.R[k-1][i]+I.R[k+1][i])/2;I.A[k]=.4}}}
  roll(0);
  // OLF: OLF's own global physics run, started from observations only
  // A newer run may be waiting in the page's storage: it moves the five-day window forward to 12 hours before that run.
  O.c=null;try{const N=N0||(O.coreNew?await O.coreNew:null);if(N&&(Date.parse(N.run)>=Date.parse(window.OD_CORE?.run||0))){try{await O.setCore(N)}catch(e){console.warn('newer OLF not read',e)}}if(!O.c&&window.OD_CORE)await O.setCore(window.OD_CORE)}catch(e){console.warn('OLF not read',e)}
  O.hrrr=null;if(window.OD_HRRR&&!only)try{await O.setHrrr(window.OD_HRRR,progress?()=>progress(++done/all):0)}catch(e){console.warn('HRRR not read',e)}
  if(window.OD_FINE)try{await O.setFine(window.OD_FINE)}catch(e){console.warn('ground heights not read',e)}
  const D=src.g||window.OD_BASE;O.RH=null;if(D.RH){O.RH=[];for(const u of D.RH)O.RH.push(await dec(u))}O.elev=await dec(D.elev);O.land=await dec(D.land);O.ready=true;
  // the pictures are decoded: let go of the originals
  for(const q of[window.OD_GFS,window.OD_EURO,IC])if(q)for(const v of['T','U','P','R','Z','RH','elev','land','S0'])delete q[v];if(window.OD_HRRR)delete window.OD_HRRR.f};
// the pictures of a run, decoded
const mkCore=O.mkCore=async D=>{if(!(Date.parse(D?.run)<Date.now()+216e5))throw Error('no usable run time');for(const v of 'TUPR')if(!Array.isArray(D[v])||D[v].length<21||D[v].slice(v==='R'?3:0,21).some(u=>typeof u!=='string'))throw Error('run is not complete');
  // its record and scores are extras: keep only entries that make sense
  const ok=x=>typeof x==='number'&&isFinite(x)&&x>=0;D.log=(Array.isArray(D.log)?D.log:[]).filter(r=>r&&ok(r.lead)&&ok(r.t2)&&ok(r.slp));if(D.vs&&!(Array.isArray(D.vs)&&D.vs.every(r=>r&&ok(r.h)&&ok(r.slp)&&ok(r.slpOthers)&&ok(r.slpPersist))))delete D.vs;
  const c=document.createElement('canvas');c.width=W;c.height=H;const x=c.getContext('2d',{willReadFrequently:true}),C={run:Date.parse(D.run),an:Date.parse(D.an)||Date.parse(D.run),made:Date.parse(D.made)||0},dec=async u=>{const im=await pic(u);x.drawImage(im,0,0,W,H);const d=x.getImageData(0,0,W,H).data,o=new Uint8Array(W*H);for(let i=0;i<o.length;i++)o[i]=d[i*4];drop(im);return o};
  for(const v of 'TUPRZH'){C[v]=[];if(D[v])for(const u of D[v])C[v].push(typeof u==='string'&&u.startsWith('data:image/')?await dec(u):null)}if([...C.T,...C.U,...C.P,...C.R.slice(3)].includes(null))throw Error('run is not complete');for(const a of C.R)if(a)for(let i=0;i<a.length;i++)if(a[i]<7)a[i]=0;
  // the maps between those: every 3 hours. A run without them still works
  C.x={};for(const v of 'TUP')if(Array.isArray(D.x?.[v])){C.x[v]=[];for(const u of D.x[v].slice(0,20))C.x[v].push(typeof u==='string'&&u.startsWith('data:image/')?await dec(u):null)}if(Array.isArray(D.R3)){C.R3=[];for(const u of D.R3.slice(0,41)){const a=typeof u==='string'&&u.startsWith('data:image/')?await dec(u):null;if(a)for(let i=0;i<a.length;i++)if(a[i]<7)a[i]=0;C.R3.push(a)}}delete D.x;delete D.R3;
  // heights and humidity come every 12 hours: fill the frames between
  for(const v of 'ZH')for(let k=1;k<20;k++)if(!C[v][k]&&C[v][k-1]&&C[v][k+1]){const a=C[v][k]=new Uint8Array(W*H);for(let i=0;i<a.length;i++)a[i]=(C[v][k-1][i]+C[v][k+1][i])/2}
  return C};
// put a run of OLF in place and line the other models up with its five days
O.setCore=async D=>{const C=await mkCore(D);
  const n=Math.round((C.run-12*36e5-O.base)/216e5);if(n<-8)throw Error('older than the other models');window.OD_CORE=D;for(const v of 'TUPRZH')delete D[v];/* the pictures are decoded now */O.c=C;roll(n)};
const M0=(m,v,k)=>{O[m].all[v][k]=null};// the window only moves forward, so maps from before it can go
function roll(n){const d=n-O.n;O.n=n;O.start=O.base+n*216e5;// each model has its own first hour, so a newer GFS can sit next to an older Euro
  const of=D=>D?.start?Math.round((Date.parse(D.start)-O.base)/216e5):0,F={g:0,e:of(window.OD_EURO),i:of(window.OD_ICON)};O.off=F;O.i.off=F.i;O.last=O.only?{g:-6,e:-6,i:-6}:{g:120-n*6,e:120-(n-F.e)*6,i:120-(n-F.i)*6};if(O.u){O.u.h0-=d*6;O.u.h1-=d*6;O.last.u=O.u.h1}if(O.ak){O.ak.h0-=d*6;O.ak.h1-=d*6}O.hlast=Math.max(-6,O.last.g,O.last.e);// last hour that GFS or Euro still covers
  if(!O.only)for(const m of 'ge'){const M=O[m];M.all=M.all||{T:M.T,U:M.U,P:M.P,R:M.R,Z:M.Z,sys:M.sys};for(const v of 'TUPRZ')M[v]=Array.from({length:21},(_,k)=>M.all[v][clamp(k+n-F[m],0,20)]);M.sys=Array.from({length:21},(_,k)=>M.all.sys[k+n-F[m]]||[]);M.pos={};M.sys.forEach((f,k)=>f.forEach(s=>{(M.pos[s[6]]=M.pos[s[6]]||[])[k]=s}))}
  const I=O.i;I.all=I.all||{T:I.T,R:I.R,A:I.A};I.f0=Math.max(0,I.all.T.findIndex(Boolean));for(const v of 'TR')I[v]=Array.from({length:21},(_,k)=>I.all[v][k+n-F.i]||null);I.A=Array.from({length:21},(_,k)=>I.all.A[k+n-F.i]||0);
  if(O.c&&!O.only)for(const m of 'ge')for(const v of 'TUPRZ')for(let k=0;k<Math.min(20,n-F[m]);k++)M0(m,v,k);
  if(O.live&&d){O.live.h-=d*6;if(O.live.radar)O.live.radar.hr-=d*6}if(O.hrrr&&d){O.hrrr.h0-=d*6;O.hrrr.h1-=d*6;for(const f of O.hrrr.f)f.h-=d*6}O.pc=null;O.free=(O.free||0)+1;O.rev=(O.rev||0)+1;if(O.planSrc)O.setPlan(O.planSrc)}
/* ---- OLF US: OLF's own 12-mile model over the US, 48 hours, with a map every hour ---- */
O.u=null;O.mkUs=async D=>{const an=Date.parse(D?.an),w=D?.w,h=D?.h,b=D?.box;if(!(an<Date.now()+216e5)||!(w>20&&h>20&&w*h<1e6)||!(Array.isArray(b)&&b[2]>b[0]&&b[3]>b[1])||!Array.isArray(D.T)||!Array.isArray(D.R))throw Error('not a usable run');
  const c=document.createElement('canvas');c.width=w;c.height=h;const x=c.getContext('2d',{willReadFrequently:true}),dec=async u=>{const im=await pic(u);x.drawImage(im,0,0,w,h);const d=x.getImageData(0,0,w,h).data,o=new Uint8Array(w*h);for(let i=0;i<o.length;i++)o[i]=d[i*4];drop(im);return o},M={run:Date.parse(D.run)||an,an,made:Date.parse(D.made)||0,box:b,w,h,h0:(an-O.start)/36e5};
  for(const v of'TRPUHWSFK'){M[v]=[];for(const u of(D[v]||[]).slice(0,121))M[v].push(typeof u==='string'&&u.startsWith('data:image/')?await dec(u):null)}for(const a of M.R)if(a)for(let i=0;i<a.length;i++)if(a[i]<7)a[i]=0;
  let n=0;/* every hour for two days, every 3 hours on to day 5 */for(let i=0;i<M.T.length&&i-n<3;i++)if(M.T[i]&&(i===0||M.R[i]))n=i+1;M.rc=[];for(let i=1,p=0;i<n;i++)if(M.R[i]){M.rc.push([i,(i+Math.max(p,i-3))/2]);p=i}if(n<7)throw Error('run is not complete');M.h1=M.h0+n-1;for(const v of'TRPUHWSFK')M[v].length=Math.min(M[v].length,n);
  // the height its temperatures stand for (km), on a scale read off the true heights; without it, the average ground of a 12-mile cell
  M.z=null;M.l=null;if(O.F){const F=O.F,V=F.V[2],[x0,y0,x1,y1]=F.box,z=new Float32Array(w*h),l=new Float32Array(w*h),e=typeof D.elev==='string'?await dec(D.elev).catch(()=>null):null;let ab=0,aa=0,bb=0,N=0;for(let j=0;j<h;j++)for(let i=0;i<w;i++){const lo=b[0]+(i+.5)*(b[2]-b[0])/w,la=b[3]-(j+.5)*(b[3]-b[1])/h,t=j*w+i,In=lo>x0+1&&lo<x1-1&&la>y0+1&&la<y1-1;z[t]=lvl(V.z,V.w,V.h,(lo-x0)/V.s-.5,(y1-la)/V.s-.5);l[t]=lvl(V.l,V.w,V.h,(lo-x0)/V.s-.5,(y1-la)/V.s-.5);if(e&&In){ab+=e[t]*z[t];aa+=e[t]*e[t];bb+=z[t]*z[t];N++}}
    if(e&&ab/Math.sqrt(aa*bb||1)>.95)for(let t=0;t<z.length;t++)z[t]=e[t]*ab/aa;M.z=z;M.l=l}
  return M};
O.setUs=async D=>{const M=await O.mkUs(D);if(M.h1<=0)throw Error('that run is over');O.u=M;if(O.last)O.last.u=M.h1;O.rev=(O.rev||0)+1};
// 1 well inside its box, fading to 0 at the edge over `wide` degrees
const inBox=(M,la,lo,wide)=>{const[x0,y0,x1,y1]=M.box;return clamp(Math.min(la-y0,y1-la,lo-x0,x1-lo)/wide,0,1)},akAt=h=>O.ak&&h>=O.ak.h0-.01&&h<=O.ak.h1+.01;
// O.ak: the same kind of maps for Alaska, from a run of its own. It counts wherever the US maps do not reach
const usEdge=(la,lo,wide,h)=>{const a=inBox(O.u,la,lo,wide);return la>47&&lo<-121&&akAt(h)?Math.max(a,inBox(O.ak,la,lo,wide)*clamp((O.ak.h1-h)/6,0,1)):a};
// one of its maps at any hour; ok = 0 where it has none
const usOne=(v,h,g,M)=>{const o=new Float32Array(g.n),q=h-M.h0,L=M[v];if(q<-.01||q>M.h1-M.h0+.01||!L?.length)return{a:o,ok:0};let y=q,k=Math.floor(y),m=k,f0=-1;if(v==='R'&&M.rc?.length){const C=M.rc;let j=0;while(j<C.length-1&&C[j+1][1]<=q)j++;const e=Math.min(j+1,C.length-1);k=C[j][0];m=C[e][0];f0=e>j?clamp((q-C[j][1])/(C[e][1]-C[j][1]),0,1):0/* a rain map stands for the middle of its hours */}else{while(k>=0&&!L[k])k--;m=Math.max(m,k);while(m<L.length&&(!L[m]||m<y))m++;if(k<0)k=m;if(m>=L.length)m=k}if(!L[k]||!L[m])return{a:o,ok:0};
  const A=L[k],B=L[m],f=f0>=0?f0:m>k?clamp((y-k)/(m-k),0,1):0,[x0,y0,x1,y1]=M.box,sx=M.w/(x1-x0),sy=M.h/(y1-y0);for(let i=0;i<g.n;i++){const la=g.la[i],lo=g.lo[i];if(la<y0||la>y1||lo<x0||lo>x1)continue;const X=(lo-x0)*sx-.5,Y=(y1-la)*sy-.5,t=lvl(A,M.w,M.h,X,Y)*(1-f)+(f?lvl(B,M.w,M.h,X,Y)*f:0);o[i]=v==='R'?(t<5?0:.036*Math.exp(LN*t)):v==='H'?t/255:v==='W'?t/255*50:v==='K'?(t<5?0:Math.exp(t/36)):t*SC[v][0]+SC[v][1]}
  if(M===O.u)O.usFine?.(v,h,g,o,M);// the first day at 3 miles, where OLF-Rapid has it
  // bring its temperatures to the ground that the half-degree maps stand for, so that all models can be mixed and then share one correction for the true ground
  if(v==='T'&&M.z&&O.F){const F=O.F,X=O.airAt(others(h)>0?'g':'c',h,g);for(let i=0;i<g.n;i++){const la=g.la[i],lo=g.lo[i];if(la<F.box[1]||la>F.box[3]||lo<F.box[0]||lo>F.box[2]||la<y0||la>y1||lo<x0||lo>x1)continue;const a=(lo-F.box[0])*2-.5,b=(F.box[3]-la)*2-.5,p=(lo-x0)*sx-.5,r=(y1-la)*sy-.5,e=clamp(Math.min(la-F.box[1],F.box[3]-la,lo-F.box[0],F.box[2]-lo)/.7,0,1);o[i]+=(X.G[i]*(lvl(M.z,M.w,M.h,p,r)-lvl(F.bz,F.nx,F.ny,a,b))+X.K[i]*(lvl(F.bl,F.nx,F.ny,a,b)-lvl(M.l,M.w,M.h,p,r)))*e}}
  return{a:o,ok:1}};
const usAt=(v,h,g)=>{const a=usOne(v,h,g,O.u),A=O.ak;if(!A||!a.ok||!akAt(h)||!A[v]?.some(Boolean))return a;const p=[];for(let i=0;i<g.n;i++)if(g.la[i]>47&&g.lo[i]<-121&&inBox(A,g.la[i],g.lo[i],1)>inBox(O.u,g.la[i],g.lo[i],1))p.push(i);if(!p.length)return a;
  const b=usOne(v,h,{...O.pts(p.map(i=>[g.la[i],g.lo[i]])),res:g.res},A);if(b.ok)for(let k=0;k<p.length;k++)a.a[p[k]]=b.a[k];return a};
O.usAt=usAt;
// smoke near the ground (fine particles, millionths of a gram per cubic metre) of the US model
O.smoke=(h,g)=>O.u?.K?.some(Boolean)?usAt('K',h,g):null;
// thunderstorm danger (0 to 3) and fog (0 to 1) at a place, every 3 hours of the US model that are still to come
O.hazards=(la,lo,now)=>{const M=O.u,o=[];if(!M||!M.S?.length)return o;const[x0,y0,x1,y1]=M.box;if(la<y0+1||la>y1-1||lo<x0+1||lo>x1-1)return o;const X=(lo-x0)*M.w/(x1-x0)-.5,Y=(y1-la)*M.h/(y1-y0)-.5;for(let q=0;q<M.S.length;q++)if(M.S[q]&&M.F?.[q]&&M.h0+q>=now-1.5){let s=0;for(let b=-1;b<2;b++)for(let a=-1;a<2;a++)s=Math.max(s,lvl(M.S[q],M.w,M.h,X+a,Y+b)/80);o.push({h:M.h0+q,s:s<.6?0:Math.round(s),f:lvl(M.F[q],M.w,M.h,X,Y)/250})}return o};O.usHas=h=>!!O.u&&h>=O.u.h0-.01&&h<=O.u.h1+.01;
// its part of the OLF forecast at one hour, well inside the box: a quarter of temperature, rain and wind to begin with, less over its last 12 hours, and more or less as it scores at the stations
O.usShare=(v,h)=>{const M=O.u;if(!O.usHas(h)||v==='Z')return 0;if(O.only)return clamp((M.h1-h)/6,0,1);/* alone: the finer maps count in full where there are any, and hand over to the world run in their last 6 hours */return clamp((v==='T'||v==='R'||v==='W'?.25:.15)*(O.solo?3.4:1)*(O.usLive?O.usLive(v,h):1),.04,O.solo?.9:.6)*clamp((M.h1-h)/12,0,1)};
O.usW=(v,h,la,lo)=>{const q=O.usShare(v,h);return q>0?Math.max(O.only?q*usEdge(la,lo,3.5,h):Math.min(O.solo?.9:.7,q*usEdge(la,lo,3.5,h)*(recAt('u',v,h)?.(la,lo)??1)),O.firstW?.(h,la,lo)||0):0};
// 1 while the other models still have maps for this hour, fading to 0 at their last one: from there OLF carries the forecast alone
// O.solo: OLF on its own. Then the other models count for nothing in the forecast, only in the comparisons
O.solo=true;const others=O.others=h=>O.only||O.solo&&O.c?0:O.n&&O.c?clamp((O.hlast-h)/6,0,1):1;
// one plain sentence on when the GFS and Euro runs stop
O.stops=when=>{const L=O.last||{g:120,e:120},t=(m,n)=>L[m]>=120?'':L[m]<=0?n+' has ended':n+' stops at '+when(L[m]),a=[t('g','GFS'),t('e','the Euro')].filter(Boolean);if(!a.length)return'';if(L.g<=0&&L.e<=0)return' The GFS and Euro runs on this page have ended.';const s=L.g===L.e?'GFS and Euro stop at '+when(L.g):a.join(' and ');return' '+s[0].toUpperCase()+s.slice(1)+'.'};
O.has=(w,h)=>w==='u'?!!O.usHas?.(h):w==='o'||w==='c'||w==='h'||h<=(O.last?.[w]??120)+.01;
// the Euro's part of the GFS and Euro mix, handed over to whichever of the two still has maps
const mixE=(w,h)=>{const L=O.last;if(!L||L.g===L.e)return w;const e=L.e<L.g?clamp((L.e-h)/6,0,1):1,g=L.g<L.e?clamp((L.g-h)/6,0,1):1,s=w*e+(1-w)*g;return s>0?w*e/s:e>g?1:0};
O.coreW=(v,h,la=39,lo=-88)=>{const c=coreAt(v,h,{n:0,la:[],lo:[]}).w,f=recAt('c',v,h);return 1-(1-Math.min(.7,O.coreShare(v,h)*c*(f?f(la,lo):1)))*(c>0||others(h)<=0?others(h):1)};
// HRRR model radar: {run, box, w, h, f:{hours ahead: PNG}}
O.setHrrr=async(D,tick)=>{const c=document.createElement('canvas');c.width=D.w;c.height=D.h;const x=c.getContext('2d',{willReadFrequently:true}),f=[],h0=(Date.parse(D.run)-O.start)/36e5;for(const k of Object.keys(D.f).map(Number).sort((a,b)=>a-b)){const im=await pic(D.f[k]);x.drawImage(im,0,0);const d=x.getImageData(0,0,D.w,D.h).data,a=new Float32Array(D.w*D.h);for(let i=0;i<a.length;i++){const q=Math.round(d[i*4]/17);a[i]=q?.035*Math.pow(400,(q-1)/14):0}/* read off a picture; scaled so its average over the East matches what the global models agree on */drop(im);f.push({h:h0+k,a});tick&&tick()}
  if(f.length<2)throw Error('too few frames');O.hrrr={run:Date.parse(D.run),box:D.box,w:D.w,h:D.h,f,h0:f[0].h,h1:f[f.length-1].h};O.rev=(O.rev||0)+1};
const bil=(a,la,lo)=>{let fx=(lo+180)*2-.5,fy=(90-la)*2-.5;fy=fy<0?0:fy>H-1.001?H-1.001:fy;fx=(fx%W+W)%W;const i=fx|0,j=fy|0,u=fx-i,v=fy-j,i1=i+1===W?0:i+1,o=j*W,p=o+W;return(a[o+i]*(1-u)+a[o+i1]*u)*(1-v)+(a[p+i]*(1-u)+a[p+i1]*u)*v};

/* ---- shifting fields so that storms line up ---- */
const GX=120,GY=61;// 3-degree grid of shifts
function shifts(pts){const d=new Float32Array(GX*GY*2);if(!pts.length)return null;const w=new Float32Array(GX*GY);
  for(const p of pts){const dl=wrap(p.lo2-p.lo),dp=p.la2-p.la,far=dist(p.la,p.lo,p.la2,p.lo2);if(far<4||far>1500)continue;const L=clamp(650+far*.9,700,1500),R=L*2.2,sp=Math.sin(p.la*RAD),cp=Math.cos(p.la*RAD),k2=2*6371*6371,cut=R*R;
    for(let j=Math.max(0,Math.floor((90-p.la-R/111)/3));j<=Math.min(GY-1,Math.ceil((90-p.la+R/111)/3));j++){const la=90-j*3,sl=Math.sin(la*RAD)*sp,cl=Math.cos(la*RAD)*cp,span=Math.min(180,R/111/Math.max(.05,Math.min(Math.cos(la*RAD),cp))+3),i0=Math.floor((p.lo-span+180)/3),i1=span>=180?i0+GX-1:Math.ceil((p.lo+span+180)/3);
      for(let ii=i0;ii<=i1;ii++){const i=(ii%GX+GX)%GX,d2=k2*(1-sl-cl*Math.cos((i*3-180-p.lo)*RAD));if(d2>cut)continue;const q=Math.exp(-d2/(L*L))*p.s,o=j*GX+i;d[o*2]+=dp*q;d[o*2+1]+=dl*q;w[o]+=q}}}
  for(let o=0;o<w.length;o++)if(w[o]>1){d[o*2]/=w[o];d[o*2+1]/=w[o]}return d}
const S2=[0,0];function sh(d,la,lo){let fx=(lo+180)/3,fy=(90-la)/3;fx=(fx%GX+GX)%GX;fy=clamp(fy,0,GY-1.001);const i=fx|0,j=fy|0,u=fx-i,v=fy-j,i1=(i+1)%GX,a=(j*GX+i)*2,b=(j*GX+i1)*2,c=a+GX*2,e=b+GX*2;
  for(let k=0;k<2;k++)S2[k]=(d[a+k]*(1-u)+d[b+k]*u)*(1-v)+(d[c+k]*(1-u)+d[e+k]*u)*v;return S2}
// where a system is at frame y (fractions allowed)
const at=(M,id,y)=>{const p=M.pos[id];if(!p)return null;const k=Math.floor(y),a=p[k],b=p[Math.min(20,k+1)],f=y-k;if(!a&&!b)return null;if(!a||!b)return a||b;return[a[0],a[1]+(b[1]-a[1])*f,wrap(a[2]+wrap(b[2]-a[2])*f),a[3]+(b[3]-a[3])*f,a[4]+(b[4]-a[4])*f,a[5]+(b[5]-a[5])*f,id]};
const memo=(n,f,free)=>{const m=new Map();return(...k)=>{const q=(free?(O.free||0)+';':(O.rev||0)+';')+k.join();if(m.has(q))return m.get(q);const v=f(...k);m.set(q,v);if(m.size>n)m.delete(m.keys().next().value);return v}};
// shifts between two frames of the same model, so storms glide instead of fading in and out
const glide=memo(300,(m,ya,yb,y)=>{const M=O[m],A=[],B=[],k0=Math.floor(ya),ids=new Set([...M.sys[clamp(k0,0,20)],...M.sys[clamp(k0+1,0,20)],...M.sys[clamp(Math.ceil(yb),0,20)]].map(s=>s[6]));
  for(const id of ids){const p=M.pos[id],a=at(M,id,clamp(ya,0,20)),b=at(M,id,clamp(yb,0,20)),c=at(M,id,y);if(!a||!b||!c||!p[clamp(Math.floor(ya),0,20)]||!p[clamp(Math.ceil(yb),0,20)])continue;const s=clamp(c[5]/6,.3,1);A.push({la:c[1],lo:c[2],la2:a[1],lo2:a[2],s});B.push({la:c[1],lo:c[2],la2:b[1],lo2:b[2],s})}
  return[shifts(A),shifts(B)]},true);

/* ---- the scorecard: average miss of every model at fixed stations by region and days ahead, kept up by the engine after each run. It shifts the shares toward the model that has done better there. ---- */
O.sc=null;O.setScore=D=>{if(!D||!Array.isArray(D.lead)||D.lead.length<3||!D.m?.gfs||!D.m?.euro)throw Error('not a scorecard');O.sc=D;O.rev=(O.rev||0)+1};
const RN={g:'gfs',e:'euro',i:'icon',c:'core',u:'us',o:'opus'},soft=(x,w)=>clamp(.5+x/w,0,1);
// how much a place belongs to each region: US East, US West, the rest of the north, tropics, south. Soft edges, so that no line shows on the maps
const regw=(la,lo,o)=>{const u=soft(la-24.4,6)*soft(50-la,6)*soft(lo+126,8)*soft(-66-lo,8),e=soft(lo+100,14),t=(1-soft(Math.abs(la)-20,8))*(1-u);o[0]=u*e;o[1]=u*(1-e);o[3]=t;const q=1-u-t;o[2]=la>0?q:0;o[4]=la>0?0:q;return o};
// average miss of one model in one region at an hour of this page, with the number of checks behind it
const miss1=(m,v,r,h)=>{const T=O.sc?.m[RN[m]]?.[v==='P'?'P':'T'];if(!T)return null;const M={g:O.run,e:window.OD_EURO&&Date.parse(window.OD_EURO.run),i:window.OD_ICON&&Date.parse(window.OD_ICON.run),c:O.c?.run,u:O.u?.run},off=(O.start-Date.parse(new Date(M[m]||O.start)))/36e5,L=O.sc.lead,l=clamp(h+off,L[0],L[L.length-1]);let a=-1,b=-1;for(let k=0;k<L.length;k++)if(T.e[r]?.[k]>0){if(L[k]<=l||a<0)a=k;if(b<0&&L[k]>=l)b=k}if(a<0)return null;if(b<0)b=a;if(L[a]>l&&L[a]-l>18||l-L[b]>30)return null;const f=b>a?(l-L[a])/(L[b]-L[a]):0;return{e:T.e[r][a]*(1-f)+T.e[r][b]*f,n:Math.min(T.n[r][a],T.n[r][b])}};
O.miss=miss1;
const recs=memo(900,(m,v,h)=>{const o=[1,1,1,1,1];if(!O.sc||O.only)return o;const q=o.map((_,r)=>{const g=miss1('g',v,r,h),e=miss1('e',v,r,h);if(m==='e')return g&&e?Math.pow(g.e/e.e,1.5*Math.min(g.n,e.n)/(Math.min(g.n,e.n)+4)):1;const x=miss1(m,v,r,h),w=[g,e].filter(Boolean);if(!x||!w.length)return null;const n=Math.min(x.n,...w.map(y=>y.n));return Math.pow(w.reduce((a,y)=>a+y.e,0)/w.length/x.e,(m==='c'?2:1)*n/(n+4))});
  if(m==='c'){const k=q.filter(x=>x!=null),a=k.length?k.reduce((x,y)=>x+y,0)/k.length:1;for(let i=0;i<5;i++)q[i]=q[i]==null?1:q[i]/a}return q.map(x=>x==null?1:clamp(x,.4,2.5))});
// factor on a model's share at one place (for the Euro: on its odds against GFS). Rain has no score of its own and follows temperature half way.
const RW=[0,0,0,0,0],recAt=(m,v,h)=>{if(!O.sc)return null;const F=recs(m,v,Math.round(h/6)*6),p=v==='R'?.5:1;return F.every(x=>x===1)?null:(la,lo)=>{regw(la,lo,RW);let a=0;for(let i=0;i<5;i++)a+=RW[i]*F[i];return p===1?a:Math.sqrt(a)}};
O.recUS=(m,v,h)=>{const f=recAt(m,v,h);return f?(f(39,-85)*1.6+f(40,-112))/2.6:1};
const odds=(w,k)=>w*k/(w*k+1-w);

/* ---- the plan ---- */
// base Euro share for each variable at each hour, then regional changes, then storms
const share0=(v,h)=>{const a=O.plan.euro[v]||O.plan.euro.P,y=clamp(h/6,0,20),k=Math.min(19,Math.floor(y));return a[k]+(a[k+1]-a[k])*(y-k)};O.share=(v,h)=>mixE(share0(v,h),h);
const ease=x=>{x=clamp(x,0,1);return x*x*(3-2*x)};
function shareAt(v,h){const b=clamp(share0(v,h)+(O.liveShift?O.liveShift(v,h):0),0,1),R=O.plan.regions.filter(r=>(!r.vars||r.vars.includes(v))&&h>r.from-6&&h<r.to+6).map(r=>({...r,t:ease((h-r.from+6)/6)*ease((r.to+6-h)/6)}));
  const rf=recAt('e',v,h);return R.length?(la,lo)=>{let w=rf?odds(b,rf(la,lo)):b;for(const r of R){const q=Math.exp(-Math.pow(dist(la,lo,r.lat,r.lon)/r.km,2))*r.t;w+=(r.euro-w)*q}return mixE(w,h)}:rf?(la,lo)=>mixE(odds(b,rf(la,lo)),h):()=>mixE(b,h)}
O.shareAt=(v,h,la,lo)=>shareAt(v,h)(la,lo);
// the same storm in both runs, frame by frame
O.pairs=k=>{const P=O.pc=O.pc||[];if(P[k])return P[k];const G=O.g.sys[k],E=O.e.sys[k],o=[],ug=new Set(),ue=new Set();
  for(const s of O.plan.storms)if(s.g!=null&&s.e!=null){const a=O.g.pos[s.g]?.[k],b=O.e.pos[s.e]?.[k];if(a&&b&&k*6>=s.from&&k*6<=s.to){o.push({g:s.g,e:s.e,storm:s});ug.add(s.g);ue.add(s.e)}}
  const c=[];for(const a of G)for(const b of E)if(a[0]===b[0]&&!ug.has(a[6])&&!ue.has(b[6])){const d=dist(a[1],a[2],b[1],b[2]),L=a[0]==='L'?750:950;if(d<L)c.push([d+Math.abs(a[3]-b[3])*12,a[6],b[6]])}
  c.sort((x,y)=>x[0]-y[0]);for(const[,g,e]of c)if(!ug.has(g)&&!ue.has(e)){ug.add(g);ue.add(e);o.push({g,e})}return P[k]=o};
const track=(s,h)=>{const T=s.track;if(!T||!T.length||h<T[0][0]-6||h>T[T.length-1][0]+6)return null;if(h<=T[0][0])return T[0].slice(1);for(let i=1;i<T.length;i++)if(h<=T[i][0]){const f=(h-T[i-1][0])/(T[i][0]-T[i-1][0]);return[T[i-1][1]+(T[i][1]-T[i-1][1])*f,T[i-1][2]+(T[i][2]-T[i-1][2])*f]}return T[T.length-1].slice(1)};
O.match=memo(260,h=>{const y=clamp(h/6,0,20),k=Math.min(19,Math.floor(y)),f=y-k,m=new Map();
  for(const[q,w]of[[k,1-f],[k+1,f]])if(w>0)for(const p of O.pairs(q)){const i=p.g+'|'+p.e,z=m.get(i)||{...p,s:0};z.s+=w;m.set(i,z)}
  const o=[];for(const z of m.values()){const a=at(O.g,z.g,y),b=at(O.e,z.e,y);if(!a||!b)continue;const w=shareAt('P',h)(a[1],a[2]),t=z.storm&&track(z.storm,h);
    o.push({...z,a,b,w,lat:t?t[0]:a[1]+(b[1]-a[1])*w,lon:t?wrap(t[1]):wrap(a[2]+wrap(b[2]-a[2])*w),pc:a[3]+(b[3]-a[3])*w,prom:a[5]+(b[5]-a[5])*w,type:a[0]})}return o});
const moved=memo(300,(m,h)=>{const r=O.match(h).map(z=>{const s=m==='g'?z.a:z.b;return{la:z.lat,lo:z.lon,la2:s[1],lo2:s[2],s:z.s*clamp(z.prom/6,.4,1)}});return shifts(r)});
/* ---- sampling ---- */
function frames(v,h){if(v==='R'){const y=clamp(h/6+.5,1,20),k=Math.min(19,Math.floor(y));return[k,k+1,y-k,k-.5,k+.5,y-.5]}const y=clamp(h/6,0,20),k=Math.min(19,Math.floor(y));return[k,k+1,y-k,k,k+1,y]}
// where every point of a list falls in the half-degree maps. Temperature, pressure and the 850 mb map of one hour are read at the same shifted places, so those are worked out once.
const tabN=n=>({o:new Int32Array(n),e:new Int32Array(n),u:new Float32Array(n),v:new Float32Array(n)}),tabSet=(t,i,la,lo)=>{let fx=(lo+180)*2-.5,fy=(90-la)*2-.5;fy=fy<0?0:fy>H-1.001?H-1.001:fy;if(fx<0)fx+=W;else if(fx>=W)fx-=W;if(fx<0||fx>=W)fx=(fx%W+W)%W;const a=fx|0,b=fy|0;t.o[i]=b*W+a;t.e[i]=a+1===W?1-W:1;t.u[i]=fx-a;t.v[i]=fy-b};
const smp=(a,t,i)=>{const o=t.o[i],e=t.e[i],p=o+W,u=t.u[i],v=t.v[i];return(a[o]*(1-u)+a[o+e]*u)*(1-v)+(a[p]*(1-u)+a[p+e]*u)*v};
const tab0=g=>{if(g.t0)return g.t0;const t=tabN(g.n);for(let i=0;i<g.n;i++)tabSet(t,i,g.la[i],g.lo[i]);return g.t0=t};
const tabs=(g,D,ga,gb)=>{if(!D&&!ga&&!gb){const t=tab0(g);return{t,a:t,b:t}}const L=g.tb=g.tb||[],q=L.find(q=>q.D===D&&q.ga===ga&&q.gb===gb);if(q)return q;const n=g.n,r={D,ga,gb,t:tabN(n)};r.a=ga?tabN(n):r.t;r.b=gb?tabN(n):r.t;
  for(let i=0;i<n;i++){let la=g.la[i],lo=g.lo[i];if(D){const q=sh(D,la,lo);la+=q[0];lo+=q[1]}tabSet(r.t,i,la,lo);if(ga){const q=sh(ga,la,lo);tabSet(r.a,i,la+q[0],lo+q[1])}if(gb){const q=sh(gb,la,lo);tabSet(r.b,i,la+q[0],lo+q[1])}}L.push(r);if(L.length>4)L.shift();return r};
function one(m,v,h,g,D,out,anom){const M=O[m],[a,b,f,ya,yb,y]=frames(v,h),[ga,gb]=f>.001&&f<.999?glide(m,ya,yb,+y.toFixed(3)):[null,null],A=M[v][a],B=M[v][b],mean=anom?M[v+'m']:null;
  if(g.n>15){const q=tabs(g,D,ga,gb),z=mean?tab0(g):null,p=q.a,r=q.b;for(let i=0;i<g.n;i++){let x=f<.001?smp(A,p,i):f>.999?smp(B,r,i):smp(A,p,i)*(1-f)+smp(B,r,i)*f;if(mean)x+=smp(mean,z,i)-(f<.001?smp(mean,p,i):f>.999?smp(mean,r,i):smp(mean,p,i)*(1-f)+smp(mean,r,i)*f);out[i]=x}}
  else   for(let i=0;i<g.n;i++){let la=g.la[i],lo=g.lo[i],m0=0;if(mean)m0=bil(mean,la,lo);if(D){const q=sh(D,la,lo);la+=q[0];lo+=q[1]}
    let la1=la,lo1=lo,la2=la,lo2=lo;if(ga){const q=sh(ga,la,lo);la1+=q[0];lo1+=q[1]}if(gb){const q=sh(gb,la,lo);la2+=q[0];lo2+=q[1]}
    let x=f<.001?bil(A,la1,lo1):f>.999?bil(B,la2,lo2):bil(A,la1,lo1)*(1-f)+bil(B,la2,lo2)*f;
    if(mean)x+=m0-(f<.001?bil(mean,la1,lo1):f>.999?bil(mean,la2,lo2):bil(mean,la1,lo1)*(1-f)+bil(mean,la2,lo2)*f);out[i]=x}
  if(v==='R')for(let i=0;i<g.n;i++)out[i]=out[i]<5?0:.036*Math.exp(LN*out[i]);else{const[s,t]=SC[v];for(let i=0;i<g.n;i++)out[i]=out[i]*s+t}return out}
// averaging two rain fields spreads them out; this puts the peaks back by matching how often each rate occurs in the two runs
const NZ=(()=>{const la=[],lo=[];for(let a=22;a<=68;a+=2)for(let o=-180;o<180;o+=2.5)la.push(a),lo.push(o);return{n:la.length,la,lo}})();
const peaks=memo(260,h=>{const oth=others(h);if(oth<=0)return[];const a=one('g','R',h,NZ,null,new Float32Array(NZ.n)).sort(),b=one('e','R',h,NZ,null,new Float32Array(NZ.n)).sort(),c=raw('R',h,NZ).sort(),w=O.share('R',h),K=[],n=NZ.n;
  for(const q of[.6,.7,.8,.86,.9,.93,.95,.97,.98,.99,.995]){const i=Math.floor(q*n);if(c[i]>.03)K.push([c[i],1+(clamp((a[i]*(1-w)+b[i]*w)/c[i],.7,1.7)-1)*oth])}return K});
const lift=(K,x)=>{if(!K.length||x<=0)return x;if(x<=K[0][0])return x*K[0][1];for(let i=1;i<K.length;i++)if(x<=K[i][0]){const f=(x-K[i-1][0])/(K[i][0]-K[i-1][0]+1e-9);return x*(K[i-1][1]+(K[i][1]-K[i-1][1])*f)}return x*K[K.length-1][1]};
// ICON at any hour, and how much it can be trusted to exist there (0 to 1)
function icon(v,h,g,D){const I=O.i,o=new Float32Array(g.n),hb=h+(O.n-(O.i.off||0))*6;let k,f,w;if(v==='T'){const f0=I.f0??2,y=clamp(h/6,clamp(f0-O.n+(O.i.off||0),0,20),20);k=Math.min(19,Math.floor(y));f=y-k;w=I.T[k]&&I.T[k+1]?clamp((hb-6*f0+5)/5,0,1):I.T[k]&&f<.001?1:0}else{const y=clamp(h/6+.5,1,20);k=Math.min(19,Math.floor(y));f=y-k;w=(I.A[k]||0)*(1-f)+(I.A[k+1]||0)*f}
  if(w<=0||!I[v][k]&&!I[v][k+1])return{a:o,w:0};const A=I[v][k]||I[v][k+1],B=I[v][k+1]||I[v][k];for(let i=0;i<g.n;i++){let la=g.la[i],lo=g.lo[i];if(D){const q=sh(D,la,lo);la+=q[0];lo+=q[1]}o[i]=f<.001?bil(A,la,lo):f>.999?bil(B,la,lo):bil(A,la,lo)*(1-f)+bil(B,la,lo)*f}
  if(v==='R')for(let i=0;i<g.n;i++)o[i]=o[i]<5?0:.036*Math.exp(LN*o[i]);else for(let i=0;i<g.n;i++)o[i]=o[i]*SC.T[0]+SC.T[1];return{a:o,w}}
const iconMove=memo(120,h=>{const L=[];for(const s of O.plan.storms){const a=track(s,h),b=s.icon&&track({track:s.icon},h);if(a&&b)L.push({la:a[0],lo:a[1],la2:b[0],lo2:b[1],s:1})}return shifts(L)});
O.iconShare=(v,h)=>v!=='T'&&v!=='R'?0:clamp((O.plan.icon?.[v]??.25)*(O.iconLive?O.iconLive(v,h):1),0,.5);
O.iconW=(v,h,la=39,lo=-88)=>Math.min(.6,O.iconShare(v,h)*(recAt('i',v,h)?.(la,lo)??1));
// OLF at any hour
function coreAt(v,h,g){const C=O.c,o=new Float32Array(g.n);h+=C?.sh||0;/* an older run opened in full has its own first hour */if(!C||!C[v]?.length)return{a:o,w:0};let y=v==='R'?clamp(h/6+.5,1,20):clamp(h/6,0,20),k=Math.min(19,Math.floor(y)),f=y-k,A=C[v][k],B=C[v][k+1];if(v==='R'){const z=clamp(h/3+.5,1,40),n=Math.min(39,Math.floor(z));if(C.R3?.[n]&&C.R3[n+1]){A=C.R3[n];B=C.R3[n+1];f=z-n}}else{const m=C.x?.[v]?.[k];if(m){if(f<.5){B=m;f*=2}else{A=m;f=f*2-1}}}const w=(A?1-f:0)+(B?f:0);if(w<=0)return{a:o,w:0};const P=A||B,Q=B||A,t=tab0(g);for(let i=0;i<g.n;i++)o[i]=smp(P,t,i)*(1-f)+smp(Q,t,i)*f;
  if(v==='R')for(let i=0;i<g.n;i++)o[i]=o[i]<5?0:.036*Math.exp(LN*o[i]);else for(let i=0;i<g.n;i++)o[i]=o[i]*SC[v][0]+SC[v][1];return{a:o,w}}
// how much OLF's own physics counts. It starts small and grows on its own as its score against the stations improves.
O.coreShare=(v,h)=>O.c&&v!=='Z'?clamp((v==='T'||v==='U'?.14:.12)*(O.coreLive?O.coreLive(v,h):1),.03,.6):0;
function raw(v,h,g){const a=raw4(v,h,g),q=O.u?O.usShare(v,h):0;if(q>0){const M=usAt(v,h,g),st=v==='P'&&!O.solo?O.match(h).filter(z=>z.storm):[];const rf=recAt('u',v,h);if(M.ok)for(let i=0;i<g.n;i++){let k=q*usEdge(g.la[i],g.lo[i],3.5,h);const kf=O.firstW?.(h,g.la[i],g.lo[i])||0;if(kf>.999){a[i]=M.a[i];continue}if(k<=0)continue;if(rf)k=Math.min(O.solo?.9:.7,k*rf(g.la[i],g.lo[i]));for(const z of st)k*=1-.9*z.s*Math.exp(-Math.pow(dist(g.la[i],g.lo[i],z.lat,z.lon)/1100,2));k=Math.max(k,kf);a[i]=a[i]*(1-k)+M.a[i]*k}}return a}
O.addUs=(v,h,g,a)=>{const q=O.u?O.usShare(v,h):0;if(q>0){const M=usAt(v,h,g);if(M.ok)for(let i=0;i<g.n;i++){const k=O.usW(v,h,g.la[i],g.lo[i]);if(k>0)a[i]=a[i]*(1-k)+M.a[i]*k}}return a};
function raw4(v,h,g){const oth=others(h),q0=O.coreShare(v,h);if(oth<=0){const C=coreAt(v,h,g);if(C.w>0||v==='R'||O.only)return C.a}/* no rain map before the run began: leave it dry, not the last GFS and Euro map */const a=raw3(v,h,g);if(q0>0||oth<1){const C=coreAt(v,h,g),q=q0*C.w,st=O.match(h).filter(z=>z.storm),rf=recAt('c',v,h);if(C.w>0)for(let i=0;i<g.n;i++){let k=rf?Math.min(.7,q*rf(g.la[i],g.lo[i])):q;for(const z of st)k*=1-.9*z.s*Math.exp(-Math.pow(dist(g.la[i],g.lo[i],z.lat,z.lon)/1100,2));/* it is too weak with the storms the plan tracks, so it must not water them down */k=1-(1-k)*oth;a[i]=a[i]*(1-k)+C.a[i]*k}}return a}
function raw3(v,h,g){const a=raw2(v,h,g);if(v==='T'||v==='R'){const I=icon(v,h,g,v==='R'?iconMove(h):null),q0=I.w*O.iconShare(v,h),rf=recAt('i',v,h);if(q0>0)for(let i=0;i<g.n;i++){const q=rf?Math.min(.6,q0*rf(g.la[i],g.lo[i])):q0;a[i]=a[i]*(1-q)+I.a[i]*q}}return a}
/* Carolina cold air damming: cold air piles up against the east side of the Appalachians when high pressure sits over New England or Quebec.
   Global models scour that shallow layer out too fast, so OLF looks for the setup itself, keeps the wedge colder and lets go of it more slowly. */
const CP=(()=>{const L=[[36.1,-79.9],[35.2,-81],[36.1,-86.2],[34.2,-85.8],[34.2,-77.2],[36.6,-75.4],[37.2,-79],[34.8,-82.2]],n=L.length;for(let a=40;a<=50;a+=2.5)for(let o=-82;o<=-64;o+=3)L.push([a,o]);return{g:{n:L.length,la:L.map(p=>p[0]),lo:L.map(p=>p[1])},n}})();
O.cadParts=memo(140,h=>{const P=raw('P',h,CP.g),T=raw('T',h,CP.g),U=raw('U',h,CP.g);let hi=0;for(let i=CP.n;i<CP.g.n;i++)hi=Math.max(hi,P[i]);const wedge=(P[0]+P[1]+P[6]+P[7])/4-((P[2]+P[3])/2+(P[4]+P[5])/2)/2,tp=(T[0]+T[1]+T[6]+T[7])/4,cool=Math.min((T[4]+T[5])/2-6,(T[2]+T[3])/2+1.5)-tp,cap=(U[0]+U[1])/2-tp;
  const a=clamp((hi-1024)/9,0,1),b=clamp((wedge-.2)/2.6,0,1),c=clamp((cool+1)/5,0,1),d=clamp((cap+7)/9,0,1);return{hi,wedge,cool,cap,tp,i:Math.pow(a*b,.5)*(.4+.35*c+.25*d)*(tp<14?1:clamp((18-tp)/4,0,1))}});
// the wedge lingers: once set, it loses only about 8% an hour
O.cad=h=>{const k=O.rev+'c';if(O.cad_?.k!==k){const v=[];let p=0;for(let t=0;t<=120;t+=3){p=Math.max(O.cadParts(t).i,p*.78);v.push(p<.12?0:p)}O.cad_={k,v}}const y=clamp(h/3,0,39.999),i=y|0;return O.cad_.v[i]*(1-y+i)+O.cad_.v[i+1]*(y-i)};
// the wedge itself: from northeast Georgia to central Virginia, sharp on the mountain side, softer toward the coast
const CA=[33.6,-83.6],CB=[38.6,-77.9];O.wedge=(la,lo)=>{if(la<31.5||la>40.5||lo<-86||lo>-75)return 0;const c=.81,x=(lo-CA[1])*c,y=la-CA[0],X=(CB[1]-CA[1])*c,Y=CB[0]-CA[0],L=Math.hypot(X,Y),t=(x*X+y*Y)/L/L,d=(x*Y-y*X)/L*111;return Math.exp(-Math.pow(Math.max(0,-t,t-1)*L*111/120,2))*(d<0?Math.exp(-Math.pow(d/45,2)):Math.exp(-Math.pow(d/190,2)))};
function raw2(v,h,g){const an=v==='T'||v==='U',a=one('g',v,h,g,moved('g',h),new Float32Array(g.n),an),b=one('e',v,h,g,moved('e',h),new Float32Array(g.n),an),w=shareAt(v,h);for(let i=0;i<g.n;i++){const q=w(g.la[i],g.lo[i]);a[i]=a[i]*(1-q)+b[i]*q}
  // moving a storm must not drag sea air onto land: keep temperatures close to the range of the two runs at that spot
  if(an){const c=one('g',v,h,g,null,new Float32Array(g.n)),d=one('e',v,h,g,null,new Float32Array(g.n)),m=v==='T'?.5:1.5;for(let i=0;i<g.n;i++)a[i]=clamp(a[i],Math.min(c[i],d[i])-m,Math.max(c[i],d[i])+m)}return a}
const pair=(v,h,g)=>{const a=one('g',v,h,g,null,new Float32Array(g.n)),b=one('e',v,h,g,null,new Float32Array(g.n));for(let i=0;i<g.n;i++)a[i]=(a[i]+b[i])/2;return a};
O.plain=(who,v,h,g)=>{if(O.only&&'gei'.includes(who))who='c';if(who==='u'){/* outside its box and hours the maps go on with OLF, or the average of GFS and Euro */const M=O.u?usAt(v,h,g):{ok:0},b=O.plain(O.c?'c':'g',v,h,g);if(M.ok)for(let i=0;i<g.n;i++){const k=usEdge(g.la[i],g.lo[i],1,h);b[i]=b[i]*(1-k)+M.a[i]*k}return b}if(who==='c'){const C=coreAt(v,h,g);if(C.w>=.999||others(h)<=0&&(C.w>0||v==='R'||O.only))return C.a;const b=pair(v,h,g);for(let i=0;i<g.n;i++)b[i]=b[i]*(1-C.w)+C.a[i]*C.w;return b}if(who==='i'){if(v!=='T'&&v!=='R')return pair(v,h,g);const I=icon(v,h,g);if(I.w===0||I.w<1&&v==='T'){const b=pair(v,h,g);for(let i=0;i<g.n;i++)I.a[i]=I.a[i]*I.w+b[i]*(1-I.w)}return I.a}
  if(who==='h'){if(v!=='R')return O.plain('o',v,h,g);const o=new Float32Array(g.n);for(let i=0;i<g.n;i++)o[i]=O.hrrrAt?O.hrrrAt(g.la[i],g.lo[i],h):0;return o}
  if(who!=='o')return one(who,v,h,g,null,new Float32Array(g.n));return raw(v,h,v==='R'&&O.learnMove?O.learnMove(h,g):g)};
O.get=(who,v,h,g)=>{let a=O.plain(who,v,h,g);if(v==='T')a=local(who==='h'?'o':who,h,g,a);if(who!=='o'&&(who!=='h'||v==='R'))return a;if(v==='T'){const c=O.cad(h);if(c>0)for(let i=0;i<g.n;i++){const q=O.wedge(g.la[i],g.lo[i]);if(q>.03)a[i]-=(O.solo?1.2:2.6)*c*q}}/* its own mountains now hold much of that cold air */
  // models keep deepening storms a little too weak at this range, so the plan can deepen the centre
  if(v==='P'&&!O.solo)for(const z of O.match(h))if(z.storm?.deepen){const q=z.storm.deepen*z.s;for(let i=0;i<g.n;i++){const d=dist(g.la[i],g.lo[i],z.lat,z.lon);if(d<1300)a[i]-=q*Math.exp(-Math.pow(d/430,2))}}if(v==='R'){const K=peaks(h);for(let i=0;i<g.n;i++)a[i]=lift(K,a[i]);const K2=O.learnRate?O.learnRate(h):null;if(K2)for(let i=0;i<g.n;i++)a[i]=lift(K2,a[i])}return O.applyLive?O.applyLive(v,h,g,a):a};
O.raw_=raw;O.icon_=icon;O.memo_=memo;
/* ---- the ground in detail ----
   The models' temperatures stand for the average ground of a half-degree cell, about 35 miles wide. fine.js has the true height and the share of land every
   2.7 miles over the US. From the two the temperature at a place is corrected for height, with a lapse rate that fits the air mass, and near a shore for land or water. */
O.setFine=async D=>{const c=document.createElement('canvas'),{w,h,box}=D;c.width=w;c.height=h;const x=c.getContext('2d',{willReadFrequently:true}),rd=async u=>{const im=await pic(u);x.drawImage(im,0,0,w,h);const d=x.getImageData(0,0,w,h).data;drop(im);return d},dz=await rd(D.z),dl=await rd(D.l),S=(box[2]-box[0])/w,q=Float32Array.from({length:256},(_,i)=>(i*i/65025*D.B-D.A)/1000);
  let z=new Float32Array(w*h),l=new Float32Array(w*h);for(let i=0;i<z.length;i++){z[i]=q[dz[i*4]];l[i]=dl[i*4]/255}
  // coarser copies for zoomed-out maps
  const V=[{s:S,w,h,z,l}];for(let k=1;k<4;k++){const a=V[k-1],W2=a.w>>1,H2=a.h>>1,b={s:a.s*2,w:W2,h:H2,z:new Float32Array(W2*H2),l:new Float32Array(W2*H2)};for(let j=0;j<H2;j++)for(let i=0;i<W2;i++){const o=j*2*a.w+i*2,p=o+a.w,t=j*W2+i;b.z[t]=(a.z[o]+a.z[o+1]+a.z[p]+a.z[p+1])/4;b.l[t]=(a.l[o]+a.l[o+1]+a.l[p]+a.l[p+1])/4}V.push(b)}
  // what the half-degree cells stand for: their own mean, smoothed a little, as the models' maps are
  const nx=Math.floor((box[2]-box[0])*2+.1),ny=Math.round((box[3]-box[1])*2),n=nx*ny,mean=a=>{const o=new Float32Array(n),m=new Float32Array(n);for(let j=0;j<h;j++)for(let i=0;i<w;i++){const t=Math.min(ny-1,Math.floor((j+.5)*S*2))*nx+Math.min(nx-1,Math.floor((i+.5)*S*2));o[t]+=a[j*w+i];m[t]++}for(let t=0;t<n;t++)o[t]/=m[t];
    for(const[d,L,M]of[[1,nx,ny],[nx,ny,nx]]){const p=o.slice(),e=d===1?nx:1;for(let b=0;b<M;b++)for(let a=0;a<L;a++){const t=b*e+a*d;o[t]=(p[a?t-d:t]+2*p[t]+p[a<L-1?t+d:t])/4}}return o},bz=mean(z),bl=mean(l);
  // land against water: the difference between them is read off the 25 cells around each shore cell with a least-squares fit (level, slope north, slope east, land share). The weights never change, so they are worked out once.
  const sh=[];for(let j=2;j<ny-2;j++)for(let i=2;i<nx-2;i++){const t=j*nx+i;let lo=1,hi=0;for(let b=-1;b<2;b++)for(let a=-1;a<2;a++){const v=bl[t+b*nx+a];lo=Math.min(lo,v);hi=Math.max(hi,v)}if(hi-lo<.12)continue;const A=[0,1,2,3].map(()=>[0,0,0,0]),R=[];for(let b=-2;b<3;b++)for(let a=-2;a<3;a++){const g=Math.exp(-(a*a+b*b)/3.4),r=[1,a,b,bl[t+b*nx+a]-bl[t]];R.push([g,r]);for(let p=0;p<4;p++)for(let u=0;u<4;u++)A[p][u]+=g*r[p]*r[u]}A[3][3]+=.25;
      const y=[0,0,0,1];for(let p=0;p<4;p++)for(let u=p+1;u<4;u++){const f=A[u][p]/A[p][p];for(let v=p;v<4;v++)A[u][v]-=f*A[p][v];y[u]-=f*y[p]}for(let p=3;p>=0;p--){for(let u=p+1;u<4;u++)y[p]-=A[p][u]*y[u];y[p]/=A[p][p]}
      const c=new Float32Array(25);R.forEach(([g,r],k)=>{c[k]=g*(r[0]*y[0]+r[1]*y[1]+r[2]*y[2]+r[3]*y[3])});sh.push([t,c])}
  // in tiles of 10 by 9 degrees, so that a place or a small map only works out the shores near it
  const TX=Math.ceil((nx-1)/20),TY=Math.ceil((ny-1)/18),K=[];for(let k=0;k<TX*TY;k++){const a=k%TX*20,b=(k/TX|0)*18,L=sh.filter(([t])=>{const i=t%nx-a,j=(t/nx|0)-b;return i>=0&&i<21&&j>=0&&j<19});if(!L.length){K.push(null);continue}const id=new Map(),la=[],lo=[],z=[],use=t=>{let q=id.get(t);if(q==null){id.set(t,q=la.length);la.push(box[3]-.25-(t/nx|0)*.5);lo.push(box[0]+.25+t%nx*.5);z.push(bz[t])}return q};
    const c=L.map(([t,w])=>({at:((t/nx|0)-b)*21+t%nx-a,w,q:Int32Array.from(w,(_,q)=>use(t+((q/5|0)-2)*nx+q%5-2))}));K.push({c,g:{n:la.length,la,lo,z,res:.5}})}
  O.F={box,V,nx,ny,bz,bl,K,TX,TY,el:D.el||{}};O.rev=(O.rev||0)+1};
const lvl=(a,w,h,x,y)=>{x=x<0?0:x>w-1.001?w-1.001:x;y=y<0?0:y>h-1.001?h-1.001:y;const i=x|0,j=y|0,u=x-i,v=y-j,o=j*w+i;return(a[o]*(1-u)+a[o+1]*u)*(1-v)+(a[o+w]*(1-u)+a[o+w+1]*u)*v};
// ground at a list of points: e height in km, l share of land, dz and dl how far these are from what the half-degree maps stand for. g.res = degrees between points (none for single places).
const ground=g=>{const n=g.n,e=new Float32Array(n),l=new Float32Array(n),F=O.F,o={e,l,dz:null,dl:null};if(!F){for(let i=0;i<n;i++){e[i]=bil(O.elev,g.la[i],g.lo[i])/255*6;l[i]=bil(O.land,g.la[i],g.lo[i])/255}return o}
  const[x0,y0,x1,y1]=F.box,r=g.res||0,B=r>=.42,V=F.V[clamp(Math.round(Math.log2(Math.max(r,.04)/.04)-.3),0,3)],known=r?null:O.elevAt;
  for(let i=0;i<n;i++){const la=g.la[i],lo=g.lo[i],f=clamp(Math.min(la-y0,y1-la,lo-x0,x1-lo)/.7,0,1);if(f<1){e[i]=bil(O.elev,la,lo)/255*6*(1-f);l[i]=bil(O.land,la,lo)/255*(1-f);if(!f)continue}const x=(lo-x0)*2-.5,y=(y1-la)*2-.5,bz=lvl(F.bz,F.nx,F.ny,x,y),bl=lvl(F.bl,F.nx,F.ny,x,y);let z=bz,k=bl;
    if(!B){z=lvl(V.z,V.w,V.h,(lo-x0)/V.s-.5,(y1-la)/V.s-.5);k=lvl(V.l,V.w,V.h,(lo-x0)/V.s-.5,(y1-la)/V.s-.5);const q=known&&known(la,lo);if(q!=null&&Math.abs(q-z)<.3){z=q;k=Math.max(k,.8)}if(!o.dz){o.dz=new Float32Array(n);o.dl=new Float32Array(n)}o.dz[i]=(z-bz)*f;o.dl[i]=(k-bl)*f}e[i]+=z*f;l[i]+=k*f}return o};
O.static=g=>g.st||(g.st=ground(g));
// the same for the dots of a map: lon(i), lat(j); s and g are the coarser grid's ground, k its cells per dot. Returns what has to be added to it: z (km), l, and w = 1 where the dot is water
O.groundFine=(lon,lat,w,h,res,s,g,k)=>{const F=O.F,[x0,y0,x1,y1]=F.box,V=F.V[clamp(Math.round(Math.log2(Math.max(res,.04)/.04)),0,3)],z=new Float32Array(w*h),l=new Float32Array(w*h),wt=new Uint8Array(w*h),nx=g.nx,X=[],Y=(a,n,m)=>{const x=clamp(a,0,n-1.001),i=x|0;return[i,x-i]};
  for(let i=0;i<w;i++){const lo=lon(i);X.push([...Y((lo-x0)/V.s-.5,V.w),...Y((i+.5)*k,nx),clamp(Math.min(lo-x0,x1-lo)/.7,0,1)])}
  const xa=Int32Array.from(X,q=>q[0]),xb=Float32Array.from(X,q=>q[1]),xc=Int32Array.from(X,q=>q[2]),xd=Float32Array.from(X,q=>q[3]),xf=Float32Array.from(X,q=>q[4]);
  for(let j=0;j<h;j++){const la=lat(j),fy=clamp(Math.min(la-y0,y1-la)/.7,0,1),[a,v]=Y((y1-la)/V.s-.5,V.h),[b,t]=Y((j+.5)*k,g.ny);for(let i=0;i<w;i++){const f=Math.min(fy,xf[i]),o=j*w+i,p=b*nx+xc[i],u=xd[i],A=(1-u)*(1-t),B=u*(1-t),C=(1-u)*t,E=u*t,lc=s.l[p]*A+s.l[p+1]*B+s.l[p+nx]*C+s.l[p+nx+1]*E;if(f<=0){wt[o]=lc<.3?1:0;continue}
      const q=a*V.w+xa[i],m=xb[i],A2=(1-m)*(1-v),B2=m*(1-v),C2=(1-m)*v,E2=m*v,zc=s.e[p]*A+s.e[p+1]*B+s.e[p+nx]*C+s.e[p+nx+1]*E,dz=(V.z[q]*A2+V.z[q+1]*B2+V.z[q+V.w]*C2+V.z[q+V.w+1]*E2-zc)*f,dl=(V.l[q]*A2+V.l[q+1]*B2+V.l[q+V.w]*C2+V.l[q+V.w+1]*E2-lc)*f;if(dz>.012||dz<-.012)z[o]=dz;if(dl>.03||dl<-.03)l[o]=dl;wt[o]=lc+dl<.3?1:0}}
  return{z,l,w:wt}};
// lapse rate in C per km on a 3-degree grid, and the land-minus-water difference in C at shore cells, for one model and hour
const LX=21,LY=10,LS=3;let LG=null;
const airF=memo(150,(who,h)=>{const F=O.F,[x0,y0,,y1]=F.box;if(!LG){const la=[],lo=[];for(let j=0;j<LY;j++)for(let i=0;i<LX;i++){la.push(y1-j*LS);lo.push(x0+i*LS)}LG={n:la.length,la,lo,res:LS,z:la.map((a,i)=>lvl(F.bz,F.nx,F.ny,(lo[i]-x0)*2-.5,(y1-a)*2-.5))}}
  const T=O.plain(who,'T',h,LG),U=O.plain(who,'U',h,LG),P=O.plain(who,'P',h,LG),G=new Float32Array(LG.n);
  const R=O.plain(who,'R',h,LG),t0=O.start/36e5+h,cold=.5+.5*Math.cos((t0/24-19)/365.25*2*Math.PI);// 1 in January, 0 in July: long nights fill the valleys with cold air
  for(let i=0;i<LG.n;i++){// between the ground and 850 mb the model's own difference tells how the air is layered; high ground, close to that level or above it, gets the usual 6
    const tm=(Math.min(T[i],U[i]+20)+U[i])/2+273.15,up=Math.max(0,29.27*tm*Math.log(P[i]/850)/1000-LG.z[i]),w=up/(up+1),sun=clamp(1.2*Math.cos(((t0%24+LG.lo[i]/15-15.5)/24)*2*Math.PI),-1,1)*(R[i]>.2?.4:1);G[i]=clamp(6*(1-w)+w*((T[i]-U[i])/Math.max(up,.4)-2)+sun*(sun>0?2.7:1.2+1.5*cold),-6,9.8)}
  return G});
const shoreF=memo(400,(who,h,src,k)=>{const{c,g}=O.F.K[k],S=O.plain(who,'T',h,g),o=new Float32Array(399);for(let i=0;i<g.n;i++)S[i]+=6*g.z[i];for(const{at,w,q}of c){let s=0;for(let i=0;i<25;i++)s+=w[i]*S[q[i]];o[at]=clamp(s,-14,14)}return o});
// worked out every 3 hours, with a straight line between
O.air=(who,h)=>{if(!O.F)return null;if(who==='u')who=others(h)>0?'g':'c';h=clamp(h,0,120);const a=Math.floor(h/3)*3,f=(h-a)/3,q=O.srcId||'';const two=f>.02&&a<120;return{A:airF(who,a,q),B:two?airF(who,a+3,q):null,f:two?f:0,who,a,q,K:{}}};
const shore=(A,k)=>k in A.K?A.K[k]:A.K[k]=O.F.K[k]?[shoreF(A.who,A.a,A.q,k),A.B?shoreF(A.who,A.a+3,A.q,k):null]:null;
// grids of both, at a list of points
O.airAt=(who,h,g)=>{const A=O.air(who,h),F=O.F,n=g.n,G=new Float32Array(n),K=new Float32Array(n);if(!A)return{G,K};const[x0,y0,x1,y1]=F.box,{A:P,B,f}=A,dl=O.static(g).dl;for(let i=0;i<n;i++){const la=g.la[i],lo=g.lo[i];if(la<y0||la>y1||lo<x0||lo>x1)continue;const x=(lo-x0)/LS,y=(y1-la)/LS,X=clamp((lo-x0)*2-.5,0,F.nx-1.001),Y=clamp((y1-la)*2-.5,0,F.ny-1.001);G[i]=lvl(P,LX,LY,x,y)*(1-f)+(f?lvl(B,LX,LY,x,y)*f:0);if(!g.res&&dl&&!dl[i])continue;const a=X/20|0,b=Y/18|0,k=shore(A,b*F.TX+a);if(k)K[i]=lvl(k[0],21,19,X-a*20,Y-b*18)*(1-f)+(f?lvl(k[1],21,19,X-a*20,Y-b*18)*f:0)}return{G,K}};
const local=O.local=(who,h,g,a)=>{const s=O.F?O.static(g):null;if(!s?.dz)return a;const{G,K}=O.airAt(who,h,g);for(let i=0;i<g.n;i++){const z=s.dz[i],l=s.dl[i];if(z||l)a[i]+=clamp(-G[i]*z,-13,13)+K[i]*l}return a};

/* ---- rain or snow ---- */
// wet-bulb temperature (Stull 2011): the temperature falling snow actually feels
const wet=(t,r)=>{r=clamp(r,.05,1)*100;return t*Math.atan(.151977*Math.sqrt(r+8.313659))+Math.atan(t+r)-Math.atan(r-1.676331)+.00391838*Math.pow(r,1.5)*Math.atan(.023101*r)-4.686035};
// above 0: cold enough for snow all the way down. Uses the ground (wet bulb) and the warm layer near 5,000 ft (850 mb).
O.cold=(t,u,rh,el)=>{const tw=wet(t,rh),a=1+clamp((-3-u)*.12,0,.8)-tw,b=.6-u+(el>1.1?(el-1.1)*25:0);/* high ground is up near that layer itself */return Math.min(a,b)};
O.kind=(t,u,rh,el)=>{const s=O.cold(t,u,rh,el);if(s>0)return 1;const tw=wet(t,rh);if(tw<=.1)return u>2.4&&el<1.3?3:2;return 0};// 0 rain, 1 snow, 2 sleet, 3 freezing rain
O.wetness=(h,g,R,who)=>{const y=clamp((h+O.n*6)/60,0,1.9999),k=Math.floor(y),f=y-k,o=new Float32Array(g.n),C=O.c?.H,z=clamp(h/6,0,20),j=Math.min(19,Math.floor(z)),t=z-j,q=C?.[j]&&C[j+1]?(who==='c'?1:who==='o'||!who?1-others(h):0):0;for(let i=0;i<g.n;i++){const la=g.la[i],lo=g.lo[i];o[i]=((q<1?(O.RH?bil(O.RH[k],la,lo)*(1-f)+bil(O.RH[k+1],la,lo)*f:178)*(1-q):0)+(q>0?(bil(C[j],la,lo)*(1-t)+bil(C[j+1],la,lo)*t)*q:0))/255;if(R[i]>.05)o[i]=Math.max(o[i],.9)}if(who==='u'&&O.u){const M=usAt('H',h,g);if(M.ok)for(let i=0;i<g.n;i++){const e=usEdge(g.la[i],g.lo[i],1,h);if(e>0){o[i]=o[i]*(1-e)+M.a[i]*e;if(R[i]>.05)o[i]=Math.max(o[i],.9)}}}return o};
O.fields=(who,h,g,more='')=>{const F={P:O.get(who,'P',h,g),R:O.get(who,'R',h,g),T:O.get(who,'T',h,g),U:O.get(who,'U',h,g)};if(more.includes('Z'))F.Z=O.get(who,'Z',h,g);F.RH=O.wetness(h,g,F.R,who);const st=O.static(g);F.C=new Float32Array(g.n);for(let i=0;i<g.n;i++)F.C[i]=O.cold(F.T[i],F.U[i],F.RH[i],st.e[i]);return F};
// snow-to-liquid ratio: near 5 to 1 around freezing, 10 to 1 at -3 C, up to 17 to 1 in deep cold
const ratio=(t,s)=>t>=-3?clamp(10-(t+3)*2.1,2.5,10)*Math.min(1,.45+s*.6):Math.min(17,10+(-3-t)*.9);
// totals from the start of the run, in 3-hour steps
O.totals=(who,g,h0,h1,acc)=>{if(!O.has(who,h1))h1=Math.max(h0,O.last[who]);acc=acc||{h:h0,snow:new Float32Array(g.n),rain:new Float32Array(g.n),ice:new Float32Array(g.n)};const st=O.static(g),sub=g.sub&&!!O.F;if(sub&&!acc.up){acc.up=new Float32Array(g.n);acc.dn=new Float32Array(g.n)}
  // g.sub: a map that shows finer ground. Snow is also added up for ground half a kilometre higher and lower, so that it can be read off for the height of every dot.
  const extra=(A,z,q,F,X,i)=>{const t=F.T[i]-X.G[i]*z,k=O.kind(t,F.U[i],F.RH[i],st.e[i]+z);if(k===1)A[i]+=q*ratio(t,O.cold(t,F.U[i],F.RH[i],st.e[i]+z))/10;else if(k===2)A[i]+=q*.2};
  while(acc.h<h1-.01){const dt=Math.min(3,h1-acc.h),m=acc.h+dt/2,F=O.fields(who,m,g),X=sub?O.airAt(who,m,g):null;for(let i=0;i<g.n;i++){const q=F.R[i]*dt;if(q<=0)continue;if(sub){extra(acc.up,.5,q,F,X,i);extra(acc.dn,-.5,q,F,X,i)}const k=O.kind(F.T[i],F.U[i],F.RH[i],st.e[i]);if(k===1){if(sub||st.l[i]>.3)acc.snow[i]+=q*ratio(F.T[i],F.C[i])/10}else if(k===2){acc.snow[i]+=q*.2;acc.rain[i]+=0}else if(k===3)acc.ice[i]+=q*.7;else acc.rain[i]+=q}acc.h+=dt}return acc};
O.lift_=lift;O.coreHas=(v,h)=>coreAt(v,h,{n:0,la:[],lo:[]}).w;
O.iconHas=(v,h)=>icon(v,h,{n:0,la:[],lo:[]}).w;
O.pts=L=>({n:L.length,la:L.map(p=>p[0]),lo:L.map(p=>p[1])});
// highs and lows at an hour
O.systems=(who,h)=>{const y=clamp(h/6,0,20),k=Math.min(19,Math.floor(y)),f=y-k;const list=m=>{const M=O[m],o=[];for(const s of(f<.5?M.sys[k]:M.sys[k+1])){const q=at(M,s[6],y);if(q)o.push(q)}return o};
  if(who==='i'||who==='h')return[];if(who==='u')return O.has('u',h)?finder(who,h):[];if(who==='c'||who==='o'&&others(h)<=.5)return O.c?finder(who,h):[];if(who!=='o')return !O.has(who,h)?[]:list(who).map(s=>({type:s[0],lat:s[1],lon:s[2],pc:s[3],prom:s[5],id:who+s[6],gid:who==='g'?s[6]:null,eid:who==='e'?s[6]:null}));
  const m=O.match(h),ug=new Set(m.filter(z=>z.s>.4).map(z=>z.g)),ue=new Set(m.filter(z=>z.s>.4).map(z=>z.e)),o=m.filter(z=>z.s>.4).map(z=>({type:z.type,lat:z.lat,lon:z.lon,pc:z.pc-(z.storm?.deepen||0)*z.s,prom:z.prom,id:'o'+z.g+'_'+z.e,gid:z.g,eid:z.e,storm:z.storm}));
  for(const s of list('g'))if(!ug.has(s[6]))o.push({type:s[0],lat:s[1],lon:s[2],pc:null,prom:s[5]*(1-O.share('P',h)),id:'og'+s[6]});for(const s of list('e'))if(!ue.has(s[6]))o.push({type:s[0],lat:s[1],lon:s[2],pc:null,prom:s[5]*O.share('P',h),id:'oe'+s[6]});
  return o.filter(s=>s.prom>3.2)};
// highs and lows read straight off a pressure map, for hours that only OLF covers
const FG=(()=>{const la=[],lo=[];for(let j=0;j<59;j++)for(let i=0;i<144;i++){la.push(72.5-j*2.5);lo.push(-180+i*2.5)}return{n:la.length,la,lo}})();
// centres on a grid of nx by ny points, d degrees apart, from la0 southward and lo0 eastward. Each one is moved off the grid point to the middle of its own core, so that a label follows its storm smoothly instead of hopping from point to point
O.centers=(P,nx,ny,la0,lo0,d,tropics,min,skip)=>{const o=[];for(let j=3;j<ny-3;j++){const la=la0-j*d;if(Math.abs(la)<tropics)continue;for(let i=0;i<nx;i++){const c=j*nx+i,p=P[c];if(skip&&skip[c])continue;for(const s of[1,-1]){let ok=true,r=0,n=0;for(let b=-3;b<=3&&ok;b++)for(let a=-4;a<=4;a++){if(!a&&!b)continue;const q=P[(j+b)*nx+(i+a+nx)%nx];if((q-p)*s<0||(q===p&&(b<0||b===0&&a<0))){ok=false;break}if(Math.abs(b)===3||Math.abs(a)===4){r+=q;n++}}if(!ok)continue;const m=(r/n-p)*s;if(m<=min)continue;
  const t=Math.max(1.5,m*.45);let w=0,x=0,y=0;for(let b=-3;b<=3;b++)for(let a=-4;a<=4;a++){const k=Math.max(0,1-(P[(j+b)*nx+(i+a+nx)%nx]-p)*s/t)*Math.cos((la-b*d)*Math.PI/180);w+=k;x+=k*a;y+=k*b}o.push({type:s>0?'L':'H',lat:la-y/w*d,lon:wrap(lo0+(i+x/w)*d),pc:p,prom:m,id:'c'+c,gid:null,eid:null})}}}return o};
// the same storms between two maps: each one moves from where it was to where it will be
O.glide=(A,B,f,km)=>{if(f<.001)return A;if(f>.999)return B;const Q=[],ua=new Set(),ub=new Set(),o=[];A.forEach((a,i)=>B.forEach((b,j)=>{if(a.type!==b.type)return;const q=dist(a.lat,a.lon,b.lat,b.lon);if(q<km)Q.push([q+12*Math.abs(a.pc-b.pc),i,j])}));for(const[,i,j]of Q.sort((a,b)=>a[0]-b[0])){if(ua.has(i)||ub.has(j))continue;ua.add(i);ub.add(j);const a=A[i],b=B[j],z=k=>a[k]+(b[k]-a[k])*f;o.push({...a,lat:z('lat'),lon:wrap(a.lon+wrap(b.lon-a.lon)*f),pc:z('pc'),prom:z('prom')})}
  if(f<.5)A.forEach((a,i)=>ua.has(i)||o.push(a));else B.forEach((b,j)=>ub.has(j)||o.push(b));return o};
let FE=null,FEr=-1;const found=memo(60,(who,h)=>{if(FEr!==(O.rev||0)||!FE){FE=O.static(FG).e.map(e=>e>1.5?1:0);FEr=O.rev||0}return O.centers(O.get(who,'P',h,FG),144,59,72.5,-180,2.5,20,3.2,FE)});
const finder=(who,h)=>{if(who==='u')return found(who,h);const k=Math.floor(h/6+1e-6)*6;return h-k<.01||k+6>120?found(who,h):O.glide(found(who,k),found(who,k+6),(h-k)/6,1100)};
// a plan for runs that nobody has written one for: the usual shares, and the main storms found in both GFS and Euro
O.autoPlan=()=>{const line=(...p)=>Array.from({length:21},(_,k)=>{const h=k*6;let i=1;while(i<p.length-1&&h>p[i][0])i++;const[a,b]=[p[i-1],p[i]],f=clamp((h-a[0])/(b[0]-a[0]),0,1);return+(a[1]+(b[1]-a[1])*f).toFixed(3)}),pos=m=>{const o={},M=O[m];(M.all?.sys||M.sys).forEach((f,k)=>f.forEach(s=>{if(s[0]==='L')(o[s[6]]=o[s[6]]||[])[k]=s}));return o},G=pos('g'),E=pos('e'),near=s=>s[1]>27&&s[1]<47.5&&s[2]>-104&&s[2]<-58,L=[],oe=O.off?.e||0;
  for(const g in G)for(const e in E){let n=0,d=0,best=null;const T=[];for(let k=0;k<21;k++){const a=G[g][k],b=E[e][k-oe];if(!a||!b)continue;const q=dist(a[1],a[2],b[1],b[2]);if(q>900)continue;n++;d+=q;const w=k<14?.42:.55,z=[k*6,a[1]+(b[1]-a[1])*w,wrap(a[2]+wrap(b[2]-a[2])*w)],p=(a[3]+b[3])/2;T.push(z);if(near([0,z[1],z[2]])&&(!best||p<best.p))best={p,h:z[0],la:z[1],lo:z[2],apart:q}}if(n>=3&&best&&best.p<1003)L.push({g:+g,e:+e,T,best,d:d/n,n})}
  L.sort((a,b)=>a.d-b.d);const ug=new Set(),ue=new Set(),S=[];for(const x of L)if(!ug.has(x.g)&&!ue.has(x.e)){ug.add(x.g);ue.add(x.e);S.push(x)}const rank=x=>x.best.p-(x.best.lo>-80?12:0);S.sort((a,b)=>rank(a)-rank(b));
  const day=h=>new Date(O.base+h*36e5).toLocaleDateString([],{weekday:'long'}),where=b=>b.lo>-78&&b.la<47&&(b.lo>-74||b.la<37)?'coast':b.lo<-90?'Plains':b.la>41&&b.lo<-76?'Great Lakes':b.la<36?'South':'Northeast',nm=b=>({coast:'Coastal storm',Plains:'Plains storm','Great Lakes':'Great Lakes storm',South:'Southern storm',Northeast:'Northeast storm'})[where(b)],mi=k=>Math.round(k*.6214/10)*10;
  const st=S.slice(0,3).map(x=>({name:nm(x.best),g:x.g,e:x.e,from:x.T[0][0],to:x.T[x.T.length-1][0],deepen:2,track:x.T,why:`GFS and Euro both have this low. At its strongest near the US, on ${day(x.best.h)}, they put it near ${Math.round(x.best.p)} mb and ${mi(x.best.apart)<20?'in almost the same place':'about '+mi(x.best.apart)+' miles apart'}. OLF moves both onto one track before averaging, so the rain and wind keep their shape, and makes it 2 mb deeper because models tend to be a little weak.`})),b=S[0]?.best;
  return{by:'OLF',auto:true,run:O.run,start:O.base,icon:{T:.27,R:.27},euro:{P:line([0,.5],[24,.42],[78,.42],[108,.5],[120,.6]),R:line([0,.5],[48,.48],[120,.55]),T:line([0,.5],[72,.55],[120,.6]),U:line([0,.5],[72,.55],[120,.6]),Z:line([0,.5],[72,.57],[120,.62])},regions:[],storms:st,
    headline:b?`${nm(b)} on ${day(b.h)}`:'No big storm near the US in the next few days',summary:b?`GFS and Euro agree on a low near ${Math.round(b.p)} mb around ${Math.round(b.la)}°N, ${Math.round(-b.lo)}°W on ${day(b.h)}${b.apart>250?', but they still place it well apart, so its timing and rain amounts can change':''}. The map shows where rain and snow fall around it.`:'Neither GFS nor Euro has a strong low over or near the eastern two thirds of the US in this period.',
    phases:[{from:0,to:24,method:'An even mix, then live corrections',confidence:'high',why:'GFS and Euro are still close to each other this early. An even average cancels some of the random error in each. Stations, radar and HRRR then correct it.'},{from:24,to:84,method:'Lean GFS on storm positions',confidence:'medium',why:'In a 2019 study of East Coast winter storms, the US model had the smaller position errors on days 1 to 4. The Euro counts for slightly more on temperature, which is OLF\'s own judgment.'},{from:84,to:121,method:'Lean Euro as the days go on',confidence:'low',why:'The Euro has done better from day 5. Storms that both models have are moved onto one track before averaging.'}]}};
O.firstPlan=()=>{const p=window.OD_PLAN;return p&&(!p.run||p.run===O.run)&&(!p.start||p.start===O.base)?p:O.auto_?.run===O.run?O.auto_:O.auto_=O.autoPlan()};
// a plan is written in hours from its own start; move it to the window now in use, and hand the hours after the last GFS and Euro maps to OLF
O.setPlan=p0=>{O.planSrc=p0;const d=(O.start-(p0.start||O.base))/36e5;const L=O.last||{g:120,e:120};let p=p0;if(d||L.g<120||L.e<120){const S=h=>h-d,k=d/6,e={};for(const v in p0.euro)e[v]=Array.from({length:21},(_,i)=>p0.euro[v][clamp(i+k,0,20)]);
    p={...p0,euro:e,regions:p0.regions.map(r=>({...r,from:S(r.from),to:S(r.to)})).filter(r=>r.to>0),storms:p0.storms.map(s=>({...s,from:S(s.from),to:S(s.to),track:s.track?.map(t=>[S(t[0]),t[1],t[2]]),icon:s.icon?.map(t=>[S(t[0]),t[1],t[2]])})).filter(s=>s.to>(d>0?12:0)),phases:p0.phases.map(x=>({...x,from:Math.max(0,S(x.from)),to:S(x.to)})).filter(x=>x.to>0&&x.from<O.hlast)};
    const both=Math.min(L.g,L.e);if(O.hlast>0&&both<Math.min(120,O.hlast)){p.phases=p.phases.filter(x=>x.from<both);if(p.phases.length)p.phases[p.phases.length-1].to=both;const g=L.g>L.e;p.phases.push({from:Math.max(0,both),to:O.hlast,method:g?'GFS with OLF':'Euro with OLF',confidence:'low',why:`The ${g?'Euro run on this page ends':'GFS run on this page ends'} here, so ${g?'the newer GFS':'the Euro'} carries on with OLF's own model beside it. With one big model fewer, trust this part less.`})}if(p.phases.length){p.phases[0].from=0;p.phases[p.phases.length-1].to=O.hlast>=120?121:O.hlast}if(O.hlast<120)p.phases.push({from:Math.max(0,O.hlast),to:121,method:"OLF's own model, alone",confidence:'low',why:"The GFS, Euro and ICON runs on this page "+(O.hlast>0?"end here":"have ended")+", so OLF carries the forecast by itself. It is the least proven part of the forecast: expect the timing and strength of storms to be off."});
    if(!p.storms.length&&p0.storms.length){p.headline="OLF's own model leads from here";p.summary="The storm that the first plan was built around is over. "+(O.hlast>0?'The other models still help for the first part of this forecast.':'These five days come from OLF, HRRR, stations and radar only.')}}
  O.plan=p;O.pc=null;O.rev=(O.rev||0)+1};
})();
