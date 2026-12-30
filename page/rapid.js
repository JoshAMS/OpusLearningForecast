/* OLF-Rapid: the lower 48 at 3 miles for the next 24 hours, made anew every hour in three strips that fade into each other.
   Every fourth hour, just before a long run, the run goes on to 48 hours: its second day is O.rapid2, hours 24 to 48 on the same grid. It is used with that run only.
   O.freshRapid(db) reads it, O.rapidOn switches it on: then "o" (OLF) means Rapid wherever and as long as Rapid has a map. */
{
const O=window.OD,{clamp}=O,H36=36e5,LN=Math.log(3000)/255;O.rapid=O.rapid2=null;O.rapidOn=false;
const dec=async u=>{const im=new Image();im.src=u;await im.decode();const c=document.createElement('canvas');c.width=im.naturalWidth;c.height=im.naturalHeight;const x=c.getContext('2d',{willReadFrequently:true});x.drawImage(im,0,0);const d=x.getImageData(0,0,c.width,c.height).data,o=new Uint8Array(c.width*c.height);for(let i=0;i<o.length;i++)o[i]=d[i*4];return{w:c.width,h:c.height,d:o}};
const lv=(p,X,Y)=>{const{w,h,d}=p;X=clamp(X*w-.5,0,w-1.001);Y=clamp(Y*h-.5,0,h-1.001);const i=X|0,j=Y|0,u=X-i,v=Y-j,o=j*w+i;return(d[o]*(1-u)+d[o+1]*u)*(1-v)+(d[o+w]*(1-u)+d[o+w+1]*u)*v};
const SC={T:[108/255,-60],U:[88/255,-50],P:[130/255,935],W:[1/5.1,0],H:[1/255,0]},STEP={T:1,W:1,R:1,P:3,U:3,H:3},KEY={T:'T',R:'R',W:'Wd',P:'P',U:'U',H:'Q'};
O.mkRapid=async(L,ahead=2)=>{const S=[];for(const D of L){const t=Date.parse(D.t0),b=D.box;if(!(t<Date.now()+H36*ahead)||!(D.x1>D.x0)||!Array.isArray(D.T)||D.T.length<4)throw Error('not a usable Rapid run');const s={area:D.area,t,made:Date.parse(D.made),n:D.n,x0:b[0]+D.x0*(b[2]-b[0])/D.W,x1:b[0]+D.x1*(b[2]-b[0])/D.W,y0:b[1],y1:b[3],A:await dec(D.A),z:await dec(D.z)};
  for(const v in KEY){s[v]=[];for(const u of D[KEY[v]]||[])s[v].push(typeof u==='string'&&u.startsWith('data:image/')?await dec(u):null)}for(const a of s.R)if(a)for(let i=0;i<a.d.length;i++)if(a.d[i]<7)a.d[i]=0;S.push(s)}
  if(!S.length)return null;S.sort((a,b)=>a.x0-b.x0);const t=Math.min(...S.map(s=>s.t)),e=Math.min(...S.map(s=>s.t+s.n*H36));return{S,t,e,made:Math.max(...S.map(s=>s.made)),get h0(){return(t-O.start)/H36},set h0(x){},get h1(){return(e-O.start)/H36},set h1(x){}}};
O.setRapid=async L=>{const R=await O.mkRapid(L);if(!R)return;O.rapid=R;O.rev=(O.rev||0)+1};
// its value at every place, and how much of it to take there (0 outside the country)
const read=(v,h,g,D=O.rapid)=>{const a=new Float32Array(g.n),w=new Float32Array(g.n);for(const s of D.S){const q=h-(s.t-O.start)/H36;if(q<-.01||q>s.n+.01)continue;const F=s[v];let y=v==='R'?clamp(q+.5,1,F.length-1):q/STEP[v],k=Math.min(Math.floor(y),F.length-1),m=Math.min(k+1,F.length-1),f=y-k;if(!F[k])k=m;if(!F[m])m=k;if(!F[k])continue;
  for(let i=0;i<g.n;i++){const la=g.la[i],lo=g.lo[i];if(la<=s.y0||la>=s.y1||lo<=s.x0||lo>=s.x1)continue;const X=(lo-s.x0)/(s.x1-s.x0),Y=(s.y1-la)/(s.y1-s.y0),e=lv(s.A,X,Y)/255;if(e<.004)continue;let t=lv(F[k],X,Y);if(m!==k&&f>.001)t=t*(1-f)+lv(F[m],X,Y)*f;a[i]+=e*(v==='R'?(t<5?0:.036*Math.exp(LN*t)):t*SC[v][0]+SC[v][1]);w[i]+=e}}
  for(let i=0;i<g.n;i++)if(w[i]>0){a[i]/=w[i];w[i]=Math.min(1,w[i])}return{a,w}};
// a run is shown alone: hours 24 to 48 only if they belong to the very run that is open, never those of an older one
let over=false;const two=()=>O.rapid2&&(!O.srcId||over)&&O.rapid&&Math.abs(O.rapid2.t-O.rapid.t-864e5)<6e5&&O.rapid2.h1>O.rapid.h1?O.rapid2:null;O.rapidEnd=()=>two()?.h1??O.rapid?.h1;
// the first day of the run, and its second day if it went on to 48 hours. Gives [part, share]
const parts=h=>{const D=O.rapid,E=two(),o=[];if(E&&h>=E.h0-.01&&h<=E.h1+.01)o.push([E,1]);if(h>=D.h0-.01&&h<=D.h1+.01)o.push([D,o.length?clamp((D.h1-h)/3,0,1):1]);return o};
const use=h=>O.rapidOn&&O.rapid&&(!O.srcId||over)&&h>=O.rapid.h0-.01&&h<=O.rapidEnd()+.01,mix=(b,v,h,g)=>{for(const[D,k]of parts(h)){if(k<=0)continue;const r=read(v,h,g,D);for(let i=0;i<g.n;i++)if(r.w[i]>0){const q=r.w[i]*k;b[i]=b[i]*(1-q)+r.a[i]*q}}return b};
const get=O.get;O.get=(who,v,h,g)=>{const a=get(who,v,h,g);return who==='o'&&use(h)&&'TRPU'.includes(v)?mix(a,v,h,g):a};
const wet=O.wetness;O.wetness=(h,g,R,who)=>{const o=wet(h,g,R,who);if((!who||who==='o')&&use(h)){mix(o,'H',h,g);for(let i=0;i<g.n;i++)if(R[i]>.05)o[i]=Math.max(o[i],.9)}return o};
if(O.wind){const wind=O.wind;O.wind=(h,g,p)=>{const w=wind(h,g,p);if(use(h))mix(w.s,'W',h,g);return w}}
// OLF's own forecast takes its first day over the lower 48 from here too: it stands in for the 6-mile maps, fades out over its last 3 hours, and keeps the nudging by live reports
const high=(g,M,D)=>{const a=new Float32Array(g.n),w=new Float32Array(g.n);for(const s of D.S)for(let i=0;i<g.n;i++){const la=g.la[i],lo=g.lo[i];if(la<=s.y0||la>=s.y1||lo<=s.x0||lo>=s.x1)continue;const X=(lo-s.x0)/(s.x1-s.x0),Y=(s.y1-la)/(s.y1-s.y0),e=lv(s.A,X,Y)/255;if(e<.004)continue;a[i]+=e*lv(s.z,X,Y)*4/255;w[i]+=e}const[x0,y0,x1,y1]=M.box,Z={w:M.w,h:M.h,d:M.z};for(let i=0;i<g.n;i++)a[i]=w[i]>0?a[i]/w[i]-lv(Z,(g.lo[i]-x0)/(x1-x0),(y1-g.la[i])/(y1-y0)):0;return a};
O.usFine=(v,h,g,o,M)=>{const D0=O.rapid;if(!D0||O.srcId&&!O.viewFine||h<D0.h0-.01||!SC[v]&&v!=='R')return;const end=O.rapidEnd();if(h>end+.01)return;const fade=clamp((end-h)/3,0,1);for(const[D,k0]of parts(h)){const k=k0*(D===D0&&D0.h1<end?1:fade);if(k<=0)continue;const r=read(v,h,g,D),dz=v==='T'&&M.z?high(g,M,D):null;for(let i=0;i<g.n;i++)if(r.w[i]>0){const q=r.w[i]*k;o[i]=o[i]*(1-q)+(r.a[i]+(dz?6*dz[i]:0))*q}}};
// The forecast for a place is Rapid alone for as long as Rapid reaches, then the long-range run takes over within three hours. O.first(f): f works like that; the nudging by live reports stays
let FD=false,fk='',fw=0;O.firstW=(h,la,lo)=>{const D=O.rapid;const end=O.rapidEnd();if(!FD||!D||O.srcId||h<D.h0-.01||h>end)return 0;const k=la+','+lo+','+D.made;if(k!==fk){fk=k;fw=read('T',D.h0,O.pts([[la,lo]])).w[0]}return fw*clamp((end-h)/3,0,1)};
O.first=f=>{const a=O.rapidOn;O.rapidOn=false;FD=true;try{return f()}finally{FD=false;O.rapidOn=a}};
O.rapidHas=(la,lo)=>!!O.rapid&&read('T',O.rapid.h0,O.pts([[la,lo]])).w[0]>.5;
// where the pieces of a run lie. Each run has a name of its own (id); the list "hist" in the record of each strip names those of the last hours
const ID=/^R[wme]2?_\d{9,11}$/,okM=m=>/^[wme]$/.test(m.area)&&(ID.test(m.id)||/^[ab]$/.test(m.slot))&&m.parts>0&&m.parts<20,piece=(m,q,i)=>ID.test(m.id)?`arch/${m.id}_${i}`:`us/r${q}_${m.area}_${m.slot}${i}`,
 got=async(db,p)=>{for(let k=0;;k++)try{return await db.doc(p).get()}catch(e){if(k>3)throw e;await new Promise(f=>setTimeout(f,700*2**k+Math.random()*500))}},// a piece that does not come at once is asked for again
 read1=async(db,m,q='')=>{const P=await Promise.all(Array.from({length:m.parts},(_,i)=>got(db,piece(m,q,i))));return P.some(p=>!p.exists||p.data().made!==m.made)?null:JSON.parse(P.map(p=>p.data().s).join(''))};
let HL=[],HL2=[],XR={};// XR: on GitHub the runs of three days are still there, listed in us/rarch
const lists=(M,back)=>{const B=new Map(),q=back?'2':'';for(const m of[...'wme'.split('').map(a=>({area:a,hist:XR[a+q]})),...M])for(const h of Array.isArray(m.hist)?m.hist:[])if(ID.test(h.id)&&h.parts>0&&h.parts<20&&isFinite(Date.parse(h.t0))){const t=Date.parse(h.t0)-back*H36;if(!B.has(t))B.set(t,{t,P:{}});B.get(t).P[m.area]={...h,area:m.area}}return[...B.values()].filter(x=>x.P.w&&x.P.m&&x.P.e).sort((a,b)=>b.t-a.t)};
// the older runs that are still there: every hour of the last twelve, and which of them went on to 48 hours
O.rapidRuns=()=>O.rapid?HL.filter(r=>r.t<O.rapid.t-6e5).map(r=>({t:r.t,two:HL2.some(x=>x.t===r.t)})):[];
const kept=new Map();O.openRapid=async(db,t)=>{if(kept.has(t))return kept.get(t);const r=HL.find(x=>x.t===t),two=HL2.find(x=>x.t===t);if(!r)throw Error('no such run');const all=async(x,q)=>{const D=await Promise.all('wme'.split('').map(a=>read1(db,x.P[a],q)));if(D.some(d=>!d))throw Error('run is not complete');return D},o={t,R:await O.mkRapid(await all(r,'')),R2:null};if(two)try{o.R2=await O.mkRapid(await all(two,'2'),30)}catch(e){console.warn('second day of that run not read',e)}kept.set(t,o);if(kept.size>2)kept.delete(kept.keys().next().value);return o};
// inside f the older run r stands in for the newest one. Around the lower 48 lies the long-range run of the same hour (r.base); if that one is gone there is no map there, and O.rapidOnly says so
O.rapidOnly=false;O.rapidView=(f,r)=>{const go=()=>{const K=[O.rapid,O.rapid2,O.rapidOn,O.live,O.rapidOnly,O.srcId,over];O.rapid=r.R;O.rapid2=r.R2;O.rapidOn=true;O.live=null;O.rapidOnly=!r.base;if(r.base){O.srcId+='r'+r.t;over=true}try{return f()}finally{[O.rapid,O.rapid2,O.rapidOn,O.live,O.rapidOnly,O.srcId,over]=K}};return r.base?O.view(go,r.base):go()};
O.rapidShare=(h,g)=>{const w=new Float32Array(g.n);for(const[D]of parts(h)){const r=read('T',clamp(h,D.h0,D.h1),g,D);for(let i=0;i<g.n;i++)w[i]=Math.max(w[i],r.w[i])}return w};
O.rainScore=null;const seen={};O.freshRapid=async db=>{let M=(await Promise.all(['w','m','e'].map(a=>got(db,'us/rmeta_'+a)))).filter(d=>d.exists).map(d=>d.data()).filter(m=>okM(m)&&Date.now()-Date.parse(m.t0)<20*H36);{const H=M.map(m=>m.hr).filter(h=>Array.isArray(h)&&h.length===5);if(H.length)O.rainScore=[1,3,6,9,12].map((l,j)=>{const s=i=>[0,1,2,3].map(k=>H.reduce((a,h)=>a+(+h[j]?.[i]?.[k]||0),0)),r=s(0),h=s(1);return r[3]>0&&r[2]>0&&h[2]>0?{l,n:r[3],r:1-r[1]/r[2],h:1-h[1]/h[2]}:null}).filter(Boolean)}
  // the three strips of one and the same hour: while a new run is still coming in, the one before stays
  try{const x=await db.doc('us/rarch').get();XR=x.exists&&x.data()||{}}catch(e){}
  const N=lists(M,0);if(N.length)HL=N;const T=N.length?N.slice(0,3).map(x=>'wme'.split('').map(a=>x.P[a])):M.length?[M]:[];
  for(const M of T){if(M.every(m=>seen[m.area]?.made===m.made))return false;const L=await Promise.all(M.map(m=>read1(db,m)));if(L.some(x=>!x)){console.warn('a piece of this Rapid run is missing, the run before is taken',M[0].t0);continue}await O.setRapid(L);for(const m of M)seen[m.area]={made:m.made};return true}
  if(T.length)throw Error('no complete Rapid run');return false};
// the second day: all three strips of the same hour, or none
let got2=0;O.freshRapid2=async db=>{const M=(await Promise.all(['w','m','e'].map(a=>got(db,'us/rmeta2_'+a)))).filter(d=>d.exists).map(d=>d.data()).filter(m=>okM(m)&&Date.now()-Date.parse(m.t0)<20*H36);// while a new one is still coming in strip by strip, the older ones stay on the list, and the newest complete one is used
  const N=lists(M,24);if(!N.length)return false;const nl=N.map(x=>x.t).join()!==HL2.map(x=>x.t).join();HL2=N;
  for(const x of N.slice(0,2)){if(got2===x.t)return nl;const D=await Promise.all('wme'.split('').map(a=>read1(db,x.P[a],'2')));if(D.some(d=>!d))continue;const R=await O.mkRapid(D,30);if(!R)continue;O.rapid2=R;got2=x.t;O.rev=(O.rev||0)+1;return true}
  return nl};
}
