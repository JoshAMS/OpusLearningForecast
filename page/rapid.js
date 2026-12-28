/* OLF-Rapid: the lower 48 at 3 miles for the next 24 hours, made anew every hour in three strips that fade into each other.
   O.freshRapid(db) reads it, O.rapidOn switches it on: then "o" (OLF) means Rapid wherever and as long as Rapid has a map. */
{
const O=window.OD,{clamp}=O,H36=36e5,LN=Math.log(3000)/255;O.rapid=null;O.rapidOn=false;
const dec=async u=>{const im=new Image();im.src=u;await im.decode();const c=document.createElement('canvas');c.width=im.naturalWidth;c.height=im.naturalHeight;const x=c.getContext('2d',{willReadFrequently:true});x.drawImage(im,0,0);const d=x.getImageData(0,0,c.width,c.height).data,o=new Uint8Array(c.width*c.height);for(let i=0;i<o.length;i++)o[i]=d[i*4];return{w:c.width,h:c.height,d:o}};
const lv=(p,X,Y)=>{const{w,h,d}=p;X=clamp(X*w-.5,0,w-1.001);Y=clamp(Y*h-.5,0,h-1.001);const i=X|0,j=Y|0,u=X-i,v=Y-j,o=j*w+i;return(d[o]*(1-u)+d[o+1]*u)*(1-v)+(d[o+w]*(1-u)+d[o+w+1]*u)*v};
const SC={T:[108/255,-60],U:[88/255,-50],P:[130/255,935],W:[1/5.1,0],H:[1/255,0]},STEP={T:1,W:1,R:1,P:3,U:3,H:3},KEY={T:'T',R:'R',W:'Wd',P:'P',U:'U',H:'Q'};
O.mkRapid=async L=>{const S=[];for(const D of L){const t=Date.parse(D.t0),b=D.box;if(!(t<Date.now()+H36*2)||!(D.x1>D.x0)||!Array.isArray(D.T)||D.T.length<4)throw Error('not a usable Rapid run');const s={area:D.area,t,made:Date.parse(D.made),n:D.n,x0:b[0]+D.x0*(b[2]-b[0])/D.W,x1:b[0]+D.x1*(b[2]-b[0])/D.W,y0:b[1],y1:b[3],A:await dec(D.A),z:await dec(D.z)};
  for(const v in KEY){s[v]=[];for(const u of D[KEY[v]]||[])s[v].push(typeof u==='string'&&u.startsWith('data:image/')?await dec(u):null)}for(const a of s.R)if(a)for(let i=0;i<a.d.length;i++)if(a.d[i]<7)a.d[i]=0;S.push(s)}
  if(!S.length)return null;S.sort((a,b)=>a.x0-b.x0);const t=Math.min(...S.map(s=>s.t)),e=Math.min(...S.map(s=>s.t+s.n*H36));return{S,t,e,made:Math.max(...S.map(s=>s.made)),h0:(t-O.start)/H36,h1:(e-O.start)/H36}};
O.setRapid=async L=>{const R=await O.mkRapid(L);if(!R)return;O.rapid=R;O.rev=(O.rev||0)+1};
// its value at every place, and how much of it to take there (0 outside the country)
const read=(v,h,g)=>{const a=new Float32Array(g.n),w=new Float32Array(g.n);for(const s of O.rapid.S){const q=h-(s.t-O.start)/H36;if(q<-.01||q>s.n+.01)continue;const F=s[v];let y=v==='R'?clamp(q+.5,1,F.length-1):q/STEP[v],k=Math.min(Math.floor(y),F.length-1),m=Math.min(k+1,F.length-1),f=y-k;if(!F[k])k=m;if(!F[m])m=k;if(!F[k])continue;
  for(let i=0;i<g.n;i++){const la=g.la[i],lo=g.lo[i];if(la<=s.y0||la>=s.y1||lo<=s.x0||lo>=s.x1)continue;const X=(lo-s.x0)/(s.x1-s.x0),Y=(s.y1-la)/(s.y1-s.y0),e=lv(s.A,X,Y)/255;if(e<.004)continue;let t=lv(F[k],X,Y);if(m!==k&&f>.001)t=t*(1-f)+lv(F[m],X,Y)*f;a[i]+=e*(v==='R'?(t<5?0:.036*Math.exp(LN*t)):t*SC[v][0]+SC[v][1]);w[i]+=e}}
  for(let i=0;i<g.n;i++)if(w[i]>0){a[i]/=w[i];w[i]=Math.min(1,w[i])}return{a,w}};
const use=h=>O.rapidOn&&O.rapid&&!O.srcId&&h>=O.rapid.h0-.01&&h<=O.rapid.h1+.01,mix=(b,v,h,g)=>{const r=read(v,h,g);for(let i=0;i<g.n;i++)if(r.w[i]>0)b[i]=b[i]*(1-r.w[i])+r.a[i]*r.w[i];return b};
const get=O.get;O.get=(who,v,h,g)=>{const a=get(who,v,h,g);return who==='o'&&use(h)&&'TRPU'.includes(v)?mix(a,v,h,g):a};
const wet=O.wetness;O.wetness=(h,g,R,who)=>{const o=wet(h,g,R,who);if((!who||who==='o')&&use(h)){mix(o,'H',h,g);for(let i=0;i<g.n;i++)if(R[i]>.05)o[i]=Math.max(o[i],.9)}return o};
if(O.wind){const wind=O.wind;O.wind=(h,g,p)=>{const w=wind(h,g,p);if(use(h))mix(w.s,'W',h,g);return w}}
// OLF's own forecast takes its first day over the lower 48 from here too: it stands in for the 6-mile maps, fades out over its last 3 hours, and keeps the nudging by live reports
const high=(g,M)=>{const a=new Float32Array(g.n),w=new Float32Array(g.n);for(const s of O.rapid.S)for(let i=0;i<g.n;i++){const la=g.la[i],lo=g.lo[i];if(la<=s.y0||la>=s.y1||lo<=s.x0||lo>=s.x1)continue;const X=(lo-s.x0)/(s.x1-s.x0),Y=(s.y1-la)/(s.y1-s.y0),e=lv(s.A,X,Y)/255;if(e<.004)continue;a[i]+=e*lv(s.z,X,Y)*4/255;w[i]+=e}const[x0,y0,x1,y1]=M.box,Z={w:M.w,h:M.h,d:M.z};for(let i=0;i<g.n;i++)a[i]=w[i]>0?a[i]/w[i]-lv(Z,(g.lo[i]-x0)/(x1-x0),(y1-g.la[i])/(y1-y0)):0;return a};
O.usFine=(v,h,g,o,M)=>{const D=O.rapid;if(!D||O.srcId&&!O.viewFine||h<D.h0-.01||h>D.h1+.01||!SC[v]&&v!=='R')return;const k=clamp((D.h1-h)/3,0,1);if(k<=0)return;const r=read(v,h,g),dz=v==='T'&&M.z?high(g,M):null;for(let i=0;i<g.n;i++)if(r.w[i]>0){const q=r.w[i]*k;o[i]=o[i]*(1-q)+(r.a[i]+(dz?6*dz[i]:0))*q}};
// The forecast for a place is Rapid alone for as long as Rapid reaches, then the long-range run takes over within three hours. O.first(f): f works like that; the nudging by live reports stays
let FD=false,fk='',fw=0;O.firstW=(h,la,lo)=>{const D=O.rapid;if(!FD||!D||O.srcId||h<D.h0-.01||h>D.h1)return 0;const k=la+','+lo+','+D.made;if(k!==fk){fk=k;fw=read('T',D.h0,O.pts([[la,lo]])).w[0]}return fw*clamp((D.h1-h)/3,0,1)};
O.first=f=>{const a=O.rapidOn;O.rapidOn=false;FD=true;try{return f()}finally{FD=false;O.rapidOn=a}};
O.rapidHas=(la,lo)=>!!O.rapid&&read('T',O.rapid.h0,O.pts([[la,lo]])).w[0]>.5;
const seen={};O.freshRapid=async db=>{const M=(await Promise.all(['w','m','e'].map(a=>db.doc('us/rmeta_'+a).get()))).filter(d=>d.exists).map(d=>d.data()).filter(m=>/^[wme]$/.test(m.area)&&/^[ab]$/.test(m.slot)&&m.parts>0&&m.parts<20&&Date.now()-Date.parse(m.t0)<20*H36);if(!M.length||M.every(m=>seen[m.area]?.made===m.made))return false;
  const D=await Promise.all(M.map(async m=>{if(seen[m.area]?.made===m.made)return seen[m.area].D;const P=await Promise.all(Array.from({length:m.parts},(_,i)=>db.doc(`us/r_${m.area}_${m.slot}${i}`).get()));if(P.some(p=>!p.exists||p.data().made!==m.made))return null;const D=JSON.parse(P.map(p=>p.data().s).join(''));seen[m.area]={made:m.made,D};return D})),L=D.filter(Boolean);if(!L.length)return false;await O.setRapid(L);return true};
}
