/* Older OLF runs. Each run keeps its finished five-day forecast in the page's database; this file lists them, opens one, and lets the maps draw it.
   O.runs.list(db), O.runs.open(db,id), O.runs.use(run or null), O.view(f): inside f, "o" (OLF) means the opened run. */
{
const O=window.OD,{clamp}=O,H36=36e5,LN=Math.log(300)/255,SC={T:[108/255,-60],U:[88/255,-50],P:[130/255,935]};let A=null,on=false,L=[];const kept=new Map();
const get=O.get,plain=O.plain,sys=O.systems,wet=O.wetness,has=O.has;
const bil=(p,la,lo)=>{const{w,h,d}=p;let fx=(lo+180)/360*w-.5,fy=(90-la)/180*h-.5;fy=fy<0?0:fy>h-1.001?h-1.001:fy;fx=(fx%w+w)%w;const i=fx|0,j=fy|0,u=fx-i,v=fy-j,i1=i+1===w?0:i+1,o=j*w,q=o+w;return(d[o+i]*(1-u)+d[o+i1]*u)*(1-v)+(d[q+i]*(1-u)+d[q+i1]*u)*v};
const at=(F,y,g)=>{const k=clamp(Math.floor(y),0,19),f=y-k,a=F[k]||F[k+1],b=F[k+1]||F[k],o=new Float32Array(g.n);if(!a)return o;for(let i=0;i<g.n;i++)o[i]=f<.001||a===b?bil(a,g.la[i],g.lo[i]):bil(a,g.la[i],g.lo[i])*(1-f)+bil(b,g.la[i],g.lo[i])*f;return o};
const hh=h=>h+(O.start-A.start)/H36;// hour of this page -> hour of the opened run's own window
// the value kept with the run, and the same with the ground's detail in it
O.plain=(who,v,h,g)=>{if(!on||who!=='o')return plain(who,v,h,g);if(A.c&&SC[v]||A.c&&v==='R')return O.raw_(v,h,g);return A.u&&(SC[v]||v==='R')?O.addUs(v,h,g,small(v,h,g)):small(v,h,g)};
const small=(v,h,g)=>{const t=hh(h);if(v==='R'){const a=at(A.R,clamp(t/6+.5,3,20),g);for(let i=0;i<g.n;i++)a[i]=a[i]<5?0:.036*Math.exp(LN*a[i]);return a}if(!SC[v])return plain('c',v,clamp(h,0,120),g);const a=at(A[v],clamp(t/6,2,20),g),[s,b]=SC[v];for(let i=0;i<g.n;i++)a[i]=a[i]*s+b;return a};
O.get=(who,v,h,g)=>{if(!on||who!=='o')return get(who,v,h,g);const a=O.plain(who,v,h,g);return v==='T'?O.local(who,h,g,a):a};
O.wetness=(h,g,R,who)=>{if(!on||who&&who!=='o')return wet(h,g,R,who);const o=at(A.H,clamp(hh(h)/6,2,20),g);for(let i=0;i<g.n;i++)o[i]/=255;if(A.u)O.addUs('H',h,g,o);for(let i=0;i<g.n;i++){if(R[i]>.05)o[i]=Math.max(o[i],.9)}return o};
O.has=(w,h)=>on&&w==='o'?hh(h)>=11.9&&hh(h)<=120.01:has(w,h);
O.systems=(who,h)=>{if(!on||who!=='o')return sys(who,h);const y=clamp(hh(h)/6,2,20),k=Math.min(19,Math.floor(y)),f=y-k,B=new Map((A.sys[k+1]||[]).map(s=>[s[5],s])),o=[],put=(s,la,lo,pc)=>o.push({type:s[0],lat:la,lon:lo,pc:pc??Math.round(O.get('o','P',h,O.pts([[la,lo]]))[0]),prom:s[4],id:'a'+s[5]});
  for(const s of A.sys[k]||[]){const b=B.get(s[5]);if(b){const d=((b[2]-s[2]+540)%360)-180;put(s,s[1]+(b[1]-s[1])*f,O.wrap(s[2]+d*f),s[3]!=null&&b[3]!=null?s[3]+(b[3]-s[3])*f:null);B.delete(s[5])}else if(f<.5)put(s,s[1],s[2],s[3])}if(f>=.5)for(const s of B.values())put(s,s[1],s[2],s[3]);return o};
// a run of the last days brings its detailed US maps (u), the run before the newest also its full maps (c) and its 3-mile maps (r)
O.view=f=>{if(!A)return f();const l=O.live,was=on,id=O.srcId,K=[O.c,O.u,O.solo,O.rapid,O.rapidOn,O.viewFine];on=true;O.live=null;O.srcId=A.id;if(A.c){A.c.sh=hh(0);O.c=A.c}if(A.u){const n=A.u.n;A.u.h0=(A.u.an-O.start)/H36;A.u.h1=A.u.h0+n;O.u=A.u;O.solo=true;O.viewFine=true;O.rapidOn=false;O.rapid=A.r||null;if(A.r){A.r.h0=(A.r.t-O.start)/H36;A.r.h1=(A.r.e-O.start)/H36}}try{return f()}finally{on=was;O.live=l;O.srcId=id;[O.c,O.u,O.solo,O.rapid,O.rapidOn,O.viewFine]=K}};
// "1 PM run": runs are named after the hour they were made
const name=t=>new Date(Math.floor(t/H36)*H36).toLocaleString([],{weekday:'short',hour:'numeric'}),ok=r=>r&&/^\d{10,14}$/.test(r.id)&&isFinite(Date.parse(r.made))&&r.parts>0&&r.parts<20&&isFinite(r.start);
const dec=async u=>{const im=new Image();im.src=u;await im.decode();const c=document.createElement('canvas');c.width=im.naturalWidth;c.height=im.naturalHeight;const x=c.getContext('2d',{willReadFrequently:true});x.drawImage(im,0,0);const d=x.getImageData(0,0,c.width,c.height).data,o=new Uint8Array(c.width*c.height);for(let i=0;i<o.length;i++)o[i]=d[i*4];return{w:c.width,h:c.height,d:o}};
// what else is still there of a run: files beside the page, and the second set of records, which holds the run before the newest
const more=async(db,r,D,o)=>{try{const s=await db.doc('us/uruns').get(),L=(s.exists&&Array.isArray(s.data().runs)?s.data().runs:[]).filter(x=>/^\d{10,14}$/.test(x.id)&&x.an===D.an).sort((a,b)=>Math.abs(Date.parse(a.made)-r.t)-Math.abs(Date.parse(b.made)-r.t)),u=L[0],J=async f=>{const q=await fetch('old/'+f);if(!q.ok)throw Error('no '+f);return q.json()};
  if(u){const M=await O.mkUs(await J('us_'+u.id+'.json'));M.n=M.h1-M.h0;o.u=M;if(u.r)try{o.r=await O.mkRapid(await J('r_'+u.id+'.json'))}catch(e){console.warn('3-mile maps of that run not read',e)}}}catch(e){console.warn('detailed maps of that run not read',e)}
  try{const m=await db.doc('core/meta').get(),p=m.exists&&m.data().prev;if(o.u&&p&&p.made===D.made&&/^[ab]$/.test(p.slot)&&p.parts>0&&p.parts<20){const P=await Promise.all(Array.from({length:p.parts},(_,i)=>db.doc('core/'+p.slot+i).get()));if(P.every(q=>q.exists&&q.data().run===p.run)){const F=JSON.parse(P.map(q=>q.data().s).join(''));if(F.made===p.made)o.c=await O.mkCore(F)}}}catch(e){console.warn('full maps of that run not read',e)}};
O.runs={name,get cur(){return A},get all(){return L},
  // the name of the newest run, the one the page itself shows
  now:()=>O.c?name(O.c.made||O.c.an):null,
  list:async db=>{const s=await db.doc('core/runs').get(),R=s.exists&&Array.isArray(s.data().runs)?s.data().runs:[];return L=R.filter(ok).map(r=>({...r,t:Date.parse(r.made),end:r.start+120*H36})).sort((a,b)=>b.t-a.t)},
  open:async(db,id)=>{const r=L.find(r=>r.id===id);if(!r)throw Error('no such run');if(kept.has(id))return kept.get(id);const P=await Promise.all(Array.from({length:r.parts},(_,i)=>db.doc('arch/'+id+'_'+i).get()));if(P.some(p=>!p.exists||p.data().id!==id))throw Error('run is not complete');const D=JSON.parse(P.map(p=>p.data().s).join('')),o={id,t:r.t,name:name(r.t),start:r.start,run:Date.parse(D.run),an:Date.parse(D.an),models:D.models||{},sys:D.sys,late:r.late};
    for(const v of'TUPRH'){o[v]=[];for(const u of D[v])o[v].push(typeof u==='string'&&u.startsWith('data:image/')?await dec(u):null)}for(let k=3;k<20;k++)if(!o.H[k]&&o.H[k-1]&&o.H[k+1]){const a=o.H[k-1],b=o.H[k+1],d=new Uint8Array(a.d.length);for(let i=0;i<d.length;i++)d[i]=(a.d[i]+b.d[i])/2;o.H[k]={w:a.w,h:a.h,d}}for(const a of o.R)if(a)for(let i=0;i<a.d.length;i++)if(a.d[i]<7)a.d[i]=0;await more(db,r,D,o);kept.set(id,o);if(kept.size>3)kept.delete(kept.keys().next().value);return o},
  use:r=>{A=r;O.rev=(O.rev||0)+1}};
}
