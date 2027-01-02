/* Two weeks out. The engine sends, for each of 14 days, the likely high and low with their spread, the chance of rain or snow and the amount, worked out from a group of OLF forecasts,
   and 12-hourly maps of the main run after day 5.
   O.setLong(D); O.longAt(la,lo) -> days; O.longView(f): inside f, "o" (OLF) at hour h > 120 means the main run's map. Also here: the table of the scorecard, O.scoreTable. */
{
const O=window.OD,{clamp}=O,H36=36e5,LN=Math.log(300)/255,SC={T:[108/255,-60],U:[88/255,-50],P:[130/255,935]};let L=null,on=false;O.long=null;
const dec=async u=>{const im=new Image();im.src=u;await im.decode();const c=document.createElement('canvas');c.width=im.naturalWidth;c.height=im.naturalHeight;const x=c.getContext('2d',{willReadFrequently:true});x.drawImage(im,0,0);const d=x.getImageData(0,0,c.width,c.height).data,o=new Uint8Array(c.width*c.height);for(let i=0;i<o.length;i++)o[i]=d[i*4];return{w:c.width,h:c.height,d:o}};
const bil=(p,la,lo)=>{const{w,h,d}=p;let fx=(lo+180)/360*w-.5,fy=(90-la)/180*h-.5;fy=clamp(fy,0,h-1.001);fx=(fx%w+w)%w;const i=fx|0,j=fy|0,u=fx-i,v=fy-j,i1=i+1===w?0:i+1,o=j*w,q=o+w;return(d[o+i]*(1-u)+d[o+i1]*u)*(1-v)+(d[q+i]*(1-u)+d[q+i1]*u)*v};
O.setLong=async D=>{const n=D?.days?.length;if(!(n>=7&&n<=16)||!D.days.every(d=>/^\d{4}-\d\d-\d\d$/.test(d))||['hi','lo','hs','ls','wet','mm'].some(k=>!Array.isArray(D[k])||D[k].length!==n))throw Error('not a two-week forecast');
  const o={run:Date.parse(D.run),made:Date.parse(D.made),n:+D.n||0,days:D.days.slice(),maps:{h:[]}};for(const k of['hi','lo','hs','ls','wet','mm']){o[k]=[];for(const u of D[k])o[k].push(await dec(u))}
  if(Array.isArray(D.maps?.h)&&D.maps.h.length>4){o.maps.h=D.maps.h.map(Number);if(D.maps.T)for(const v of'TPRU'){o.maps[v]=[];for(const u of D.maps[v]||[])o.maps[v].push(await dec(u))}for(const a of o.maps.R||[])for(let i=0;i<a.d.length;i++)if(a.d[i]<7)a.d[i]=0}
  if(Array.isArray(D.add)&&D.add.length===2)try{o.add=[await dec(D.add[0]),await dec(D.add[1])]}catch(e){o.add=null}// what the last step added on the first 5 days and the detailed forecast must not undo
  if(Array.isArray(D.st))o.st=D.st.filter(s=>Array.isArray(s)&&s.length===4&&s.every(Number.isFinite));// what weather stations still differ by: lat*100, lon*100, high, low (tenths of a degree C)
  L=O.long=o;O.rev=(O.rev||0)+1};
O.longAt=(la,lo)=>!L?[]:L.days.map((d,i)=>{const v=k=>bil(L[k][i],la,lo),mm=v('mm');return{d,hi:v('hi')*SC.T[0]-60,lo:v('lo')*SC.T[0]-60,hs:v('hs')/20,ls:v('ls')/20,wet:clamp(v('wet')/255,0,1),mm:mm<4?0:.2*Math.exp(Math.log(500)*mm/255)}});
/* The two-week maps are coarse. The days that the detailed forecast covers too show how far a place usually differs from them (height, shore, city): that difference is carried on.
   D: finished days of the detailed forecast, [{d:'2026-12-25', hi, lo}] */
O.longFor=(la,lo,D)=>{const A=O.longAt(la,lo),e=L?.add?L.add.map(p=>(bil(p,la,lo)-128)/10):[0,0],q=(D||[]).map(x=>{const a=A.find(y=>y.d===x.d);return a&&[x.hi-a.hi+e[0],x.lo-a.lo+e[1]]}).filter(Boolean),m=k=>q.length?clamp(q.reduce((s,x)=>s+x[k],0)/(q.length+.5),-9,9):0;let a=m(0),b=m(1);
  // a weather station close by has shown its own steady difference: it counts half in the lower 48, where the 3-mile runs know the place too, and more elsewhere
  let s0=null,d0=40;for(const s of L?.st||[]){const y=(s[0]/100-la)*111,x=(s[1]/100-lo)*111*Math.cos(la*Math.PI/180),d=Math.hypot(x,y);if(d<d0){d0=d;s0=s}}
  if(s0){const us=la>25&&la<49.5&&lo>-125&&lo<-67,w=(us?.5:.8)*(1-d0/40);a+=w*(s0[2]/10-a);b+=w*(s0[3]/10-b)}
  return A.map(x=>{let hi=x.hi+a,lo=x.lo+b;if(hi<lo+1){const c=(hi+lo)/2;hi=c+.5;lo=c-.5}return{...x,hi,lo,k:hi+lo<1.5&&hi<2.5?1:hi<6&&lo<1?2:0}})};// k: 0 rain, 1 snow, 2 could be either
// chance of a wet day on a map: d is a date like 2026-12-31, before or after the days there are the nearest one is used
O.longDay=d=>!L?-1:clamp(L.days.findIndex(x=>x>=d)<0?L.days.length-1:L.days.findIndex(x=>x>=d),0,L.days.length-1);
O.longChance=(i,g)=>{const o=new Float32Array(g.n),p=L.wet[i];for(let k=0;k<g.n;k++)o[k]=clamp(bil(p,g.la[k],g.lo[k])/255,0,1);return o};
O.dayKey=t=>{const d=new Date(t);return d.getFullYear()+'-'+String(d.getMonth()+1).padStart(2,'0')+'-'+String(d.getDate()).padStart(2,'0')};
/* ---- maps after day 5 ---- */
const lh=h=>h+(O.start-L.run)/H36;// hour of this page -> hour of the long run
O.longHas=h=>!!L&&L.maps.h.length>4&&lh(h)>=L.maps.h[0]&&lh(h)<=L.maps.h[L.maps.h.length-1]+.01;
// The maps themselves come apart from the daily numbers and are read only when somebody looks past day 5.
O.longReady=()=>!!L&&L.maps.T?.length>0&&L.maps.T.length===L.maps.h.length;
let src=null,busy=null;O.longFrom=(db,M)=>{src={db,M};busy=null};
O.longLoad=()=>{if(O.longReady())return Promise.resolve(true);if(busy)return busy;if(!L||!src||!(src.M.mparts>0))return Promise.reject(Error('no two-week maps'));const l=L,{db,M}=src,p=(async()=>{const P=await Promise.all(Array.from({length:M.mparts},(_,i)=>db.doc('core/m'+M.slot+i).get()));if(P.some(x=>!x.exists||x.data().made!==M.made))throw Error('maps are not complete');const D=JSON.parse(P.map(x=>x.data().s).join('')),o={};if(D.h.length!==l.maps.h.length||D.h.some((h,i)=>+h!==l.maps.h[i]))throw Error('maps do not fit');
  for(const v of'TPRU'){o[v]=[];for(let i=0;i<D[v].length;i+=12)o[v].push(...await Promise.all(D[v].slice(i,i+12).map(dec)))}for(const a of o.R)for(let i=0;i<a.d.length;i++)if(a.d[i]<7)a.d[i]=0;Object.assign(l.maps,o);O.rev=(O.rev||0)+1;return true})();busy=p;p.catch(()=>{if(busy===p)busy=null});return p};
O.longHours=()=>!L||L.maps.h.length<5?[]:L.maps.h.map(h=>h-(O.start-L.run)/H36);
{const get=O.get,plain=O.plain,wet=O.wetness,sys=O.systems,has=O.has;const at=(v,h,g)=>{const H=L.maps.h,t=lh(h),o=new Float32Array(g.n);let k=0;while(k<H.length-2&&H[k+1]<=t)k++;const f=clamp((t-H[k])/(H[k+1]-H[k]),0,1),A=L.maps[v][k],B=L.maps[v][k+1];for(let i=0;i<g.n;i++){const x=f<.999?bil(A,g.la[i],g.lo[i]):0;o[i]=f<.001?x:x*(1-f)+bil(B,g.la[i],g.lo[i])*f;o[i]=v==='R'?(o[i]<5?0:.036*Math.exp(LN*o[i])):o[i]*SC[v][0]+SC[v][1]}return o};
O.plain=(w,v,h,g)=>on&&w==='o'&&'TPRU'.includes(v)?at(v,h,g):plain(w,v,h,g);O.get=(w,v,h,g)=>on&&w==='o'&&'TPRU'.includes(v)?at(v,h,g):get(w,v,h,g);O.has=(w,h)=>on&&w==='o'?true:has(w,h);
O.wetness=(h,g,R,w)=>on?Float32Array.from(R,r=>r>.05?.9:.7):wet(h,g,R,w);
let memo={};O.systems=(w,h)=>{if(!on||w!=='o')return sys(w,h);const key=L.made+'|'+h;if(memo.key===key)return memo.v;const nx=180,ny=80,la=[],lo=[];for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){la.push(79-j*2);lo.push(-179+i*2)}const o=O.centers(at('P',h,{n:la.length,la,lo}),nx,ny,79,-179,2,16,3);for(const c of o)c.pc=Math.round(c.pc);memo={key,v:o};return o};
O.longView=(f,alt)=>{const keep=L,was=on;if(alt)L=alt;if(!L)return null;const l=O.live;on=true;O.live=null;const s=O.srcId;O.srcId='long'+L.made;try{return f()}finally{on=was;O.live=l;O.srcId=s;L=keep}}}
/* ---- looking back: saved two-week runs, and OLF's own maps of what happened, made from observations ---- */
const ID=v=>'S'+v.slice(0,13).replace(/[-T]/g,'');
O.longWith=(l,f)=>{const k=L;L=l;try{return f()}finally{L=k}};// inside f the two weeks are those of another run
O.back={
  // the two weeks that belong to an older run: the run before the newest still has all its maps, some others are kept with a map every 12 hours. r: {t: when it was made}
  forRun:async(db,r)=>{const near=x=>Math.abs(Date.parse(x)-r.t)<100*6e4,/* sets are 4 hours apart; a part that had to run twice is later than the rest */s=await db.doc('core/long').get(),p=s.exists&&s.data().prev;
    if(p&&near(p.made)&&/^[ab]$/.test(p.slot)&&p.mparts>0&&p.mparts<30&&Array.isArray(p.days))try{const P=await Promise.all(Array.from({length:p.mparts},(_,i)=>db.doc('core/m'+p.slot+i).get()));if(P.some(x=>!x.exists||x.data().made!==p.made))throw Error('maps are gone');const D=JSON.parse(P.map(x=>x.data().s).join('')),o={run:Date.parse(p.run),made:Date.parse(p.made),n:p.n,days:p.days,maps:{h:D.h.map(Number)}};
      for(const v of'TPRU'){o.maps[v]=[];for(let i=0;i<D[v].length;i+=12)o.maps[v].push(...await Promise.all(D[v].slice(i,i+12).map(dec)))}for(const a of o.maps.R)for(let i=0;i<a.d.length;i++)if(a.d[i]<7)a.d[i]=0;return o}catch(e){console.warn('full two-week maps of that run not read',e)}
    const k=(await O.back.list(db)).runs.find(x=>near(x.made));if(!k)return null;const o=await O.back.open(db,k);o.days=k.days;return o},
  list:async db=>{const s=await db.doc('core/lruns').get();if(!s.exists)return{runs:[],seen:[]};const d=s.data();return{runs:(d.runs||[]).filter(r=>/^\d+$/.test(r.id)&&r.parts>0&&r.parts<20).sort((a,b)=>Date.parse(b.made)-Date.parse(a.made)),seen:(d.seen||[]).filter(v=>isFinite(Date.parse(v)))}},
  open:async(db,r)=>{const D=await O.piece(r,'L',async()=>{const P=await Promise.all(Array.from({length:r.parts},(_,i)=>db.doc('arch/L'+r.id+'_'+i).get()));if(P.some(p=>!p.exists))throw Error('run is not complete');return JSON.parse(P.map(p=>p.data().s).join(''))}),o={run:Date.parse(D.run),made:Date.parse(D.made),n:+D.n||0,maps:{h:D.maps.h.map(Number)}};for(const v of'TPRU'){o.maps[v]=[];for(const u of D.maps[v])o.maps[v].push(await dec(u))}for(const a of o.maps.R)for(let i=0;i<a.d.length;i++)if(a.d[i]<7)a.d[i]=0;return o},
  seen:async(db,v)=>{const s=await db.doc('arch/'+ID(v)).get();if(!s.exists)throw Error('no such map');const D=s.data(),t=Date.parse(v),o={run:t-864e5,made:'seen'+t,rain:!!D.R,maps:{h:[24,36]}};for(const q of'TPRU'){const a=D[q]?await dec(D[q]):{w:2,h:2,d:new Uint8Array(4)};if(q==='R')for(let i=0;i<a.d.length;i++)if(a.d[i]<7)a.d[i]=0;o.maps[q]=[a,a]}return o},
  // typical pressure difference between two such maps at one time, 25 to 75 degrees north
  miss:(A,B,t)=>{const h=(t-O.start)/H36,la=[],lo=[];for(let a=27;a<75;a+=4)for(let b=-180;b<180;b+=5){la.push(a);lo.push(b)}const g=O.pts(la.map((a,i)=>[a,lo[i]])),x=O.longView(()=>O.get('o','P',h,g),A),y=O.longView(()=>O.get('o','P',h,g),B);let s=0,w=0;for(let i=0;i<g.n;i++){const c=Math.cos(la[i]*Math.PI/180);s+=c*(x[i]-y[i])**2;w+=c}return Math.sqrt(s/w)}};
/* ---- is the long range headed the right way? The last 24 hours that were measured against the 24 before, next to GFS and the Euro in the same weather. a: 'us' or 'world' ---- */
O.longQuick=a=>{const Q=O.sc?.quick?.[a];if(!Q)return null;const rows=[];let t=0;for(const[k,c,D]of[['T',1,[1,2,3,4,5]],['P',4,[1,3,5]]])for(const d of D){const R=Q[d*24];if(!Array.isArray(R)||!R.length||!R.every(r=>Array.isArray(r)&&r.length===7&&r.every(Number.isFinite)))continue;const L=Math.max(...Object.values(Q).flat().map(r=>r[0])),w=(x,y)=>R.filter(r=>r[0]>x&&r[0]<=y),avg=S=>[S.reduce((s,r)=>s+r[c],0)/S.length,S.reduce((s,r)=>s+(r[c+1]+r[c+2])/2,0)/S.length],A=w(L-24,L),B=w(L-48,L-24);if(A.length<2)continue;t=L;const n=avg(A),same=A.filter(r=>B.some(q=>q[0]===r[0]-24));let old=null,tr=null;if(same.length>=3){const b=avg(B.filter(r=>same.some(q=>q[0]===r[0]+24))),m=avg(same);old=b[0];const z=-(m[0]-m[1]-b[0]+b[1])/b[0]/.04;tr=z>1?1:z<-1?-1:0}rows.push({k,d,now:n[0],ref:n[1],old,t:tr})}return rows.length?{rows,t:t*36e5}:null};
/* ---- the scorecard as rows: average miss of each model for a region (0 US East, 1 US West, 2 rest of the north, 3 tropics, 4 south) ---- */
O.scoreTable=(v,r)=>{const S=O.sc;if(!S)return null;const N=[['euro','Euro'],['gfs','GFS'],['icon','ICON'],['core','OLF world'],['us','OLF US'],['opus','OLF']];return{lead:S.lead,since:S.since,checks:S.checks,rows:N.map(([k,n])=>{const T=S.m[k]?.[v];return T&&T.e[r]?.some(x=>x>0)?{k,n,e:T.e[r],b:T.b[r],c:T.n[r]}:null}).filter(Boolean)}};
}
