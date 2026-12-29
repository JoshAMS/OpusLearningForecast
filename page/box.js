/* The storm box: 1.5-mile maps of the next six hours over the one area where thunderstorms are most likely, when there is one.
   O.freshBox(db) reads it. On the radar and rain maps its rain takes the place of Rapid's inside the box; the layer "Storms" shows what only the box can: echoes every quarter hour, turning storms, gusts and hail.
   Inside it, when storms turn strongly enough, lies the super storm box: half a mile, hours 2 to 4 (O.sup, records us/smeta and us/x_*). */
{
const O=window.OD,{clamp}=O,H36=36e5,LN=Math.log(2000)/255;O.box=null;O.sup=null;O.boxNote=null;O.supNote=null;
const dec=async u=>{const im=new Image();im.src=u;await im.decode();const c=document.createElement('canvas');c.width=im.naturalWidth;c.height=im.naturalHeight;const x=c.getContext('2d',{willReadFrequently:true});x.drawImage(im,0,0);const d=x.getImageData(0,0,c.width,c.height).data,o=new Uint8Array(c.width*c.height);for(let i=0;i<o.length;i++)o[i]=d[i*4];return{w:c.width,h:c.height,d:o}};
const lv=(p,X,Y)=>{const{w,h,d}=p;X=clamp(X*w-.5,0,w-1.001);Y=clamp(Y*h-.5,0,h-1.001);const i=X|0,j=Y|0,u=X-i,v=Y-j,o=j*w+i;return(d[o]*(1-u)+d[o+1]*u)*(1-v)+(d[o+w]*(1-u)+d[o+w+1]*u)*v};
const img=u=>typeof u==='string'&&/^data:image\/jpeg;base64,/.test(u);
const build=async D=>{const b=D?.box,t=Date.parse(D?.t0);if(!Array.isArray(b)||b.length!==4||b.some(x=>typeof x!=='number')||!(t>0)||!Array.isArray(D.t)||D.t.length>40||!img(D.A))throw Error('not a usable storm box');
  const B={t,made:Date.parse(D.made),b,la:+D.la,lo:+D.lo,mi:+D.mi||1.5,T:D.t.map(Number),H:(D.h||[]).map(Number),A:await dec(D.A),max:D.max||{},pick:D.pick||{},h0:(t-O.start)/H36};for(const k of'EURGI')B[k]=await Promise.all((D[k]||[]).filter(img).slice(0,40).map(dec));B.h1=B.h0+B.T[B.T.length-1];B.a=B.h0+(B.H.length?B.H[0]-1:0);return B};
O.setBox=async D=>{O.box=await build(D);O.rev=(O.rev||0)+1};O.setSup=async D=>{O.sup=await build(D);O.rev=(O.rev||0)+1};
O.supAt=h=>O.sup&&O.box&&!O.srcId&&h>=O.sup.a-.01&&h<=O.sup.h1+.01?O.sup:null;
const at=(B,la,lo)=>[(lo-B.b[0])/(B.b[2]-B.b[0]),(B.b[3]-la)/(B.b[3]-B.b[1])];
O.boxHas=(la,lo,h)=>{const B=O.box;if(!B||O.srcId||h<B.h0-.01||h>B.h1+.01)return 0;const[X,Y]=at(B,la,lo);return X<=0||X>=1||Y<=0||Y>=1?0:lv(B.A,X,Y)/255};
const live=h=>O.box&&!O.srcId&&h>O.box.h0+.01&&h<=O.box.h1+.51;
// rain: hour by hour, as Rapid has it
const get=O.get;O.get=(who,v,h,g)=>{const a=get(who,v,h,g),B=O.box;if(who!=='o'||v!=='R'||!live(h)||!B.R.length)return a;const y=clamp(h-B.h0-.5,0,B.R.length-1),k=Math.floor(y),m=Math.min(k+1,B.R.length-1),f=y-k,z=x=>x<5?0:.1*Math.exp(LN*x),e=clamp((B.h1+.5-h)/1,0,1);
  for(let i=0;i<g.n;i++){const[X,Y]=at(B,g.la[i],g.lo[i]);if(X<=0||X>=1||Y<=0||Y>=1)continue;const w=lv(B.A,X,Y)/255*e;if(w<.004)continue;const r=z(lv(B.R[k],X,Y))*(1-f)+(f?z(lv(B.R[m],X,Y))*f:0);a[i]=a[i]*(1-w)+r*w}return a};
// what the layer "Storms" shows: E echo (dBZ), U turning (m2/s2), G strongest gust (m/s), I hail (mm)
const SC={E:1/3.1,U:2,G:.25,I:.4};O.boxLayer=(v,h,g)=>{const o=new Float32Array(g.n);layer1(O.box,v,h,g,o);const S=O.supAt(h);if(S)layer1(S,v,h,g,o);return o};const layer1=(B,v,h,g,o)=>{if(!B||!B[v].length)return;let k=0;if(v==='E'){const q=h-B.h0;let d=9;B.T.forEach((t,i)=>{if(Math.abs(t-q)<d){d=Math.abs(t-q);k=i}});if(d>.6)return}else{k=B.H.indexOf(Math.max(B.H[0],Math.ceil(h-B.h0-.01)));if(k<0||k>=B[v].length)return}
  const P=B[v][Math.min(k,B[v].length-1)];for(let i=0;i<g.n;i++){const[X,Y]=at(B,g.la[i],g.lo[i]);if(X<=0||X>=1||Y<=0||Y>=1)continue;const w=lv(B.A,X,Y)/255;if(w<.1)continue;const q=Math.min(1,w*1.5);o[i]=o[i]*(1-q)+lv(P,X,Y)*SC[v]*q}};
let seen='';O.freshBox=async db=>{const d=await db.doc('us/bmeta').get();if(!d.exists)return false;const m=d.data(),k=m.made+'|'+m.go;O.boxNote=m;if(k===seen)return false;const T=Date.parse(m.t0);if(!m.go||!/^[ab]$/.test(m.slot)||!(m.parts>0&&m.parts<20)||Date.now()-T>6.5*H36){seen=k;const was=!!O.box;O.box=null;if(was)O.rev=(O.rev||0)+1;return true}
  const P=await Promise.all(Array.from({length:m.parts},(_,i)=>db.doc(`us/b_${m.slot}${i}`).get()));if(P.some(p=>!p.exists||p.data().made!==m.made))return false;await O.setBox(JSON.parse(P.map(p=>p.data().s).join('')));seen=k;return true};
let seenS='';const freshSup=async db=>{const d=await db.doc('us/smeta').get();if(!d.exists)return false;const m=d.data(),k=m.made+'|'+m.go;O.supNote=m;const T=Date.parse(m.t0),old=Date.now()-T>4.2*H36,drop=()=>{const was=!!O.sup;O.sup=null;if(was)O.rev=(O.rev||0)+1;return was};if(k===seenS)return old?drop():false;if(!m.go||!/^[ab]$/.test(m.slot)||!(m.parts>0&&m.parts<20)||old){seenS=k;return drop()}
  const P=await Promise.all(Array.from({length:m.parts},(_,i)=>db.doc(`us/x_${m.slot}${i}`).get()));if(P.some(p=>!p.exists||p.data().made!==m.made))return false;await O.setSup(JSON.parse(P.map(p=>p.data().s).join('')));seenS=k;return true};
const boxOnly=O.freshBox;O.freshBox=async db=>{const a=await boxOnly(db);let b=false;try{b=await freshSup(db)}catch(e){console.warn('super storm box not read',e)}return a||b};
}
