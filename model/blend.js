// Works out the full Opus forecast (own physics, GFS, Euro, ICON, HRRR and live reports together) with the pages' own code, so that each run can be kept.
// node blend.js: reads blend/in.json and blend/pics.bin, writes blend/out.bin and blend/out.json
const fs=require('fs'),W=__dirname+'/',J=JSON.parse(fs.readFileSync(W+'blend/in.json','utf8')),B=fs.readFileSync(W+'blend/pics.bin');
const wn=globalThis.window=globalThis;window.Blob=class{constructor(p){this.p=p[0]}};
window.createImageBitmap=async b=>{const i=b.p[0]|b.p[1]<<8|b.p[2]<<16;return{i,d:J.pics[i],close(){}}};window.Image=class{};
window.document={createElement:()=>{const c={width:0,height:0,im:null};c.getContext=()=>({drawImage:im=>{c.im=im},getImageData:(x,y,w,h)=>{const[o,a,b]=c.im.d;if(a!==w||b!==h)throw Error('picture '+c.im.i+' has the wrong size');const d=new Uint8ClampedArray(w*h*4);for(let i=0;i<w*h;i++)d[i*4]=B[o+i];return{data:d}}});return c},getElementById:()=>null};
const load=t=>(0,eval)(t);
(async()=>{
  for(const k in J.win)window[k]=J.win[k];for(const f of['nbm.js','obs.js','plan.js','core.js','live.js'])load(J.js[f]);const O=window.OD;O.solo=true;// older runs are kept as OLF's own forecast, without the other models
  O.coreNew=Promise.resolve(J.core);window.OD_CORE=null;await O.load(()=>{});O.setPlan(O.firstPlan());if(J.hrrr)try{await O.setHrrr(J.hrrr)}catch(e){console.log('NOTE HRRR',e.message)}else O.hrrr=null;
  if(J.score&&O.setScore)try{O.setScore(J.score)}catch(e){console.log('NOTE scorecard',e.message)}
  if(J.us&&O.setUs)try{await O.setUs(J.us);console.log('Opus US',J.us.an)}catch(e){console.log('NOTE Opus US',e.message)}
  if(J.obs)try{O.setObs(J.obs)}catch(e){console.log('NOTE live reports',e.message)}
  const G=(w,h)=>{const g={n:w*h,res:180/h/* coarse grids stand for the average ground; the pages add the true height when they show the run */,la:new Float32Array(w*h),lo:new Float32Array(w*h)};for(let j=0;j<h;j++)for(let i=0;i<w;i++){g.la[j*w+i]=90-(j+.5)*180/h;g.lo[j*w+i]=-180+(i+.5)*360/w}return g},A=G(720,360),C=G(360,180),D=G(240,120),out=[],put=a=>out.push(Buffer.from(Float32Array.from(a).buffer)),sys=[];
  for(let k=2;k<=20;k++){const h=k*6;put(O.get('o','T',h,A));put(O.get('o','U',h,C));put(O.get('o','P',h,C));const r=new Float32Array(C.n);for(let q=0;q<6;q++){const a=O.get('o','R',h-5.5+q,C);for(let i=0;i<r.length;i++)r[i]+=a[i]/6}put(r);put(O.wetness(h,D,new Float32Array(D.n),'o'));
    sys.push(O.systems('o',h).map(s=>[s.type,+s.lat.toFixed(1),+s.lon.toFixed(1),s.pc==null?null:Math.round(s.pc),+s.prom.toFixed(1),String(s.id)]))}
  fs.writeFileSync(W+'blend/out.bin',Buffer.concat(out));fs.writeFileSync(W+'blend/out.json',JSON.stringify({start:O.start,sys,live:O.live?O.live.t:null,own:[24,48,72,96].map(h=>+O.coreW('T',h).toFixed(3))}));console.log('OK',new Date(O.start).toISOString(),'live',!!O.live,'hrrr',!!O.hrrr)
})().catch(e=>{console.error(e);process.exit(1)});
