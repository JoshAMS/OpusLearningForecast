/* Fronts, found in OLF's own maps. A front is where the air near 5,000 feet changes quickly from cold to warm; at the ground it lies on the warm side of that zone, in a trough of low pressure.
   The wind across it says which air is winning: cold (blue, triangles), warm (red, half circles) or neither (both, stationary).
   window.OFFR = {at(h) -> lines [{t:'c'|'w'|'s',p:[[lat,lon]..]}], warm side on the left of each line; draw(cx,p,L,opt)} */
{
const O=window.OD,Mp=window.ODMAP,F=window.OFFR={},{clamp,wrap,dist}=O,RAD=Math.PI/180;
const mk=(a,b,w,e)=>{const la=[],lo=[],ny=a-b+1,nx=e-w+1;for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){la.push(a-j);lo.push(w+i)}return{n:la.length,nx,ny,px:1,la:Float32Array.from(la),lo:Float32Array.from(lo),top:a,west:w}};
const GR=new Map(),grid=(...k)=>{const q=k.join();if(!GR.has(q)){GR.set(q,mk(...k));if(GR.size>8)GR.delete(GR.keys().next().value)}return GR.get(q)};
const C=F.C={s1:140,s2:110,on:1.4,low:.75,peak:1.8,len:450,vn:1.6,far:260,z:.12,zt:.12};
// smoothing over the same distance in every direction, in km
const smooth=(a,g,km)=>{const{nx,ny}=g,b=new Float32Array(a.length),o=new Float32Array(a.length),K=s=>{const r=Math.max(1,Math.ceil(s*2.4)),k=[];let t=0;for(let i=-r;i<=r;i++){const w=Math.exp(-.5*(i/s)**2);k.push(w);t+=w}return{r,k:k.map(w=>w/t)}};
  for(let j=0;j<ny;j++){const{r,k}=K(km/(111.2*Math.cos(g.la[j*nx]*RAD)));for(let i=0;i<nx;i++){let s=0;for(let q=-r;q<=r;q++)s+=a[j*nx+clamp(i+q,0,nx-1)]*k[q+r];b[j*nx+i]=s}}
  const{r,k}=K(km/111.2);for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){let s=0;for(let q=-r;q<=r;q++)s+=b[clamp(j+q,0,ny-1)*nx+i]*k[q+r];o[j*nx+i]=s}return o};
// change per 100 km toward east and north
const grad=(a,g)=>{const{nx,ny}=g,x=new Float32Array(a.length),y=new Float32Array(a.length);for(let j=0;j<ny;j++){const c=1.112*Math.cos(g.la[j*nx]*RAD),u=j?j-1:0,d=j<ny-1?j+1:j;for(let i=0;i<nx;i++){const l=i?i-1:0,r=i<nx-1?i+1:i;x[j*nx+i]=(a[j*nx+r]-a[j*nx+l])/((r-l)*c);y[j*nx+i]=(a[u*nx+i]-a[d*nx+i])/((d-u)*1.112)}}return[x,y]};
const val=(a,g,la,lo)=>{const y=clamp(g.top-la,0,g.ny-1.001),x=clamp(lo-g.west,0,g.nx-1.001),j=Math.floor(y),i=Math.floor(x),f=y-j,e=x-i,o=j*g.nx+i;return(a[o]*(1-e)+a[o+1]*e)*(1-f)+(a[o+g.nx]*(1-e)+a[o+g.nx+1]*e)*f};
const step=(la,lo,dx,dy)=>[la+dy/111.2,lo+dx/(111.2*Math.cos(la*RAD))]; // dx, dy in km
// the deeper the trough, the less contrast is asked for
const need=(z,on)=>on-(on-C.low)*clamp((z-.25)/.65,0,1);
const smo=a=>a.map((x,i)=>(a[Math.max(0,i-1)]+x*2+a[Math.min(a.length-1,i+1)])/4);
const run=(L,k,cl)=>{let a=L;for(let t=0;t<k;t++){const b=a.map(q=>q.slice());for(let i=1;i<a.length-1;i++)for(let d=0;d<cl;d++)b[i][d]=(a[i-1][d]+2*a[i][d]+a[i+1][d])/4;a=b}return a};
const wr=g=>{const o=Float32Array.from(g.lo,wrap);return{n:g.n,la:g.la,lo:o}};
function half(g,h){const W=g.w||(g.w=wr(g));
  const T=smooth(O.get('o','U',h,W),g,C.s1),P=smooth(O.get('o','P',h,W),g,120),el=O.static(W).e,[tx,ty]=grad(T,g),n=g.n,M=new Float32Array(n);for(let i=0;i<n;i++)M[i]=Math.hypot(tx[i],ty[i]);
  const S=smooth(M,g,C.s2),[mx,my]=grad(S,g),D=new Float32Array(n),[px,py]=grad(P,g),[pxx]=grad(px,g),[,pyy]=grad(py,g),Z=new Float32Array(n),HI=smooth(Float32Array.from(el),g,90);
  for(let i=0;i<n;i++){D[i]=(mx[i]*tx[i]+my[i]*ty[i])/(M[i]+1e-3);Z[i]=pxx[i]+pyy[i]} // D: does the contrast still grow toward the warm side? Z: trough (+) or ridge (-)
  const out=[];
  for(const l0 of Mp.contour(D,g,0)){
    // only stretches with a real contrast that is a maximum, not a minimum
    const pts=l0.map(q=>{const la=g.top-q[1],lo=q[0]+g.west,m=val(S,g,la,lo),a=val(tx,g,la,lo),b=val(ty,g,la,lo),r=Math.hypot(a,b)||1,A=step(la,lo,a/r*120,b/r*120),B=step(la,lo,-a/r*120,-b/r*120);return{la,lo,m,nx:a/r,ny:b/r,ok:m>C.low&&val(HI,g,la,lo)<2.1&&Math.abs(la)>21&&Math.abs(la)<77&&val(S,g,A[0],A[1])<m&&val(S,g,B[0],B[1])<m}});
    let c=[],gap=0;const flush=()=>{while(c.length&&!c[c.length-1].ok)c.pop();if(c.length>3)out.push(c);c=[];gap=0};
    for(const q of pts){if(q.ok){c.push(q);gap=0}else if(c.length&&gap<2){c.push(q);gap++}else flush()}flush()}
  const R=[];
  for(const l of out){
    // to its place at the ground: toward the warm side, where the trough is deepest
    for(const q of l){let b=-1e9,s0=60;for(let s=0;s<=C.far;s+=20){const[a,o]=step(q.la,q.lo,q.nx*s,q.ny*s),z=val(Z,g,a,o)-.0016*Math.abs(s-110)/10;if(z>b){b=z;s0=s}}q.s=s0}
    let s=l.map(q=>[q.s]);s=run(s,14,1);let L0=l.map((q,i)=>{const[a,o]=step(q.la,q.lo,q.nx*s[i][0],q.ny*s[i][0]);return[a,o]});L0=run(L0,5,2);
    // only where there is a trough: a front does not run through a high
    const z0=smo(L0.map(q=>val(Z,g,q[0],q[1]))),zq=z0.map((z,i)=>l[i].m>need(z,C.on)?z:-1);let i0=0;while(i0<L0.length){while(i0<L0.length&&zq[i0]<C.zt)i0++;let i1=i0,last=i0;while(i1<L0.length&&i1-last<3){if(zq[i1]>=C.zt)last=i1;i1++}const L=L0.slice(i0,last+1),lq=l.slice(i0,last+1);i0=i1+1;if(L.length>5)piece(L,lq)}
  }
  function piece(L,lq){let len=0;const cum=[0];for(let i=1;i<L.length;i++){len+=dist(L[i-1][0],L[i-1][1],L[i][0],L[i][1]);cum.push(len)}const pk=Math.max(...lq.map((q,i)=>q.m/need(val(Z,g,L[i][0],L[i][1]),C.peak))),zz=L.reduce((a,q)=>a+val(Z,g,q[0],q[1]),0)/L.length;if(len<C.len||pk<1||zz<C.z)return;
    // wind across, near the ground: a little weaker than the pressure pattern alone would give and turned toward low pressure
    let v=L.map((q,i)=>{const la=q[0],f=1.458e-4*Math.sin(la*RAD),k=1e-3/(1.2*f),a=val(px,g,la,q[1]),b=val(py,g,la,q[1]),ug=-b*k,vg=a*k,t=(la>0?1:-1)*20*RAD,u=.75*(ug*Math.cos(t)-vg*Math.sin(t)),w=.75*(ug*Math.sin(t)+vg*Math.cos(t));return[u*lq[i].nx+w*lq[i].ny]});v=run(v,24,1);
    let ty_=v.map(x=>x[0]>C.vn?'c':x[0]<-C.vn*.6?'w':'s');
    // no short pieces: each takes the kind of its longer neighbour
    for(let it=0;it<12;it++){const G=[];for(let i=0;i<ty_.length;i++){if(!G.length||G[G.length-1].t!==ty_[i])G.push({t:ty_[i],a:i,b:i});else G[G.length-1].b=i}if(G.length<2)break;const W=G.map(x=>cum[x.b]-cum[x.a]);let k=0;for(let i=1;i<G.length;i++)if(W[i]<W[k])k=i;if(W[k]>330)break;const nb=k===0?1:k===G.length-1?k-1:W[k-1]>W[k+1]?k-1:k+1;for(let i=G[k].a;i<=G[k].b;i++)ty_[i]=G[nb].t}
    // warm side on the left
    let side=0;for(let i=1;i<L.length;i++){const ex=(L[i][1]-L[i-1][1])*Math.cos(L[i][0]*RAD),ey=L[i][0]-L[i-1][0];side+=ex*lq[i].ny-ey*lq[i].nx}
    if(side<0){L.reverse();ty_.reverse()}
    let i=0;while(i<L.length-1){let j=i;while(j<L.length-1&&ty_[j+1]===ty_[i])j++;const e=Math.min(L.length-1,j+1);R.push({t:ty_[i],p:L.slice(i,e+1),m:pk,z:zz});i=e}
  }return R}
// box: [west, east, south, north] of what is seen; worked out a little wider, in steps of 20 degrees, so that moving the map a little changes nothing
let kept=new Map();F.clear=()=>kept.clear();F.at=(h,box)=>{const w=Math.floor((box[0]-15)/20)*20,e=Math.min(w+400,Math.ceil((box[1]+15)/20)*20),k=(O.srcId||'')+'|'+(O.rev||0)+'|'+h+'|'+[w,e,box[3]>18,box[2]<-18];if(kept.has(k))return kept.get(k);const r=[];if(box[3]>18)r.push(...half(grid(80,18,w,e),h));if(box[2]<-18)r.push(...half(grid(-18,-78,w,e),h));kept.set(k,r);if(kept.size>30)kept.delete(kept.keys().next().value);return r};
F.draw=(cx,p,L,{dk,w,h})=>{const col={c:dk?'#5aa2ff':'#0b55d9',w:dk?'#ff6b5e':'#d61f14'},edge=dk?'#000000b0':'#ffffffd8';cx.lineJoin=cx.lineCap='round';
  for(const f of L){let q=f.p.map(a=>[p.x(a[1]),p.y(a[0])]);if(!q.some(a=>a[0]>-60&&a[0]<w+60&&a[1]>-60&&a[1]<h+60))continue;
    // even steps along the line
    const S=[q[0]];let left=4;for(let i=1;i<q.length;i++){let[a,b]=[q[i-1],q[i]],d=Math.hypot(b[0]-a[0],b[1]-a[1]);if(d>w)break;while(d>=left){const t=left/d;a=[a[0]+(b[0]-a[0])*t,a[1]+(b[1]-a[1])*t];S.push(a);d-=left;left=4}left-=d}if(S.length<6)continue;
    const line=(i,j,c,wd)=>{cx.beginPath();cx.moveTo(...S[i]);for(let k=i+1;k<=j;k++)cx.lineTo(...S[k]);cx.strokeStyle=c;cx.lineWidth=wd;cx.stroke()};line(0,S.length-1,edge,6.5);
    const gap=9,n=Math.max(1,Math.floor((S.length-1)/gap)),off=(S.length-1-(n-1)*gap)/2,kind=k=>f.t==='s'?(k%2?'w':'c'):f.t;
    if(f.t!=='s')line(0,S.length-1,col[f.t],3.2);else for(let k=0;k<n;k++)line(k?Math.round(off+(k-.5)*gap):0,k<n-1?Math.round(off+(k+.5)*gap):S.length-1,col[kind(k)],3.2);
    for(let k=0;k<n;k++){const i=clamp(Math.round(off+k*gap),1,S.length-2),a=S[Math.max(0,i-2)],b=S[Math.min(S.length-1,i+2)],d=Math.hypot(b[0]-a[0],b[1]-a[1])||1,ux=(b[0]-a[0])/d,uy=(b[1]-a[1])/d,t=kind(k),sg=t==='c'?1:-1,vx=uy*sg,vy=-ux*sg,[x,y]=S[i];cx.beginPath();if(t==='c'){cx.moveTo(x-ux*7,y-uy*7);cx.lineTo(x+vx*11,y+vy*11);cx.lineTo(x+ux*7,y+uy*7);cx.closePath()}else{const an=Math.atan2(vy,vx);cx.arc(x,y,6.5,an-Math.PI/2,an+Math.PI/2);cx.closePath()}cx.fillStyle=col[t];cx.strokeStyle=edge;cx.lineWidth=1.2;cx.stroke();cx.fill()}}};
}
