/* When the OLF models run: the next starts, when each run is usually in, and a notice while a new one is being worked out.
   Starts are fixed (New York time); how long a run takes comes from the runs before it. OFSCH.load(db) reads which runs are in, OFSCH.draw() writes the line in the header, the notices on the model buttons and the open list. */
{
const $=i=>document.getElementById(i),MIN=6e4,H36=36e5,LONG=[1,5,9,13,17,21];
// len: minutes from the start until the run is on the map, until enough runs have told
const M=[{k:'r',name:'OLF-Rapid',what:'Lower 48, 3 miles, next 24 hours',len:32,at:32},{k:'u',name:'US',what:'48 hours, 6 miles',len:39,at:12,long:1},{k:'t',name:'Two weeks',what:'World, 32 miles',len:69,at:12,long:1},{k:'w',name:'World',what:'Five days, 16 miles',len:81,at:12,long:1}];
const zone=new Intl.DateTimeFormat('en-US',{timeZone:'America/New_York',hour:'2-digit',hourCycle:'h23'}),hourNY=t=>+zone.format(t)%24,hour0=t=>Math.floor(t/H36)*H36;
// the last start before t, and the next one after it
const start=(m,t,dir)=>{for(let h=hour0(t)+(dir>0?0:0),n=0;n<30;n++,h+=dir*H36){if(m.long&&!LONG.includes(hourNY(h)))continue;const s=h+m.at*MIN;if(dir>0?s>t:s<=t)return s}return null};
const time=t=>new Date(t).toLocaleTimeString([],{hour:'numeric',minute:'2-digit'}),about=t=>time(Math.round(t/(5*MIN))*5*MIN),mid=a=>{a=a.filter(x=>x>8&&x<200).sort((x,y)=>x-y);return a.length?a[a.length>>1]:null};
let S={},ready=false;
const mins=x=>x&&x.done&&x.made?(Date.parse(x.done)-Date.parse(x.made))/MIN+3:NaN; // three minutes: starting up and the last file
async function load(db){const g=async p=>{const s=await db.doc(p).get();return s.exists?s.data():null},[w,u,t,R,U,...r]=await Promise.all(['core/meta','us/meta','core/long','core/runs','us/uruns','us/rmeta_w','us/rmeta_m','us/rmeta_e'].map(p=>g(p).catch(()=>null)));
  const T=x=>x?Date.parse(x.made)||0:0,last=L=>(Array.isArray(L?.runs)?L.runs:[]).slice(-8).map(mins),mix=(a,d,n)=>{const m=mid(a),k=Math.min(1,a.filter(x=>x>8).length/n);return m==null?d:d*(1-k)+m*k};
  S={w:{made:T(w),done:w?.done,len:mix([...last(R),mins(w)],81,3)},u:{made:T(u),done:u?.done,len:mix([...last(U),mins(u)],39,3)},t:{made:T(t),done:t?.done,len:mix([mins(t)],69,2)},r:{made:r.every(Boolean)?Math.min(...r.map(T)):0,done:r.map(x=>x?.done).filter(Boolean).sort().pop(),len:mix([Math.max(...r.map(x=>mins(x)||0))],32,2)}};ready=true;draw()}
function now(m,t=Date.now()){const s=start(m,t,-1),q=S[m.k]||{made:0,len:m.len},len=q.len||m.len,inn=q.made>=s-6*MIN,n=start(m,t,1),run=ready&&!inn&&t-s<3.2*H36;return{s,n,len,run,late:run&&t>s+(len+20)*MIN,eta:run?s+len*MIN:n+len*MIN,made:q.made,from:q.made?start(m,q.made+6*MIN,-1):0,done:q.done&&Date.parse(q.done)}}
const chip=(b,txt)=>{if(!b)return;let i=b.querySelector('small');if(!txt){i?.remove();return}if(!i){i=document.createElement('small');b.append(i)}i.textContent=txt};
function draw(){const N=Object.fromEntries(M.map(m=>[m.k,now(m)])),R=N.r,L=['u','t','w'].map(k=>N[k]),on=L.filter(x=>x.run),end=on.length?Math.max(...on.map(x=>x.eta)):0,ln=on.some(x=>x.late),soon=(late,t)=>late?'New run is taking longer than usual':'New run coming soon, about '+about(t);
  $('scht').textContent=on.length?(ln?'New OLF Long Range run is taking longer than usual':`New OLF Long Range run coming soon, about ${about(end)}`):R.run?soon(R.late,R.eta).replace('New run','New Rapid run'):`Next Rapid run about ${about(R.eta)}`;$('sch').classList.toggle('on',on.length>0||R.run);
  const src=$('src');chip(src.querySelector('[data-s="r"]'),R.run?soon(R.late,R.eta):'');chip(src.querySelector('[data-s="1"]'),on.length?soon(ln,end):'');
  if($('schd').open)list(N)}
function list(N){const row=(name,what,x)=>`<li${x.run?' class="on"':''}><h4>${name}</h4><p>${what}</p><dl><div><dt>On the map now</dt><dd>${x.made?time(x.from)+' run'+(x.done?`, in at ${time(x.done)}`:''):'not read yet'}</dd></div><div><dt>${x.run?'New run':'Next run'}</dt><dd>${x.run?`<b>${x.late?'Taking longer than usual':'Coming soon, about '+about(x.eta)}</b>, started ${time(x.s)}`:`starts ${time(x.n)}, usually in by <b>${about(x.eta)}</b>`}</dd></div></dl></li>`,B=Object.fromEntries(M.map(m=>[m.k,m]));
  const t0=hour0(Date.now())-24*H36,day=[];for(let h=t0;day.length<6&&h<t0+30*H36;h+=H36)if(LONG.includes(hourNY(h)))day.push(h+12*MIN);const k=h=>new Date(h).getHours()*60+new Date(h).getMinutes();day.sort((a,b)=>k(a)-k(b));const len=m=>Math.round(N[m].len/5)*5;
  $('schl').innerHTML=`<section><h3>OLF-Rapid</h3><p class="w">Every hour at ${new Date(start(B.r,Date.now(),1)).getMinutes()} minutes past. Usually on the map about ${len('r')} minutes later.</p><ul>${row('Rapid',B.r.what,N.r)}</ul></section><section><h3>OLF Long Range</h3><p class="w">Six times a day. The US part comes in first, the two weeks next and the world last.</p><table><thead><tr><th>Starts</th><th>US</th><th>Two weeks</th><th>World</th></tr></thead><tbody>${day.map(h=>`<tr><td>${time(h)}</td>${['u','t','w'].map(m=>`<td>${about(h+N[m].len*MIN)}</td>`).join('')}</tr>`).join('')}</tbody></table><ul>${['u','t','w'].map(m=>row(B[m].name,B[m].what,N[m])).join('')}</ul></section><p class="w">Times are in your time zone. They are typical, not promised: a run can take 10 to 15 minutes longer.</p>`}
$('sch').onclick=()=>{$('schd').showModal();draw()};$('schx').onclick=()=>$('schd').close();$('schd').onclick=e=>{if(e.target===$('schd'))$('schd').close()};
setInterval(()=>{if(!document.hidden)draw()},3e4);
window.OFSCH={load,draw,now,M,start};
}
