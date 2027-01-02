// On GitHub the forecasts lie in the folder "data" as plain files. This stands in for the page's database and reads them from there.
{let I;const list=()=>I=I||fetch('data/index.json',{cache:'no-cache'}).then(r=>r.ok?r.json():{}).catch(()=>({}));setInterval(()=>I=null,24e4);
const get=async(c,i)=>{const L=(await list())[c]||[],none={exists:false,id:i,data:()=>undefined};if(!L.includes(i))return none;const r=await fetch('data/'+c+'/'+i+'.json',{cache:'no-cache'});if(!r.ok)return none;const d=await r.json();return{exists:true,id:i,data:()=>d}};
if(!window.claude?.use)window.claude={use:async()=>({doc:p=>({get:()=>get(...p.split('/'))}),collection:c=>({orderBy:()=>({limit:n=>({get:async()=>({docs:await Promise.all(((await list())[c]||[]).slice(-n).reverse().map(i=>get(c,i)))})})})})})}}
