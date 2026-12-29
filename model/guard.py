"""After every run: is OLF getting better or worse, measured against GFS and the Euro on the same days, so that hard weather does not look like a bad model.
While it holds or improves, what it has learned is saved as the last good version. If the last 8 checked runs together are more than 6% worse than when that version was saved, the learned settings go back to it.
Also writes out/status.json, the small file that the core page reads. python3 guard.py [undo]: goes back to the last good version by hand."""
import json,os,sys,numpy as np
from causes import K
W=os.path.dirname(os.path.abspath(__file__))+'/';FADE=None;LEARNED=('why','learn');NEED,BAD=8,1.06
def ratio(old,new): # the checks this run has added: OLF's miss as a share of the average miss of GFS and the Euro
    import score
    f=score.FADE;add=lambda m,v,g,l:(lambda a,b:(b[0]-a[0]*f,b[1]-a[1]*f))(old.get(m,{}).get(v,{}).get(g,{}).get(l,[0,0,0]),new.get(m,{}).get(v,{}).get(g,{}).get(l,[0,0,0]));r=[]
    for v in'TP':
        for g in'012':
            for l in('24','48','72'):
                q=[add(m,v,g,l) for m in('core','gfs','euro')]
                if all(x[0]>.5 for x in q):r.append(np.log((q[0][1]/q[0][0])/((q[1][1]/q[1][0]+q[2][1]/q[2][0])/2)))
    return (float(np.exp(np.mean(r))),len(r)) if len(r)>=4 else None
less=lambda d:{k:v for k,v in d.items() if k!='alm'} if isinstance(d,dict) else d
def back(s,G,why):
    for k in LEARNED:
        if G['good'].get(k) is not None:a=(s.get(k) or {}).get('alm');s[k]={**G['good'][k],**({'alm':a} if a else {})} # the almanac of the seasons stays
    G['undone']=(G.get('undone',[])+[{'at':s['ta'],'to':G['good']['at'],'why':why}])[-20:];G['r']=[];print('GUARD went back to the version of',G['good']['at'],':',why)
def main(byhand=False):
    F=W+'out/state.json';s=json.load(open(F));o=json.load(open(W+'state.json'));G=s.get('guard') or o.get('guard') or {'r':[],'good':None,'undone':[]};keep=lambda q:{'at':s['ta'],'ratio':q,**{k:less(s.get(k)) for k in LEARNED}}
    if byhand:
        assert G.get('good'),'no good version saved yet';back(s,G,'asked for by hand')
    else:
        x=ratio((o.get('score') or {}).get('sum',{}),(s.get('score') or {}).get('sum',{}))
        if x:G['r']=(G['r']+[[s['ta'],round(x[0],3),x[1]]])[-60:]
        now=float(np.mean([a[1] for a in G['r'][-NEED:]])) if len(G['r'])>=NEED else None
        if not G.get('good'):G['good']=keep(now);print('GUARD first version saved')
        elif now is not None:
            q=G['good']['ratio']
            if q is None or now<=q*1.01:G['good']=keep(now if q is None else min(now,q*1.002));print('GUARD good version saved, misses are %.0f%% of the GFS and Euro average'%(100*now))
            elif now>q*BAD:back(s,G,'the last %d checks were %.0f%% worse than when it was saved'%(NEED,100*(now/q-1)))
            else:print('GUARD misses are %.0f%% of the GFS and Euro average, best was %.0f%%'%(100*now,100*q))
    s['guard']=G;json.dump(s,open(F,'w'),separators=(',',':'));status(s,G)
def status(s,G):
    import score
    m=json.load(open(W+'out/meta.json')) if os.path.exists(W+'out/meta.json') else {};w=s.get('why') or {};T=score.table(s['score']) if s.get('score') else {};ty=(s.get('score') or {}).get('type',{});a=lambda c:{l:[round(v[1]/v[0],2),round(v[0],1)] for l,v in c.items() if v[0]>=1}
    big=sorted(((abs(x),n,x) for n,x in zip(w.get('names',[]),w.get('x',[])) if abs(x)>.15),reverse=True)[:8];D={k[0]:k for k in K};words=lambda n,sg:D[n][7] if sg<0 else D[n][8]
    o={'made':m.get('made'),'an':s['ta'],'obs':m.get('obs'),'checks':T.get('checks',0),'since':T.get('since'),'reg':T.get('reg'),'lead':T.get('lead'),'m':{k:{v:{'e':q['e'],'n':q['n']} for v,q in x.items()} for k,x in T.get('m',{}).items()},
       'why':[{'at':x['at'],'gain':x['gain'],'why':[[words(n,g),round(p,3)] for n,g,p in x['why'] if n in D]} for x in (w.get('log') or [])[-12:]],'won':w.get('won',0),'lost':w.get('lost',0),'runs':w.get('n',0),
       'set':[[D[n][6],words(n,x),round(x,2)] for _,n,x in big if n in D],'type':{t:{m_:{v:a(c) for v,c in q.items()} for m_,q in x.items() if m_ in('core','us','gfs','euro','opus')} for t,x in ty.items()},
       'good':{'at':(G.get('good') or {}).get('at'),'ratio':(G.get('good') or {}).get('ratio')},'ratio':G.get('r',[])[-30:],'undone':G.get('undone',[])[-5:],'tc':(s.get('tc') or {}).get('err',{})}
    json.dump(o,open(W+'out/status.json','w'),separators=(',',':'))
if __name__=='__main__':main(sys.argv[1:2]==['undo'])
