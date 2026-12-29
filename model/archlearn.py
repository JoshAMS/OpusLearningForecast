"""What the two-week runs learn from the full runs of the last month (branch "archive" on GitHub).
learn(): once for every map that OLF made from observations at 12 UTC, every run of the days before that had forecast this hour is held against it, 1 to 14 days ahead: pressure, temperature, warmth a mile up, and the storms
  (how many lows, how deep). Kept for good in learned.json on the same branch: one row for each comparison, and maps of the mean miss, in two halves of separate weather, so that chance can be told from habit.
drift(): the correction for the maps of the next two-week run. A miss counts only as far as both halves show it in the same places. With few days, or a different picture in each half, it is zero.
OLF's forecasts are never compared with another model here, only with its own maps made from observations."""
import json,os,base64,datetime as dt,numpy as np,github
from github import git,G,W,AR
from scipy.ndimage import gaussian_filter,minimum_filter,map_coordinates
SC={'P':(935,1065),'T':(-60,48),'U':(-50,38)};GR=[(1,2),(3,4),(5,7),(8,10),(11,14)];MIN=5;CAP={'P':6,'T':5,'U':4};REF='refs/remotes/origin/'+AR;NEW=lambda:{'v':1,'done':[],'rows':[],'bias':{}}
enc=lambda a:base64.b64encode(a.astype(np.float16).tobytes()).decode();dec=lambda s:np.frombuffer(base64.b64decode(s),np.float16).reshape(36,72).astype(float)
grp=lambda n:next(i for i,(a,b) in enumerate(GR) if a<=n<=b)
def fetch(): # names only; files come when they are read
    github.start()
    git('fetch','-q','--depth','1','--filter=blob:none','origin','+refs/heads/%s:%s'%(AR,REF),t=120);return git('ls-tree','-r','--name-only',REF).split('\n')
read=lambda n:json.loads(git('cat-file','blob',REF+':'+n))
def old(names):
    try:return read('learned.json') if 'learned.json' in names else NEW()
    except Exception as e:print('NOTE learned.json not read:',repr(e)[:120]);return None
def pic(u,v): # map -> cells of one degree
    import cv2
    a=cv2.imdecode(np.frombuffer(base64.b64decode(u.split(',',1)[1]),np.uint8),0).astype(float);a=a.reshape(180,a.shape[0]//180,360,a.shape[1]//360).mean((1,3));lo,hi=SC[v];return lo+a/255*(hi-lo)
five=lambda a:a.reshape(36,5,72,5).mean((1,3))
def fine(b): # 5 degrees -> one degree, without edges
    b=np.concatenate([b[:,-2:],b,b[:,:2]],1);y,x=np.mgrid[0:180,0:360];return map_coordinates(b,[np.clip((y+.5)/5-.5,0,35),(x+.5)/5-.5+2],order=1,mode='nearest')
LA=89.5-np.arange(180);CW=np.cos(np.radians(LA))[:,None]*np.ones(360)
def lows(p): # storms between 25 and 70 degrees, north and south: how many, how deep
    q=gaussian_filter(p,1,mode=('nearest','wrap'));r=gaussian_filter(p,8,mode=('nearest','wrap'));m=(q==minimum_filter(q,(9,13),mode=('nearest','wrap')))&(q<1000)&(r-q>5);o=[]
    for k in((LA>25)&(LA<70),(LA<-25)&(LA>-70)):x=m&k[:,None];o+=[int(x.sum()),round(float(q[x].mean()),1) if x.any() else 0]
    return o
def rms(d,k):w=CW[k];return round(float(np.sqrt((d[k]**2*w).sum()/w.sum())),2)
def alike(a,b,k): # how alike two pressure maps are, 1 = the same pattern
    a,b=a[k],b[k];a=a-a.mean(1,keepdims=True);b=b-b.mean(1,keepdims=True);w=CW[k];return round(float((a*b*w).sum()/np.sqrt((a*a*w).sum()*(b*b*w).sum())),2)
def learn(most=2):
    N=fetch();S=old(N);T=lambda f:dt.datetime.strptime(f,'%Y%m%d_%H')
    if S is None:return None
    w=sorted(n.split('/')[1] for n in N if n.endswith('/world.json'));W_={};run={}
    for f in w: # a run is made 1 to 5 hours after its hour
        t=T(f);r=t.replace(hour=t.hour//6*6);run[f]=r
    todo=[f for f in w if run[f].hour==12 and run[f].strftime('%Y%m%d') not in S['done']][:most];k=0
    for f in todo:
        D=read('full/%s/world.json'%f);V=dt.datetime.strptime(D['run'],'%Y-%m-%dT%H:%M:%SZ')
        if V.hour!=12 or V.strftime('%Y%m%d') in S['done']:continue
        A={v:pic(D[v][2],v) for v in SC};d=V.strftime('%Y%m%d');la=lows(A['P']);NH=(LA>20)&(LA<75);half='AB'[(V-dt.datetime(2026,1,1)).days//3%2]
        for n in range(1,15):
            R=V-dt.timedelta(days=n);need='/world.json' if n<=4 else '/twoweeks_maps.json';c=[x for x in sorted(m.split('/')[1] for m in N if m.endswith(need)) if R<=T(x)<R+dt.timedelta(hours=6)]
            for x in c[:1]:
                try:
                    if n<=4:Q=read('full/%s/world.json'%x);assert Q['run']==R.strftime('%Y-%m-%dT%H:%M:%SZ');F={v:pic(Q[v][2+4*n],v) for v in SC};F0=pic(Q['P'][2],'P');fix={}
                    else:
                        Q=read('full/%s/twoweeks_maps.json'%x)
                        if 'run' in Q:assert Q['run']==R.strftime('%Y-%m-%dT%H:%M:%SZ')
                        i=Q['h'].index(24*n);F={v:pic(Q[v][i],v) for v in SC};fix=Q.get('fix') or {};F0=None
                        if 'full/%s/world.json'%x in N:F0=pic(read('full/%s/world.json'%x)['P'][2],'P')
                except Exception as e:print('NOTE %s, %d days ahead, not compared: %s'%(x,n,repr(e)[:90]));continue
                E={v:F[v]-A[v] for v in SC};g=str(grp(n));row=[d,n]+[rms(E[v],NH) for v in SC]+[alike(F['P'],A['P'],NH),rms(F0-A['P'],NH) if F0 is not None else 0]+lows(F['P'])+la;S['rows'].append(row);k+=1
                for v in SC:
                    e=five(E[v])-(blend({q:dec(z) for q,z in fix[v].items()},n) if v in fix else 0);b=S['bias'].setdefault(v,{}).setdefault(g,{}).setdefault(half,[0,enc(e*0),[]]);m=b[0]+1;b[1]=enc(dec(b[1])+(e-dec(b[1]))/min(m,60));b[0]=m;b[2]=(b[2]+([d] if d not in b[2] else []))[-90:]
        S['done']=(S['done']+[d])[-400:]
    if k:season(S,T(todo[-1]))
    S['rows']=S['rows'][-6000:];C=fixes(S);print('OK archive: %d comparisons, %d days in all | corrections in use: %s'%(k,len(S['done']),', '.join('%s days %d to %d (%.2f)'%(v,*GR[int(g)],float(np.sqrt((z**2).mean()))) for v in C for g,z in C[v].items() if np.abs(z).max()>.05) or 'none yet'));return S
def both(h):n=[h[x][0] for x in 'AB' if x in h];return sum(dec(h[x][1])*h[x][0] for x in 'AB' if x in h)/max(sum(n),1),sum(len(h[x][2]) for x in 'AB' if x in h)
def season(S,t): # the almanac: what the weeks up to now showed, for the same weeks of next year
    try:
        import almanac;a=almanac.A(S.get('alm'));D={};st={}
        for v,q in S['bias'].items():
            for g,h in q.items():
                m,n=both(h)
                if n>=8:D[v+g]=m;st[v+g]=.05
        if D:a.put(t,D,st);S['alm']=a.dump()
    except Exception as e:print('NOTE almanac not written:',repr(e)[:160])
def fixes(S,now=None): # what to add to a forecast, by variable and group of days
    try:import almanac;L=almanac.A(S.get('alm')).old(now or dt.datetime.now(dt.timezone.utc)) or {}
    except Exception as e:L={};print('NOTE almanac not read:',repr(e)[:160])
    O={};w=np.cos(np.radians(87.5-5*np.arange(36)))[:,None]*np.ones(72)
    for v,q in S['bias'].items():
        for g,h in q.items():
            if v+g in L: # the same weeks of last year are another year's weather: a habit that shows in both is real
                m,n=both(h)
                if n>=3:
                    a,b=(gaussian_filter(x,1,mode=('nearest','wrap')) for x in(m,L[v+g]));c=(a*b*w).sum()/max(np.sqrt((a*a*w).sum()*(b*b*w).sum()),1e-9)
                    if c>.2:O.setdefault(v,{})[g]=np.clip(-(a+b)/2*(2*c/(1+c)),-CAP[v],CAP[v]);continue
            if 'A' not in h or 'B' not in h or min(len(h['A'][2]),len(h['B'][2]))<MIN:continue
            a,b=(gaussian_filter(dec(h[x][1]),1,mode=('nearest','wrap')) for x in 'AB');c=(a*b*w).sum()/max(np.sqrt((a*a*w).sum()*(b*b*w).sum()),1e-9)
            if c>.2:O.setdefault(v,{})[g]=np.clip(-(a+b)/2*(2*c/(1+c)),-CAP[v],CAP[v])
    return O
def blend(q,n): # between the groups of days, without jumps
    x=[(GR[int(g)][0]+GR[int(g)][1])/2 for g in sorted(q)];y=[q[g] for g in sorted(q)]
    if n<=x[0]:return y[0]*(1 if n>=GR[int(sorted(q)[0])][0] else 0)
    for i in range(len(x)-1):
        if n<=x[i+1]:t=(n-x[i])/(x[i+1]-x[i]);return y[i]*(1-t)+y[i+1]*t
    return y[-1]
def drift(): # for long.py: -> (function of variable and days ahead -> map to add, record of it) or None
    try:
        N=fetch();S=old(N);C=fixes(S) if S else {}
        if not C:print('archive: nothing to correct yet, %d days compared'%len((S or NEW())['done']));return None
        print('archive: corrections for',{v:sorted(q) for v,q in C.items()});K={v:{g:enc(z) for g,z in q.items()} for v,q in C.items()};D={v:{g:dec(z) for g,z in q.items()} for v,q in K.items()};return (lambda v,n:fine(blend(D[v],n)) if v in D else 0.),K
    except Exception as e:print('NOTE archive not read:',repr(e)[:200]);return None
def text(S): # for the readme of the branch
    if not S or not S['rows']:return []
    t=['','## How the long runs did','','Compared with the maps OLF made from observations, northern half of the world. "No change" is the miss of a forecast that says the weather stays as it is.','','| Days ahead | Checks | Pressure miss (mb) | No change (mb) | Pattern alike | Temperature miss (F) | Lows forecast / real | Their depth forecast / real |','|---|---|---|---|---|---|---|---|']
    for n in range(1,15):
        r=np.array([x[2:] for x in S['rows'] if x[1]==n],float)
        if len(r):m=r.mean(0);z=r[r[:,4]>0,4];t.append('| %d | %d | %.1f | %s | %.2f | %.1f | %.0f / %.0f | %.0f / %.0f |'%(n,len(r),m[0],'%.1f'%z.mean() if len(z) else '',m[3],m[1]*1.8,m[5],m[9],m[6],m[10]))
    return t
if __name__=='__main__':
    S=learn(int(os.environ.get('MOST',2)))
    if S:json.dump(S,open(W+'out/learned.json','w'));print('\n'.join(text(S)),len(json.dumps(S))//1024,'KB')
