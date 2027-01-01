"""Two weeks out. Three parts, each its own process because each uses another grid:
OCRES=170 long.py main  -> goes on from day 7 of the 16-mile world run (handover.py) with 32-mile cells to day 15; from its own 32-mile five days if the world run does not come
OCRES=85  long.py ens   -> a group of forecasts on 90-mile cells from slightly different starts and with slightly different physics
long.py pack            -> out/long*.json: for every day the likely range of high and low, the chance of rain or snow, and maps of the main run
step.py leaves the starts in long_in/ (start.npz, day5.npz, near.npz)."""
import sys,os,glob,json,base64,time,subprocess,datetime as dt,numpy as np
W=os.path.dirname(os.path.abspath(__file__))+'/'
if sys.argv[1:2] and sys.argv[1] in('main','member'): # the settings learned from the search for causes
    try:import why;os.environ.update(why.settings(json.load(open(W+'out/state.json')),int(os.environ['OCRES'])))
    except Exception as e:print('NOTE',repr(e)[:150])
D=W+'long_in/';NM=int(os.environ.get('MEMBERS',20));END=360
def one(a):a=a.reshape(180,2,360,2);return a.mean((1,3)).astype(np.float32) # half degree -> one degree
def shown(oc,zm,s,add=0.):return one(oc.tohalf(s['t2']-273.15+add)+(zm-oc.ZH)*.0062) # as the pages show it: at the true height of the ground
def go(oc,st,tcl,h0,h1,tag,env={},add=lambda h:0.,eh=0.): # runs in pieces of two days, so that the maps never fill the disk. h0,h1: hours since the pages' first hour
    zm=oc.tohalf(oc.S['zs'])/oc.G;T,R,P,H,U=[],[],[],[],[];acc=np.zeros((180,360),np.float32);h=h0
    while h<h1:
        n=min(48,h1-h);oc.run(st,tcl,(eh+h)%8766,n,tag,3,env=env)
        for k in range(3,n+1,3):
            f=W+'%s_%03d.bin'%(tag,k);s=oc.load(f);os.remove(f);x=float(np.abs(s['u']).max())
            if not(np.isfinite(s['T']).all() and x<190):raise RuntimeError('broke off at hour %d, wind %.0f'%(h+k,x))
            T.append(shown(oc,zm,s,add(h+k)));R.append(acc+one(oc.tohalf(s['rain'])));P.append(one(oc.tohalf(oc.slp(s))));H.append(h+k);U.append(one(oc.tohalf(oc.onp(s['T'],s['lnps'],850,True)-273.15)))
        acc=R[-1];h+=n;st=s
    for f in glob.glob(W+'*_%s.bin'%tag):os.remove(f)
    return {'h':np.array(H),'T':np.array(T),'R':np.array(R),'P':np.array(P),'U':np.array(U)}
def start(oc,fn):
    z=np.load(D+fn);st={k:z[k].astype(float) for k in('u','v','T','q','lnps','ts','t2')};n=st['T'].shape[1]
    for r,g in oc.GRIDS.items():
        if g[1]==n and r not in oc.ZOLD:oc.ZOLD[r]=oc.statics(g[4])['S_zs']
    return z,st
def main():
    import oc,learn
    z,st=start(oc,'day5.npz');m=learn.Memory(json.load(open(W+'out/state.json'))['learn']);b0=float(z['b0']);add=lambda h:m.at('t',120,int(b0+h)%24)
    H0=dt.datetime(1970,1,1);d=H0+dt.timedelta(hours=b0);eh=(d-d.replace(month=1,day=1,hour=0)).total_seconds()/3600
    s0=oc.regrid(st);u0=one(oc.tohalf(oc.onp(s0['T'],s0['lnps'],850,True)-273.15))
    o=go(oc,s0,m.climate(oc.TCL) if m.phys['n']>=4 else oc.TCL,int(z['h']),END,'lm',add=add,eh=eh);np.savez(D+'main.npz',U0=u0,**o)
def member(i):
    import oc,learn
    z,st=start(oc,'start.npz');I=z['ni'];r=np.random.default_rng(int(z['b0'])*100+i//2);sg=1 if i%2 else -1;a=r.normal(0,1,int(I));a*=1.25/np.sqrt((a*a).sum())*sg*1.6 if i else 0 # pairs: the same change added in one and taken off in the other
    for n in('u','v','T','lnps'):
        for k in range(int(I)):st[n]=st[n]+a[k]*z['i%d_%s'%(k,n)]
    q=st['q']
    for k in range(int(I)):q=q+a[k]*z['i%d_q'%k]
    st['q']=np.clip(q,.3*st['q'],1.7*st['q']+1e-7);st=oc.regrid(st);m=learn.Memory(json.load(open(W+'out/state.json'))['learn']);b0=float(z['b0']);H0=dt.datetime(1970,1,1);d=H0+dt.timedelta(hours=b0);eh=(d-d.replace(month=1,day=1,hour=0)).total_seconds()/3600
    r=np.random.default_rng(int(b0)*100+50+i);w=lambda c,s,n:'%.5g'%(float(os.environ.get(n) or c)*float(np.exp(np.clip(r.normal(0,s),-2*s,2*s))));env={} if i==0 else {'TCV':w(6170,.3,'TCV'),'LAM2':w(132,.2,'LAM2'),'ENT':w(1.1e-4,.3,'ENT'),'CHS':w(.90,.08,'CHS'),'CGR':w(3.43,.2,'CGR'),'LWC':w(.65,.2,'LWC')}
    o=go(oc,st,oc.TCL,int(z['h']),END,'le%d'%i,env,eh=eh);np.savez(D+'ens%d.npz'%i,**{k:v.astype(np.float32) for k,v in o.items()})
def ens(): # two at a time, one core each
    todo=list(range(NM));run={};ok=0;t=time.time();lim=float(os.environ.get('ENSMAX',2400))
    while todo or run:
        while todo and len(run)<2 and time.time()-t<lim:i=todo.pop(0);run[i]=subprocess.Popen([sys.executable,'-W','ignore',W+'long.py','member',str(i)],env={**os.environ,'OCRES':'85','OMP_NUM_THREADS':'1','DTM':'30','DTMIC':'900'},stdout=subprocess.DEVNULL,stderr=open(D+'err%d.txt'%i,'w'))
        if time.time()-t>=lim:todo=[]
        for i,p in list(run.items()):
            if p.poll() is not None:run.pop(i);ok+=p.returncode==0;p.returncode and print('NOTE version',i,'broke off:',open(D+'err%d.txt'%i).read()[-200:])
        time.sleep(.5)
    print('versions finished',ok,'%.0f s'%(time.time()-t),flush=True)
def pack():
    import cv2
    from scipy.ndimage import gaussian_filter
    near,mn=np.load(D+'near.npz'),np.load(D+'main.npz');E=[np.load(D+'ens%d.npz'%i) for i in range(NM) if os.path.exists(D+'ens%d.npz'%i)];assert len(E)>=5,('only %d versions'%len(E));b0,made=float(near['b0']),str(near['made'])
    h=np.r_[near['h'],mn['h']].astype(int);T=np.r_[near['T'],mn['T']];R=np.r_[near['R'],near['R'][-1]+mn['R']];P=np.r_[near['P'],mn['P']];U=np.r_[near['U'],mn['U']];eh=E[0]['h'].astype(int);k=np.searchsorted(h,eh);assert (h[np.minimum(k,len(h)-1)]==eh).all();T,R,P,U=T[k],R[k]-R[k[0]],P[k],U[k];h=eh
    X=np.stack([e['T'] for e in E]);Y=np.stack([e['R']-e['R'][0] for e in E])
    # the group is shifted so that its middle follows the finer main run at first, and mostly its own way in the second week
    lam=np.interp(h,[0,120,264,360],[1,1,.3,.3]);wrap=lambda a,s:gaussian_filter(a,(0,s,s),mode=('nearest','nearest','wrap'));dif=wrap(T-X.mean(0),2.5);day=8
    for t in range(len(h)):X[:,t]+=lam[t]*dif[t]
    base=dt.datetime(1970,1,1)+dt.timedelta(hours=b0);local=dt.datetime.strptime(made,'%Y-%m-%dT%H:%M:%SZ')-dt.timedelta(hours=5);d0=dt.datetime(local.year,local.month,local.day)+dt.timedelta(days=1);lon=-179.5+np.arange(360);J=lambda a,q:'data:image/jpeg;base64,'+base64.b64encode(cv2.imencode('.jpg',np.clip(np.rint(a),0,255).astype(np.uint8),[cv2.IMWRITE_JPEG_QUALITY,q])[1]).decode();lin=lambda x,a,b:(x-a)/(b-a)*255
    O={'run':(base).strftime('%Y-%m-%dT%H:%M:%SZ'),'made':made,'n':len(E)+1,'days':[],'hi':[],'lo':[],'hs':[],'ls':[],'wet':[],'mm':[],'maps':{'h':[],'T':[],'P':[],'R':[],'U':[]}};A=np.concatenate([X,T[None]]);B=np.concatenate([Y,R[None]]);txt=[];raw={};MM=[];LS=None
    try:import longlearn as LL,score;LS=json.load(open(W+'out/state.json'));S=LL.get(LS)
    except Exception as e:print('NOTE two-week lessons not used:',repr(e)[:150]);LS=None
    for n in range(14):
        d=d0+dt.timedelta(days=n);s=(d-base).total_seconds()/3600-lon/15;i0=np.ceil((s-h[0])/3-1e-6).astype(int);hi,lo,ra=[np.zeros((len(A),180,360),np.float32) for _ in range(3)]
        for x in range(360):
            a=max(i0[x],0);b=min(i0[x]+8,len(h)-1);
            if b-a<3:a=max(b-3,0)
            c=A[:,a:b+1,:,x];hi[:,:,x]=c.max(1);lo[:,:,x]=c.min(1);ra[:,:,x]=B[:,b,:,x]-B[:,a,:,x]
        w=np.ones(len(A));w[-1]=np.interp(n,[0,5,9,13],[8,4,1.5,1]);w/=w.sum();mean=lambda v:np.tensordot(w,v,1);sd=lambda v,m:np.sqrt(np.maximum(np.maximum(np.tensordot(w,(v-m)**2,1),((v[:-1]-v[:-1].mean(0))**2).mean(0))*1.25,(.9+.12*n)**2));mh,ml=mean(hi),mean(lo);sh,sl=sd(hi,mh),sd(lo,ml)
        wet=np.stack([cv2.blur(np.concatenate([q[:,-2:],q,q[:,:2]],1),(3,3))[:,2:-2] for q in (ra>1).astype(np.float32)]);pw=(mean(wet)*len(A)+.12)/(len(A)+.6);mm=mean(np.maximum(ra,0))
        raw[d.strftime('%Y-%m-%d')]=(mh,ml,sh,sl,pw);MM.append(mm) # kept as it came out
    FX={k:list(x) for k,x in raw.items()} # shown with what earlier ones have taught (longfix.py), or, if that fails, with the plain rules of longlearn.py
    try:
        import longfix as LF;BX=LF.regions();add=np.zeros((2,180,360));ST=S if LS else None
        for n,(k,x) in enumerate(FX.items()):
            NO=LF.normals(dt.datetime.strptime(k,'%Y-%m-%d'));y=LF.hilo(n+1,x[:4],NO,BX,ST)+[LF.rain(n+1,x[4],NO,BX,ST)];assert all(np.isfinite(a).all() for a in y),'not finite'
            if n<5:add+=(np.stack(y[:2])-np.stack(x[:2]))/5
            FX[k]=y
        sb=LF.steady(ST,NO,BX);O['st']=LF.places(ST,sb);O['add']=[J(128+a*10,80) for a in add-sb*LF.inside()] # the card takes the level of a place from the detailed days: this must not undo what was learned here, except in the lower 48, where the 3-mile runs know better
    except Exception as e:
        print('NOTE longfix not used:',repr(e)[:200]);O.pop('add',None);O.pop('st',None);FX={k:(LL.fix(S,i+1,*x) if LS else x) for i,(k,x) in enumerate(raw.items())}
    for n,(k,(mh,ml,sh,sl,pw)) in enumerate(FX.items()):
        d=d0+dt.timedelta(days=n);mm=MM[n]
        O['days'].append(d.strftime('%Y-%m-%d'));O['hi'].append(J(lin(mh,-60,48),82));O['lo'].append(J(lin(ml,-60,48),82));O['hs'].append(J(sh*20,72));O['ls'].append(J(sl*20,72));O['wet'].append(J(pw*255,74));O['mm'].append(J(np.where(mm>.2,np.log(np.maximum(mm,.2)/.2)/np.log(500)*255,0),70));txt.append('%.1f'%float(np.median(sh[30:65])))
    def rain(i,n,qu):r=np.maximum(R[i]-R[i-n],0)/(3*n);return J(np.where(r>.036,np.maximum(np.log(np.maximum(r,.036)/.036)/np.log(300)*255,8),0),qu) # mean of the hours before, n steps of 3
    try:import archlearn;DR=archlearn.drift()
    except Exception as e:print('NOTE',repr(e)[:150]);DR=None
    dr=(lambda v,q:np.asarray(DR[0](v,q/24.))) if DR else (lambda v,q:0.) # what the full runs of the last month taught: habits of the model far out
    MP={'h':[],'T':[],'P':[],'R':[],'U':[]} # a map every 3 hours from the hour where the detailed forecast ends (108), so that no time is missing in between. Saved apart: the pages read them only when someone looks
    for i,q in enumerate(h):
        if q>=108:MP['h'].append(int(q));MP['U'].append(J(lin(U[i]+dr('U',q),-50,38),56));MP['T'].append(J(lin(T[i]+dr('T',q),-60,48),68));MP['P'].append(J(lin(P[i]+dr('P',q),935,1065),82));MP['R'].append(rain(i,1,62))
    O['maps']={'h':MP['h']};MP['run']=O['run']
    if DR:MP['fix']=DR[1]
    # a softer copy to look back at: with the maps, without the bands
    try:
        half=[x for x,q in enumerate(MP['h']) if q%12==0 and q>=120]
        re_=lambda u,q:J(cv2.imdecode(np.frombuffer(base64.b64decode(u.split(',',1)[1]),np.uint8),0),q);K={**{k:O[k] for k in('run','made','n','days')},**{k:[re_(u,q) for u in O[k]] for k,q in(('hi',62),('lo',62),('wet',46))},'maps':{'h':[MP['h'][x] for x in half],**{k:[re_(MP[k][x],q) for x in half] for k,q in(('T',58),('U',52),('P',76))},'R':[rain(int(np.searchsorted(h,MP['h'][x])),4,48) for x in half]}} # every 12 hours is enough to look back at
        id=made[:16].translate(str.maketrans('','','-:T'));t=json.dumps(K,separators=(',',':'));kp=[t[i:i+228000] for i in range(0,len(t),228000)]
        if LS and any(f['r']>b0-11 and f['id']!=id for f in S['pend']):kp=[] # two of the six daily ones are kept and checked: they are two weeks long and change little within hours
        elif LS:
            LL.add(S,score.Points(),O,raw,P[0],{int(b0+q):P[i] for i,q in enumerate(h) if q>=120 and q%12==0});LS=json.load(open(W+'out/state.json'));LS['long']=S;json.dump(LS,open(W+'out/state.json','w'),separators=(',',':'))
    except Exception as e:print('NOTE two weeks not kept for the checks:',repr(e)[:200]);kp=[]
    s=json.dumps(O,separators=(',',':'));N=228000;Q=[s[i:i+N] for i in range(0,len(s),N)]
    for f in glob.glob(W+'out/long*'):os.remove(f)
    for i,x in enumerate(Q):json.dump({'run':O['run'],'i':i,'s':x},open(W+'out/long%d.json'%i,'w'))
    t=json.dumps(MP,separators=(',',':'));mp=[t[i:i+N] for i in range(0,len(t),N)]
    for i,x in enumerate(mp):json.dump({'made':made,'i':i,'s':x},open(W+'out/longmap%d.json'%i,'w'))
    for i,x in enumerate(kp):json.dump({'id':id,'i':i,'s':x},open(W+'out/longkeep%d.json'%i,'w'))
    if kp:json.dump({'id':id,'made':made,'run':O['run'],'parts':len(kp),'days':[O['days'][0],O['days'][-1]]},open(W+'out/longkeep.json','w'))
    json.dump({'run':O['run'],'made':made,'parts':len(Q),'mparts':len(mp),'n':O['n'],'days':O['days']},open(W+'out/longmeta.json','w'));print('OK two weeks:',O['n'],'versions',O['days'][0],'to',O['days'][-1],len(Q),'parts',len(s)//1024,'KB, maps',len(mp),'parts',len(t)//1024,'KB; typical spread of the high by day, C:',' '.join(txt),flush=True)
if __name__=='__main__':
    a=sys.argv[1]
    if a=='all':
        t=time.time();e={**os.environ};say=lambda *x:print('%5.0f s'%(time.time()-t),*x,flush=True)
        def part(x,r,more={},wait=True):
            f=open(D+'log_%s.txt'%x,'w');p=subprocess.Popen([sys.executable,'-W','ignore',W+'long.py',x],env={**e,'OCRES':r,'AHEAD':'240' if x=='main' else '180',**more},stdout=f,stderr=subprocess.STDOUT);p.x=x
            return p if not wait else end(p)
        def end(p):r=p.wait();q=open(D+'log_%s.txt'%p.x).read().strip();print(q[-900:]);r and say('NOTE two weeks,',p.x,'failed');return r==0
        def stop(p):
            subprocess.run(['pkill','-P',str(p.pid)]);p.kill();p.wait()
        q_=D+'ens.done' # on the US machine the versions have run beside the rest since the start
        if os.path.exists(W+'ens.log'):
            while not os.path.exists(q_) and subprocess.run(['pgrep','-f','long.py versions'],capture_output=True).returncode==0:time.sleep(5)
            print(open(W+'ens.log').read()[-600:]);ok5=os.path.exists(q_) and len(glob.glob(D+'ens*.npz'))>=5
            if not ok5:ok5=part('ens','85')
        else:ok5=part('ens','85')
        say('group done')
        z=np.load(D+'near.npz');b0,made=float(z['b0']),str(z['made']);t0=dt.datetime.strptime(made,'%Y-%m-%dT%H:%M:%SZ');late=float(os.environ.get('WAITMAX',195))*60;old=lambda:(dt.datetime.now(dt.timezone.utc).replace(tzinfo=None)-t0).total_seconds();import handover
        p=part('main','255',wait=False);own=None;got=False # its own five days go on meanwhile, in case the world run does not come
        while not os.environ.get('NOWORLD'):
            try:got=handover.take(b0,made,D,W+'day5.json')
            except Exception as x:
                if own is None:say('waiting for the world run',repr(x)[-120:]);own=0
            if got or old()>late:break
            time.sleep(20)
        if got:
            say('day %d of the world run is here'%round(int(np.load(D+'day5_w.npz')['h'])/24));stop(p)
            for f in glob.glob(W+'*_lm.bin')+glob.glob(W+'lm_*.bin'):os.remove(f)
            for n in('near','day5'):os.replace(D+n+'.npz',D+n+'_own.npz');os.replace(D+n+'_w.npz',D+n+'.npz')
            ok=part('main','255')
            if not ok:
                say('once more, from its own five days')
                for n in('near','day5'):os.replace(D+n+'_own.npz',D+n+'.npz')
        else:say('NOTE no day 7 from the world run, the two weeks go on from their own');ok=end(p)
        if not ok:e['NOWHY']='1';ok=part('main','255')
        say('main run done')
        if not(ok5 and ok and part('pack','85')):sys.exit(1)
        say('all done')
        import shutil;shutil.rmtree(D,ignore_errors=True)
    elif a=='versions':ens();open(D+'ens.done','w').write('1')
    elif a=='member':member(int(sys.argv[2]))
    else:{'main':main,'ens':ens,'pack':pack}[a]()
