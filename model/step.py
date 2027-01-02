"""Opus Core, one run: python3 step.py run | writes LISTFILE (or none)
Fetches the newest shared weather reports by itself, corrects the running state with them, makes the forecast, checks earlier forecasts and learns.
Everything it needs is in this folder; ./in may hold obs* (saved radar and station reports from the page), results come out in ./out."""
import sys,os,json,time,datetime as dt,re,base64,io,glob,math
H0=dt.datetime(1970,1,1);NOW=dt.datetime.now(dt.timezone.utc).replace(tzinfo=None);W=os.path.dirname(os.path.abspath(__file__))+'/'
if os.environ.get('NOW'):NOW=dt.datetime.strptime(os.environ['NOW'],'%Y%m%d%H%M')
if os.environ.get('NOWLIVE'):NOW=dt.datetime.strptime(os.environ['NOWLIVE'],'%Y%m%d%H%M') # a trial for a past hour, with the reports still on the servers
hf=lambda d:(d-H0).total_seconds()/3600;day=lambda h:H0+dt.timedelta(hours=h);iso=lambda h:day(h).strftime('%Y-%m-%dT%H:%M:%SZ')
TH=int((hf(NOW)-70/60)//3*3);B0=TH//6*6 # TH: time of the newest map; B0: first hour of the pages' 6-hour steps
def mend(an,bg,oc,say,what): # a start that cannot be right is repaired where it is wrong, and the run goes on: there the map before the reports takes over, faded in over a few hundred miles
    import numpy as np;from scipy.ndimage import gaussian_filter,binary_dilation
    LIM={'T':(172.,328.),'u':(-150.,150.),'v':(-130.,130.),'q':(0.,.04),'ts':(170.,345.),'t2':(170.,335.)};bad=np.zeros((oc.NLAT,oc.NLON),bool);who=[];ok=lambda a,k:np.isfinite(a)&(a>=LIM[k][0])&(a<=LIM[k][1])
    for k in LIM:
        if k in an:b=~ok(an[k],k);b=b.any(0) if b.ndim==3 else b;bad|=b;b.any() and who.append('%s %.4g to %.4g at %d'%(k,np.nanmin(an[k]),np.nanmax(an[k]),b.sum()))
    p=oc.slp(an);p0=oc.slp(bg);m=np.abs(oc.LA)<75;b=~np.isfinite(an['lnps'])|(m&~((p>905)&(p<1095))&(np.abs(p-p0)>4));bad|=b;b.any() and who.append('pressure %.0f to %.0f at %d'%(np.nanmin(p),np.nanmax(p),b.sum()))
    mend.share=bad.mean()
    if not bad.any():return an
    n=int(bad.sum());i=np.argwhere(bad);la,lo=float(oc.LAT[i[:,0]].mean()),float(i[0,1]*360/oc.NLON);w=binary_dilation(bad,iterations=4)*1.;w=np.clip(gaussian_filter(w,3,mode=('nearest','wrap'))*1.6,0,1);w[bad]=1;o={}
    for k,v in an.items():
        if k in bg and np.shape(v)==np.shape(bg[k]):
            b=np.nan_to_num(np.asarray(bg[k],float),nan=float(np.nanmedian(bg[k])));b=np.clip(b,*LIM[k]) if k in LIM else b;o[k]=np.where(w>0,np.where(np.isfinite(v),v,b)*(1-w)+b*w,v)
        else:o[k]=v
    say('REPAIR %s: %d of %d places had impossible values (%s; first near %.0fN %.0fE), the map before the reports was used there'%(what,n,bad.size,', '.join(who),la,lo));return o
def satellite(st0,da,cv2,np,oc,warn): # temperatures measured by the AIRS satellite, if NASA's picture server can be reached from here
    import urllib.request
    U='https://gibs.earthdata.nasa.gov/wms/epsg4326/best/wms.cgi?SERVICE=WMS&VERSION=1.1.1&REQUEST=GetMap&LAYERS=AIRS_L2_%s_%dhPa_%s&STYLES=&SRS=EPSG:4326&BBOX=-180,-90,180,90&WIDTH=720&HEIGHT=360&FORMAT=image/png&TIME=%s';n=0
    for back in(1,0):
        D=day(TH-24*back).strftime('%Y-%m-%d');d=round(hf(dt.datetime.strptime(D,'%Y-%m-%d')))
        for hN in('Day','Night'):
            for p in(850,700,500):
                try:b=urllib.request.urlopen(U%('Temperature',p,hN,D),timeout=25).read()
                except Exception as e:
                    if n==0:warn.append('satellite pictures not reachable from here');return 0
                    continue
                a=cv2.imdecode(np.frombuffer(b,np.uint8),1)
                if a is None or a.shape[:2]!=(360,720):continue
                n+=1;a=a.astype(np.float32);grey=np.abs(a.max(2)-a.min(2))<9;v=np.zeros((360,720),np.float32);e=np.full((360,720),1e9,np.float32)
                for i in range(len(oc.LT)):
                    q=((a-oc.LT[i])**2).sum(2);m=q<e;e[m]=q[m];v[m]=200+140*(i+.5)/len(oc.LT)
                bad=cv2.dilate((grey|(e>500)).astype(np.uint8),np.ones((3,3)))>0;v=np.where(bad,np.nan,v);tr=v[np.abs(da.la5)<20]
                if np.isfinite(v).mean()<.005 or np.nanmax(v)-np.nanmin(v)<4:continue
                lo,hi={850:(284,298),700:(274,290),500:(259,274)}[p]
                if np.isfinite(tr).any() and not lo<np.nanmean(tr)<hi:continue
                da.SAT[('T',p,d,hN[0])]=v
    return n
def noaa(since,TH,cache,say): # the balloons that Germany's feed does not carry: most of China and India, many of Russia, South America and Africa
    if os.environ.get('NORAOB'):return []
    try:
        import raob;n=hf(NOW)-2.9 if os.environ.get('NOW') or os.environ.get('NOWLIVE') else TH;return raob.fetch(since-15,min(TH,n),cache+'/raob',say)
    except Exception as e:say('NOTE balloons of the world not read:',repr(e)[:160]);return []
US5=True # True: the US machine goes on to day 5 and puts the two weeks together (see all.py)
PART=os.environ.get('PART','world') # one run is split over three machines: world (reports, start, five days at 16 miles, all that is learned), us (the 6-mile US model and the hurricane boxes, inside its own 32-mile forecast), long (two weeks)
def main():
    import numpy as np,cv2,warnings;warnings.filterwarnings('ignore');import oc,da,oi,obs,dec,learn,winds,metar;from oc import S,LA,LO,CO,L,TCL,ZH,half,tohalf,onp,slp,zp,run,load,qsat,SF,G,KAP
    I,OUT=W+'in/',W+'out/';os.makedirs(OUT,exist_ok=True);os.makedirs(I,exist_ok=True);warn=[];say=lambda *a,**k:print(*a,flush=True);t0=time.time();say('newest map time',iso(TH))
    old=json.load(open(W+'state.json'))
    if old['ta']==iso(TH):say('ALREADY DONE: stop here.');return
    import why;fresh=not old.get('why');CS=why.settings(old,oc.RES);os.environ.update(CS);say('settings learned from the search for causes:',CS or 'none, the usual ones') # used by every run of the model below
    q16=oc.squeeze;pack=lambda b:base64.b64encode(b).decode();unz=lambda s:oc.unsqueeze(base64.b64decode(s))
    C=unz(old['state']);C['q']=np.exp(C.pop('lq'));C0=C;C=oc.regrid(C);t=old['h'];say('running state is from',iso(t))
    # ---- newest reports ----
    tab={int(k):obs.unpack(v) for k,v in old['surf'].items()};bal={int(k):v for k,v in old['bal'].items()};R=obs.fetch(os.environ.get('CACHE') or W+'dl',max(old['seen'],hf(NOW)-47),hf(NOW),lambda *a:say(*a));R['rs']=list(R['rs'])+noaa(max(old['seen'],hf(NOW)-47),TH,os.environ.get('CACHE') or W+'dl',say);nb=obs.balloons(R['rs']);ns=obs.surface(R['sy'],R['sh'])
    for h,v in ns.items():tab[h]=obs.merge(tab.get(h),v)
    num=lambda x:sum(z is not None and z==z for l in x[4] for z in l)
    for h,v in nb.items():
        q={x[0]:x for x in bal.get(h,[])}
        for x in v:
            if x[0] not in q or num(x)>num(q[x[0]]):q[x[0]]=x
        bal[h]=list(q.values())
    CD=os.environ.get('CACHE') or W+'dl';got=sum(len(v) for v in R.values())
    # airport reports from the US and Canada, which the German feed does not carry
    try:MT=metar.fetch(max(t+1.5,TH-27),TH,CD+'/metar')
    except Exception as e:MT={};warn.append('US airport reports not read: '+repr(e)[:90])
    for h,a in MT.items():
        if h%3==0:
            x=lambda c,f:np.where(np.isfinite(a[:,c]),np.rint(np.nan_to_num(a[:,c])*f),-32000);el=np.where(np.isfinite(a[:,2]),np.rint(np.nan_to_num(a[:,2])),-32000)
            m=np.stack([x(0,100),x(1,100),x(7,10),x(3,10),x(4,10),el,np.ones(len(a)),np.abs(np.nan_to_num(a[:,11]))],1).astype(np.int16);tab[h]=obs.merge(tab.get(h),m[(m[:,2]>-9000)|(m[:,3]>-9000)])
    say('US and Canadian airport reports',{iso(h)[8:13]:len(v) for h,v in MT.items() if h%3==0})
    try:wt,wseen=winds.update(old.get('winds'),t,TH,CD+'/winds',say,R['sh'])
    except Exception as e:wt,wseen={},{};warn.append('winds not read: '+repr(e)[:120])
    if not got and not any(TH-6<h<=TH for h in tab):sys.exit('STOPPED: no reports could be fetched, nothing changed.')
    if not os.environ.get('NOCUR'):
        try:
            import ocean
            if ocean.fetch(CD+'/sea',W,log=say):os.environ['CURD']=W
        except Exception as e:warn.append('ocean currents not used: '+repr(e)[:120])
    def apart(mod): # reads the satellite files in a program of its own: if that one crashes, the run goes on without them
        import subprocess as sp_;f=W+'apart_%s.pk'%mod;p=sp_.run([sys.executable,'-W','ignore','-c','import sys;sys.path.insert(0,sys.argv[1]);import pickle,%s as m;pickle.dump(m.fetch(float(sys.argv[2]),float(sys.argv[3]),sys.argv[4]),open(sys.argv[5],"wb"),4)'%mod,W,repr(float(t)),repr(float(TH+1.6)),CD+'/snd',f],capture_output=True,text=True,timeout=900)
        for l in p.stdout.splitlines():say(l)
        if p.returncode:raise RuntimeError('its reader stopped with code %d %s'%(p.returncode,p.stderr[-80:]))
        import pickle;r=pickle.load(open(f,'rb'));os.remove(f);return r
    try:SND=None if os.environ.get('SAFE') else apart('polar');SB=dict(old.get('sbias') or {})
    except Exception as e:SND,SB=None,dict(old.get('sbias') or {});warn.append('satellite soundings not read: '+repr(e)[:120])
    for k,u in old.get('sat',{}).items():
        a=cv2.imdecode(np.frombuffer(base64.b64decode(u),np.uint8),0);kd,p,d,n=k.split('_');da.SAT[(kd,int(p),int(d),n)]=np.where(a>0,200+(a-1.)/254*140,np.nan).astype(np.float32)
    nsat=satellite(old,da,cv2,np,oc,warn) if not os.environ.get('NOW') or os.environ.get('SAT') else 0
    rad=[]
    for f in glob.glob(I+'obs*'): # US radar kept by the live-weather task
        for l in open(f):
            try:d=json.loads(l)
            except Exception:continue
            d=d.get('data',d);q=(d.get('radar') if isinstance(d,dict) else None) or {}
            if q.get('d') and q.get('w')==300 and q.get('box')==[-128,22,-68,52]:rad.append((hf(dt.datetime.strptime(q['t'][:19],'%Y-%m-%dT%H:%M:%S')),q['d']))
    say('reports read',got,'| surface tables',{iso(h)[8:13]:len(v) for h,v in sorted(tab.items()) if h>TH-15 and h<=TH},'| balloons',{iso(h)[8:13]:len(v) for h,v in sorted(bal.items()) if h>TH-15 and h<=TH},'| radar pictures',len(rad),'| %.0f s'%(time.time()-t0))
    HUM=None
    if not os.environ.get('NOHUM') and not os.environ.get('SAFE'):
        try:HUM=apart('moist')
        except Exception as e:warn.append('moisture satellites not read: '+repr(e)[:120])
    if os.environ.get('NOSND'):SND=None
    EH=lambda h:hf(day(h))-hf(day(h).replace(month=1,day=1,hour=0,minute=0))
    try:PART=='world' and why.dump(C0,t,TH,tab,bal,rad,None,oc,EH(t)) # for the search for causes after this run
    except Exception as e:warn.append('nothing kept for the search for causes: '+repr(e)[:120])
    C0=None
    # ---- how earlier runs did, against what was measured since ----
    log=old.get('log',[]);zm=tohalf(S['zs'])/G;show=lambda t2:tohalf(t2)+(zm-ZH)*.0062 # temperature as the pages show it: moved to the true height of the ground
    mem=learn.Memory(old.get('learn'));keep=[]
    if fresh and CS: # the first run with changed physics: the maps of misses came from the model without the changes
        for m_ in mem.maps.values():m_['n']=max(1,m_['n']//2)
    def boxes(la,lo,d): # one mean value for each patch of 1.5 degrees, so that crowded regions do not count more
        k=np.rint((la+90)/1.5).astype(int)*1000+np.rint((lo%360)/1.5*np.maximum(np.cos(np.radians(la)),.1)).astype(int);u,i=np.unique(k,return_inverse=True);n=np.bincount(i);v=lambda x:np.bincount(i,x)/n;w=np.radians(lo);return v(la),np.degrees(np.arctan2(v(np.sin(w)),v(np.cos(w)))),v(d)
    def misses(v,p,t2,u): # measured minus forecast
        o={};q=tab.get(v)
        if q is not None and len(q)>800:
            q=q[q[:,7]<=45];la,lo=q[:,0]/100.,q[:,1]/100.;sea=q[:,6]==0;el=np.where(q[:,5]>-9000,q[:,5],9999)
            m=(q[:,2]>-9000)&(sea|(el<500));d=q[m,2]/10.-da.at(p,la[m],lo[m]);k=np.abs(d-np.median(d))<25;o['p']=boxes(la[m][k],lo[m][k],d[k])
            m=(q[:,3]>-9000)&~sea&(el<2500);T=show(t2);d=q[m,3]/10.-half(T-(ZH*0),la[m],lo[m])-(half(ZH*1.,la[m],lo[m])-el[m])*.0062;k=np.abs(d-np.median(d))<25;o['t']=boxes(la[m][k],lo[m][k],d[k])
        b=[(x[1],x[2],x[4][1][2]-273.15) for x in bal.get(v,[]) if x[4][1][2] is not None and x[4][1][2]==x[4][1][2]]
        if len(b)>60:b=np.array(b);d=b[:,2]-da.at(u,b[:,0],b[:,1]);k=np.abs(d)<20;o['u']=(b[k,0],b[k,1],d[k])
        return o
    def score(o,x=''):return {n+x:round(float(np.average(np.abs(o[v][2]),weights=np.maximum(np.cos(np.radians(o[v][0])),.05)**0)),2) for v,n in(('p','slp'),('t','t2'),('u','t850')) if v in o}
    def radar(v):
        q=[d for h,d in rad if v-6<h<=v]
        if len(q)<3:return None
        b=[np.frombuffer(base64.b64decode(d),np.uint8) for d in q];z=np.mean([np.where((c:=np.stack([x>>4,x&15],1).reshape(150,300).astype(float))>0,.085*400**((c-1)/14),0) for x in b],0);J,I_=(52-LA)/30*150-.5,((LO+180)%360-180+128)/60*300-.5;return np.where((J>0)&(J<149)&(I_>0)&(I_<299),da.map_coordinates(cv2.blur(z,(7,7)),[np.clip(J,0,149),np.clip(I_,0,299)],order=1),0)
    for r in old.get('fc',[]):
        for ld in sorted(r['f'],key=int):
            lead=int(ld);v=r['h']+lead
            if v>TH:continue
            F={x:learn.up(y,1) for x,y in unz(r['f'].pop(ld)).items()};c=(r.get('c') or {}).pop(ld,None) or {};k=(r.get('k') or {}).pop(ld,None);raw=misses(v,F['p'],F['t'],F['u'])
            if 'p' not in raw:continue
            e=score(raw,'r');c={x:learn.up(learn.dec(y,learn.C2,learn.STEP[x]),2) for x,y in c.items()};e={**score(misses(v,F['p']+c.get('p',0),F['t']+c.get('t',0),F['u']+c.get('u',0))),**e,**({'c':1} if c else {}),'n':len(raw['p'][0])+len(raw['t'][0])};x=radar(v)
            if x is not None:
                x=mem.rainnote(F['r'],x)
                if x:e['rr']=x
            for n,(la,lo,d) in raw.items():
                if (r.get('y') or not CS) and (r.get('g') or 0)>=1170:mem.note(n,lead,day(v).hour,la,lo,d) # only this version's own misses teach it
            if k:K={x:learn.up(y,1) for x,y in unz(k).items()};x=mem.judge(score(raw),score(misses(v,K['p'],K['t'],K['u'])));say('physics lesson against none, ratio of misses at',lead,'hours:',x)
            mem.day(iso(v)[:10],e);log.append({'at':iso(v),'lead':lead,**e});say('check of the run from',iso(r.get('a',r['h'])),'at',lead,'hours:',e)
        if r['f']:keep.append(r)
    mem.regate(log)
    # ---- analysis cycle: every 3 hours the reports correct the state, and each correction is fed in gently over 3 hours ----
    if os.environ.get('SAFE'):SND=HUM=None;say('REPAIR careful run: no satellite soundings, usual settings')
    TWO_=PART=='us' and not os.environ.get('SHORT') and (US5 or bool(os.environ.get('US5')));LONG=PART=='long' or TWO_;lately=oc.Shelf('late');inct=np.zeros((L,)+LA.shape,np.float32);snap=oc.Shelf('snap');old_=None;keepst=oc.Shelf('old');an=None;t1=time.time();cnt={'sat':0,'stations':0,'marine':0,'balloons':0,'winds':0}
    while True:
        ta=int(round(t+1.5));last=ta>=TH;h=tab.get(ta);b=bal.get(ta);h=h if h is not None and len(h)>300 else None;b=b if b and len(b)>=20 else None;inc=None;
        if old_ is None or t<=TH-13:keepst['s']=C;old_=(t,) # the state the next run starts from: old enough that late reports still get in
        if h is not None or b or last or wt.get(ta) is not None:
            run(C,TCL,EH(t),1.5,'cy',1.5,off=1.5);bg=load(W+'cy_000.bin');w=wt.get(ta);
            for t_,(k_,X_) in enumerate((('all',{}),('no soundings',dict(snd=None)),('stations and balloons only',dict(snd=None,hum=None,winds=None)))): # reports that cannot be fitted are left out, one kind after the other
                try:
                    an,msg=oi.analyse(bg,ta,b,h,**{**dict(winds=w,snd=SND,bias=SB,hum=HUM),**X_});an=mend(an,bg,oc,say,'of the map of '+iso(ta))
                    if mend.share<=.03:break
                    raise RuntimeError('%.0f%% of the map was impossible, too much to patch'%(100*mend.share))
                except Exception as e:say('REPAIR the reports of',iso(ta),'could not be fitted with',k_,':',repr(e)[:160]);an,msg={k:v.copy() for k,v in bg.items()},'no reports used'
            an=mend(an,bg,oc,say,'of the map of '+iso(ta)) if msg=='no reports used' else an;say(iso(ta),msg[:2600]);inc={k:an[k]-bg[k] for k in('u','v','T','q','lnps','ts')};
            
            if LONG:
                lately[ta]={k:inc[k] for k in('u','v','T','q','lnps')}
                if len(lately)>5:lately.drop(min(lately))
           
            if ta in(B0-12,B0-6,B0,TH-6,TH-3,TH):snap[ta]={k:v.astype(np.float32) for k,v in an.items()}
            if ta>TH-12:inct+=inc['T'];cnt['balloons']+=len(b or []);cnt['winds']+=0 if w is None else len(w)
            if h is not None:cnt['stations']=int((h[:,6]==1).sum());cnt['marine']=int((h[:,6]==0).sum())
            assert np.isfinite(an['T']).all() and 165<an['T'].min() and an['T'].max()<332,('analysis out of range',an['T'].min(),an['T'].max())
        if last:break
        run(C,TCL,EH(t),3,'cy',3,inc=inc,off=3);C=load(W+'cy_000.bin');t+=3
    cnt['sat']=sum(int(o.sum()) for v,o in da.swath(TH).values());say('cycle took %.0f s'%(time.time()-t1));p=slp(an);m=np.abs(LA)<75;assert 890<p[m].min() and p[m].max()<1100,('pressure out of range',p[m].min(),p[m].max())
    # ---- the fine US model first: what it sees over the United States now goes into the global start ----
    first=None
    if not os.environ.get('NOFIRST') and PART!='alaska' and (PART!='long' or __import__('glob').glob(W+'rhand_?.json')): # the two weeks take the picture of Rapid, or do without
        try:
            import us;tu=time.time();f4=lambda s:{k:v.astype(np.float32) for k,v in s.items()};X0={h:f4(snap[TH+h]) for h in(-6,-3,0) if TH+h in snap}
            if len(X0)<2:raise RuntimeError('too few analyses')
            m=None
            try:
                import rapid;m=rapid.now_picture(us,TH,log=say)
                if m is not None and not os.environ.get('NOSMOKE') and PART=='us':np.stack([m['smoke'][k:k+2].reshape(-1,200,2,320,2).mean((0,2,4)) for k in range(0,30,2)]).astype('<f4').tofile(W+'smoke_now.raw')
            except Exception as e:m=None;say('NOTE the Rapid picture was not used:',repr(e)[:160])
            if m is None and PART=='long':raise RuntimeError('Rapid has none for this hour')
            if m is None:m=us.run(X0,TH,[MT,tab],hours=0,balloons=bal,cache=CD,log=lambda x:None)
            a2=us.into(an,m,share=float(os.environ.get('SHARE',.35)),log=say);assert np.isfinite(a2['T']).all() and np.abs(a2['T']-an['T']).max()<8;an=a2;inc={k:an[k]-bg[k] for k in('u','v','T','q','lnps','ts')};snap[TH]={k:v.astype(np.float32) for k,v in an.items()};first=1;say('US first %.0f s'%(time.time()-tu))
        except Exception as e:warn.append('fine US picture not put into the global start: '+repr(e)[:160])
        m=X0=a2=None
    # ---- the same with what the 6-mile run of Alaska saw: storms that reach the lower 48 days later often start there ----
    if PART!='alaska' and not os.environ.get('NOALASKA'):
        try:
            import alaska;m=alaska.now_picture(TH,log=say)
            if m is not None:
                a2=alaska.grid().into(an,m,share=float(os.environ.get('SHARE',.35)),log=lambda *a:say('Alaska:',*a));assert np.isfinite(a2['T']).all() and np.abs(a2['T']-an['T']).max()<8;an=a2;inc={k:an[k]-bg[k] for k in('u','v','T','q','lnps','ts')};snap[TH]={k:v.astype(np.float32) for k,v in an.items()}
        except Exception as e:warn.append('the picture of Alaska was not used: '+repr(e)[:160])
        m=a2=None
    # ---- tropical cyclones: put in at their reported place and strength ----
    TS=None
    try:
        import tropics;a2,TS=tropics.begin(an,TH,oc,say)
        if TS:an=a2;inc={k:an[k]-bg[k] for k in('u','v','T','q','lnps','ts')};snap[TH]={k:v.astype(np.float32) for k,v in an.items()}
        a2=None
    except Exception as e:warn.append('tropical cyclones not put in: '+repr(e)[:200])
    if os.environ.get('KEEPAN'):np.savez(os.environ['KEEPAN'],TH=TH,**{k:an[k].astype(np.float32) for k in('u','v','T','q','lnps','t2') if k in an})
    if os.environ.get('KEEPAN'):return
    # ---- forecast, with what the observations have taught the physics so far ----
    mem.runs+=1;taught=mem.phys['n']>=4;TC=mem.climate(TCL) if taught else TCL
    if cnt['balloons']>100 and TH-old['h']<=40:mem.physnote(inct)
    U6=PART in('us','alaska');H1=120 if TWO_ else 57 if PART=='us' and not os.environ.get('SHORT') else 45 if U6 else B0+108-TH-3;H7=H1+int(os.environ.get('MORE7',60)) if PART=='world' and not os.environ.get('SHORT') else H1;tf=time.time();import pickle,gc
    pk=oc.Shelf('an');pk['a']=an;pk['i']={'x':inct}
    if taught and PART=='world' and TH%12==3:pk['c']=C;pk['n']=inc # for the test without the lesson, after the big run
    C=dict(C);inc=dict(inc);an=inct=bg=None;SND=HUM=None;da.SAT.clear() if 0 else None;gc.collect();rss=lambda:int(open('/proc/self/statm').read().split()[1])//256;m0=rss();__import__('ctypes').CDLL('libc.so.6').malloc_trim(0);say('memory before the big run',m0,rss(),'MB')
    if os.environ.get('MEMTEST'):
        for o in sorted((x for x in gc.get_objects() if isinstance(x,(dict,list,tuple))),key=lambda x:-sum(v.nbytes for v in (x.values() if isinstance(x,dict) else x) if isinstance(v,np.ndarray)))[:14]:say(type(o).__name__,sum(v.nbytes for v in (o.values() if isinstance(o,dict) else o) if isinstance(v,np.ndarray))>>20,'MB',str(list(o)[:6] if isinstance(o,dict) else len(o))[:90])
        return
    # # out of the way of the big run
    if os.environ.get('COARSE') or PART!='world':run(C,TC,EH(t),4.5+H7,'fc',3,inc=inc,off=4.5)
    else:
        GU={}
        if not os.environ.get('NOGUIDE') and __import__('rapid').LIVE48:
            try:import guide;GU=dict(guide=guide.rapid48(TH+3,NOW,log=lambda *a,**k:say(*a)),gh=__import__('rapid').LAST-3)
            except Exception as e:warn.append('no guidance by the 3-mile maps: '+repr(e)[:160])
        oc.run_hi(C,np.asarray(TC,np.float32),EH(t),4.5+H7,'fc',3,inc=inc,off=4.5,free=True,**GU)
    C=inc=None;an=pk['a'];inct=pk['i']['x'];fr=lambda k:load(W+'fc_%03d.bin'%(B0+(k-2)*6-TH-3)) if k>2 else (snap.get(B0-12+6*k) or snap[min(snap)] if snap else an) if k<2 else snap.get(B0) or an # one at a time: all together would need 2 GB
    for k in(10,20) if not U6 else (0,):
        x=fr(k) if not U6 else load(W+'fc_045.bin');assert np.isfinite(x['T']).all() and np.hypot(x['u'],x['v']).max()<170,'forecast ran away'
    say('forecast took %.0f s'%(time.time()-tf))
    def nearmaps(n1): # the days up to n1 on whole degrees, every 3 hours, and the state at their end
        one=lambda a:a.reshape(180,2,360,2).mean((1,3)).astype(np.float32);N={'h':[],'T':[],'R':[],'P':[],'U':[]}
        for i in range(0,n1+1,3):
            s=load(W+'fc_%03d.bin'%i);ld=TH+3+i-B0;N['h'].append(ld);N['T'].append(one(show(s['t2']-273.15+mem.at('t',min(max(ld,0),120),(day(B0).hour+ld)%24))));N['R'].append(one(tohalf(s['rain'])));N['P'].append(one(tohalf(slp(s))));N['U'].append(one(tohalf(onp(s['T'],s['lnps'],850,True)-273.15)))
        return N,s
    if PART=='world' and not os.environ.get('NOHAND'): # day 7 goes to the machine that makes the second week right away: its main run goes on from here
        made_=NOW.strftime('%Y-%m-%dT%H:%M:%SZ')
        try:import handover;handover.give(oc,nearmaps(H7),TH,B0,made_,W+'day5.json',say,h=H7+TH+3-B0)
        except Exception as e:warn.append('day 7 not handed to the two weeks: '+repr(e)[-200:])
        try: # and the way around the lower 48 on to day 5, for the next Rapid run that goes on that long
            import rapid,github;Q_=type('Q',(dict,),{'__getitem__':lambda q,h:load(W+'fc_%03d.bin'%(h-3))})({h:0 for h in range(21,136,3) if os.path.exists(W+'fc_%03d.bin'%(h-3))});k_=rapid.edges(Q_,TH,W+'out_edges5.json',made_);github.put('edges5.json',W+'out_edges5.json','edges5');say('edges to hour %d for the next Rapid run %d KB'%(max(Q_),k_//1024))
        except Exception as e:warn.append('NOTE no edges for days 3 to 5 of Rapid: '+repr(e)[-200:])
    TK=old.get('tc');TO=None
    if TS is not None:
        try:tt=time.time();TO,TK=tropics.forecast(TS,an,lambda h:load(W+'fc_%03d.bin'%(h-TH-3)),TH,B0+108 if not U6 else TH+48,oc,NOW.strftime('%Y-%m-%dT%H:%M:%SZ'),iso(B0),TK,say);say('storms followed: %d, %.0f s'%(len(TS),time.time()-tt))
        except Exception as e:warn.append('tropical cyclones not followed: '+repr(e)[:200])
    def twoweeks(): # what the two-week forecast (long.py) starts from
        try:
            os.makedirs(W+'long_in',exist_ok=True);n1=B0+108-TH-3;b=dict(b0=B0,h=TH-B0,made=NOW.strftime('%Y-%m-%dT%H:%M:%SZ'));q={k:v.astype(np.float32) for k,v in an.items() if k in('u','v','T','q','lnps','ts','t2')}
            if 't2' not in q:q['t2']=(snap.get(TH) or bg)['t2'].astype(np.float32)
            np.savez(W+'long_in/start.npz',ni=len(lately),**q,**b,**{'i%d_%s'%(j,k):v for j,x in enumerate(lately[a] for a in sorted(lately)) for k,v in x.items()})
            N,s=nearmaps(n1)
            np.savez(W+'long_in/near.npz',b0=B0,made=b['made'],**N);np.savez(W+'long_in/day5.npz',b0=B0,h=108,**{k:s[k].astype(np.float32) for k in('u','v','T','q','lnps','ts','t2')});return True
        except Exception as e:warn.append('no start for the two weeks: '+repr(e)[:200])
    J=lin=None
    if not U6:
        # ---- pictures for the pages ----
        def J(a,q,size=None):a=np.clip(np.rint(a),0,255).astype(np.uint8);a=cv2.resize(a,size,interpolation=cv2.INTER_AREA) if size else a;return 'data:image/jpeg;base64,'+base64.b64encode(cv2.imencode('.jpg',a,[cv2.IMWRITE_JPEG_QUALITY,q])[1]).decode()
        lin=lambda x,a,b:(x-a)/(b-a)*255;enc=lambda R:np.where(R>.036,np.maximum(np.where(R>.036,np.log(np.maximum(R,.036)/.036)/np.log(300)*255,0),8),0);fac=mem.rainfac();CR={};D={'run':iso(B0),'an':iso(TH),'T':[],'U':[],'P':[],'R':[],'Z':[],'H':[]};prev=0;F={};dn=lambda x:learn.down(x,1) # kept for the later checks on the 90-mile grid
        for k in range(21):
            s=fr(k)
            if s is None:[D[v].append(None) for v in'TUPRZH'];continue
            low=s['T'][L-1]*(1/SF[L-1])**KAP-273.15;t2=s['t2']-273.15;u=onp(s['T'],s['lnps'],850,True)-273.15;p=slp(s);ld=(k-2)*6;raw3=(p,t2,u)
            if ld>0:hh=(day(B0).hour+ld)%24;c={'p':mem.at('p',ld,hh),'t':mem.at('t',ld,hh),'u':mem.at('u',ld,hh)};p,t2,u=p+c['p'],t2+c['t'],u+c['u']
            tt=show(t2)
            D['T'].append(J(lin(tt,-60,48),74));D['U'].append(J(lin(tohalf(u),-50,38),80,(360,180)));D['P'].append(J(lin(tohalf(p),935,1065),90,(360,180)));D['Z'].append(J(lin(tohalf(zp(s,300)),8000,9800),82,(360,180)) if k%2==0 else None);rh=np.clip(s['q'][L-1]/qsat(t2+273.15,np.exp(s['lnps'])),.03,1);D['H'].append(J(tohalf(rh)*255,62,(240,120)) if k%2==0 else None)
            if k>2:r=(s['rain']-prev)/(1.5+B0+6-TH if k==3 else 6);prev=s['rain'];D['R'].append(J(enc(np.maximum(tohalf(r*fac),0)),76,(360,180)))
            else:D['R'].append(None)
            if k in(4,6,10,14) and (k<9 or TH==B0): # the long-range checks only for the runs that start on the hour of the balloons, to keep the saved state small
                F[str(ld)]=pack(q16({'p':dn(raw3[0]),'t':dn(raw3[1]),'u':dn(raw3[2]),'r':dn(np.maximum(r,0))},{'p':.5,'t':.5,'u':.5,'r':.05}))
                if any(np.abs(x).max()>.05 for x in c.values()):CR[str(ld)]={v:learn.enc(learn.down(x,2),learn.STEP[v]) for v,x in c.items()}
        X3={'T':[None]*20,'U':[None]*20,'P':[None]*20};R3=[None]*41;pv=0. # the maps between: every 3 hours from the newest reports on
        for i in range(0,H1+1,3):
            try:s=load(W+'fc_%03d.bin'%i)
            except Exception:break
            ld=TH+3+i-B0;j=(ld+12)//3;q=s['rain'];R3[j]=J(enc(np.maximum(tohalf((q-pv)/(4.5 if i==0 else 3)*fac),0)),62,(480,240));pv=q
            if j%2 and j<40:
                hh=(day(B0).hour+ld)%24;p=slp(s)+mem.at('p',ld,hh);t2=s['t2']-273.15+mem.at('t',ld,hh);u=onp(s['T'],s['lnps'],850,True)-273.15+mem.at('u',ld,hh);X3['T'][j//2]=J(lin(show(t2),-60,48),70);X3['U'][j//2]=J(lin(tohalf(u),-50,38),76,(360,180));X3['P'][j//2]=J(lin(tohalf(p),935,1065),88,(360,180))
        D['x']=X3;D['R3']=R3;s=None
        KK={}
        if LONG:twoweeks()
        if taught and PART=='world' and TH%12==3: # the same start without the lesson, for a fair test at the next runs
            C,inc=pk['c'],pk['n'];o2=1.5+B0+12-TH;run(C,TCL,EH(t),o2+12,'ct',12,inc=inc,off=o2)
            for h in(12,24):s=load(W+'ct_%03d.bin'%(h-12));KK[str(h)]=pack(q16({'p':dn(slp(s)),'t':dn(s['t2']-273.15),'u':dn(onp(s['T'],s['lnps'],850,True)-273.15)},{'p':.5,'t':.5,'u':.5}))
        log=log[-400:];D['obs']=cnt;D['season']=json.load(open(W+'season.json'))['src'] if os.path.exists(W+'season.json') else None;D['log']=log[-60:];D['learn']=mem.summary();say('memory:',{k:v for k,v in D['learn'].items() if k!='days'});D['made']=NOW.strftime('%Y-%m-%dT%H:%M:%SZ');s=json.dumps(D,separators=(',',':'));N=228000;parts=[s[i:i+N] for i in range(0,len(s),N)]
        for f in glob.glob(OUT+'*'):os.remove(f)
        for i,x in enumerate(parts):json.dump({'run':D['run'],'i':i,'s':x},open(OUT+'part%d.json'%i,'w'))
        json.dump({'run':D['run'],'an':D['an'],'parts':len(parts),'made':D['made'],'obs':cnt},open(OUT+'meta.json','w'))
        if TO:json.dump(TO,open(OUT+'tc.json','w'),separators=(',',':'))
        # ---- what the next run needs: a state old enough that late reports still get in ----
        nh,nx=old_[0],oc.keep({k:v.astype(float) for k,v in keepst['s'].items() if k in('u','v','T','q','lnps','ts','t2')});z={k:nx[k] for k in('u','v','T','lnps','ts','t2')};z['lq']=np.log(np.maximum(nx['q'],1e-7))
        im=lambda a:base64.b64encode(cv2.imencode('.png',np.where(np.isfinite(a),np.clip(np.round((np.nan_to_num(a)-200)/140*254+1),1,255),0).astype(np.uint8),[cv2.IMWRITE_PNG_COMPRESSION,9])[1].tobytes()).decode()
        cl=lambda x:[x[0],x[1],x[2],x[3],[[None if y is None or y!=y else y for y in l] for l in x[4]]]
        N2={'v':2,'ta':iso(TH),'h':nh,'seen':hf(NOW)-.1,'state':pack(q16(z,{'u':.05,'v':.05,'T':.03,'lnps':1.5e-5,'ts':.05,'t2':.05,'lq':.01})),'surf':{str(h):obs.pack(v) for h,v in tab.items() if h>=nh},'bal':{str(h):[cl(x) for x in v] for h,v in bal.items() if h>=nh},'sat':{'%s_%d_%d_%s'%k:im(a) for k,a in da.SAT.items() if k[0]=='T' and k[2]>=nh-30},'winds':winds.save(wt,wseen,nh) if wt else old.get('winds'),'log':log,'learn':mem.shelf() or mem.dump(),**({'score':old['score']} if old.get('score') else {}),**({'long':old['long']} if old.get('long') else {}),**({'season':json.load(open(W+'season.json'))} if os.path.exists(W+'season.json') else {'season':old['season']} if old.get('season') else {}),'models':json.load(open(W+'pages/models.json')) if os.path.exists(W+'pages/models.json') else old.get('models',{}),**({'why':old['why']} if old.get('why') else {}),**({'tc':TK} if TK else {}),'sbias':SB,'fc':keep+[{'g':oc.GID,**({'y':1} if CS else {}),'h':B0,'a':TH,'f':F,'c':CR,'k':KK}]}
        json.dump(N2,open(OUT+'state.json','w'),separators=(',',':'));say('pages: %d parts, %d KB; state %d KB'%(len(parts),len(s)//1024,os.path.getsize(OUT+'state.json')//1024))
    else:
        for f in glob.glob(OUT+'*'):os.remove(f)
        if LONG and PART=='us' and twoweeks(): # the 20 versions of the two weeks run beside the rest here, while the later days of Rapid are on their way
            json.dump({**{k:v for k,v in old.items() if k not in('state','surf','bal','sat','winds','log','models')},'learn':mem.shelf() or mem.dump()},open(OUT+'state.json','w'));import subprocess;subprocess.run(['pkill','-f','long.py'])
            if not os.environ.get('NOENS'):subprocess.Popen([sys.executable,'-W','ignore',W+'long.py','versions'],stdout=open(W+'ens.log','w'),stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True,cwd=W,env={**{k:v for k,v in os.environ.items() if k not in('GUIDE','CURD')},'OCRES':'85','AHEAD':'180'});say('the versions of the two weeks started')
    # ---- the 12-mile US model, inside this forecast, for the first 48 hours ----
    if PART=='alaska':
        import alaska;snap[TH]={k:v.astype(np.float32) for k,v in an.items()};old_=C=x=nx=None
        alaska.keep(an,TH,TC,EH(TH))
        alaska.run(alaska.States(snap,TH,lambda n:load(W+'fc_%03d.bin'%n)),TH,[MT,tab],bal,CD,OUT,iso(B0),iso(TH),NOW.strftime('%Y-%m-%dT%H:%M:%SZ'),say)
    if PART=='us':
        try:
            import us;tu=time.time();fl=lambda s:{k:v.astype(np.float32) for k,v in s.items()}
            class Lazy(dict): # global states read when they are needed: all of them would not fit in memory
                last={}
                def __getitem__(s,h):
                    if h not in s.last:
                        while len(s.last)>1:s.last.pop(next(iter(s.last)))
                        s.last[h]=snap[TH+h] if h<=0 else fl(load(W+'fc_%03d.bin'%(h-3)))
                    return s.last[h]
            snap[TH]=fl(an);ST=Lazy({h:0 for h in range(-6,124,3) if TH+h in snap or h>0 and os.path.exists(W+'fc_%03d.bin'%(h-3))});old_=C=x=nx=None
            E={};SM=None
            if not os.environ.get('NOSMOKE'):
                try:
                    import fires;F_=fires.fetch(TH,CD+'/fire',say);o_={}
                    try:
                        for q in json.load(open(W+'us_mem.json')):o_.update(q.get('s') or {})
                    except Exception as e:say('no smoke from the last run:',repr(e)[:80])
                    if F_ is not None:fires.write(W+'smoke.dat',F_,us,fires.unpack(o_,us),TH,say);SM=W+'smoke.out';E=dict(SMOKE=W+'smoke.dat',SMOUT=SM)
                except Exception as e:warn.append('smoke not worked out: '+repr(e)[:160])
            import rapid
            try:say('edges for the next Rapid runs %d KB'%(rapid.edges(type('Q',(dict,),{'__getitem__':lambda q,h:ST[h]})({h:0 for h in range(-3,58,3) if h in dict.keys(ST)}),TH,OUT+'edges.json',NOW.strftime('%Y-%m-%dT%H:%M:%SZ'))//1024));__import__('github').put('edges.json',OUT+'edges.json','edges')
            except Exception as e:warn.append('NOTE no edges for Rapid: '+repr(e)[:160])
            f=None
            try: # OLF-Rapid has worked out the first day at 3 miles: only the second day is left
                import rapid;E2={}
                if E.get('SMOKE') and F_ is not None:fires.write(W+'smoke2.dat',F_,us,None,TH,lambda *a:None);E2={'SMOKE':W+'smoke2.dat'}
                try: # the run of the hour before goes on to 48 hours and hands both days on when it is through, at about 20 to 25 minutes past this run's start
                    if rapid.LIVE48 and not os.environ.get('NOLATE'):
                        T48=int(os.environ.get('T48') or rapid.before(NOW));wt_=float(os.environ.get('LATE',3300))-(time.time()-t0)
                        if rapid.take(2,T48,wait=max(0,wt_),log=say) and rapid.take(1,T48,wait=30,log=say):[os.replace(W+'rends_%s.json'%a,W+'rend_%s.json'%a) if not os.path.exists(W+'rend_%s.json'%a) or json.load(open(W+'rend_%s.json'%a))['T']!=T48 else None for a in 'wme']
                except Exception as e:warn.append('the 48 hours of Rapid were not fetched: '+repr(e)[:160])
                f=rapid.long_us(us,ST,TH,CD,say,hours=int(os.environ.get('USH',48)),env=E2)
                if os.path.exists(W+'smoke_now.raw') and not os.environ.get('NOSMOKE'):SM=W+'smoke_now.raw'
            except Exception as e:f=None;warn.append('the first day is not from Rapid, all 48 hours at 6 miles: '+repr(e)[:260]);say('NOTE',warn[-1])
            if f is None:f=us.run(ST,TH,[MT,tab],hours=int(os.environ.get('USH',48)),balloons=bal,cache=CD,log=say,env=E)
            if SM and os.path.exists(SM):
                try:json.dump(fires.pack(SM,TH,us),open(OUT+'smoke.json','w'));os.remove(SM);say('smoke: highest near the ground now %.0f, in 24 hours %.0f; kept for the next run %d KB'%(f['smoke'][0].max(),f['smoke'][min(24,len(f['smoke'])-1)].max(),os.path.getsize(OUT+'smoke.json')//1024))
                except Exception as e:warn.append('smoke not kept: '+repr(e)[:120])
            try: # lessons of Rapid in the second day
                if f.get('rapid') and not os.environ.get('NOLES'):
                    o_={}
                    try:
                        for q in json.load(open(W+'us_mem.json')):o_=q.get('d2') or o_
                    except Exception as e:say('no lessons of the second day yet:',repr(e)[:80])
                    json.dump(rapid.second(f,us,TH,MT,o_,log=say),open(OUT+'d2.json','w'),separators=(',',':'))
            except Exception as e:warn.append('lessons of Rapid not used in the second day: '+repr(e)[:200])
            f2=f
            if TWO_ and f.get('rapid2') and int(os.environ.get('USH',48))==48 and not os.environ.get('NOMORE'):
                try:f=rapid.more(us,ST,TH,CD,f,log=say,wait=lambda k:max(0,float(os.environ.get('LATE5',9300))-(time.time()-t0)))
                except Exception as e:warn.append('days 3 to 5 of Rapid not used: '+repr(e)[:260])
            us.export(f,OUT+'us.json',run=iso(B0),an=iso(TH),made=NOW.strftime('%Y-%m-%dT%H:%M:%SZ'))
            f=f2 # the soundings cover the first two days
            try:say('soundings',us.soundings(f,OUT,iso(B0),iso(TH),NOW.strftime('%Y-%m-%dT%H:%M:%SZ'))//1024,'KB')
            except Exception as e:warn.append('no soundings: '+repr(e)[:160])
            say('US model %.0f s'%(time.time()-tu),'stopped at hour %s'%f['stopped'] if f['stopped'] else '',os.path.getsize(OUT+'us.json')//1024,'KB')
        except Exception as e:
            warn.append('US model not used: '+repr(e)[:200])
            if os.path.exists(OUT+'us.json'):os.remove(OUT+'us.json')
        if TO and TK: # hurricanes: the same fine model in a box around each strong storm
            try:
                import tcbox;tr={p['id']:{t[0]:(t[1],t[2]) for t in p['T']} for p in TK['pend'] if p['T'][0][0]==TH};bx=tcbox.run(TS,tr,ST,TH,CD,say)
                for q in TO['storms']:
                    if q['id'] in bx:
                        b=bx[q['id']];b['made']=TO['made'];b['t0']=iso(TH);s=json.dumps(b,separators=(',',':'))
                        if len(s)>245000:b['pic']=[x if i%2==0 else None for i,x in enumerate(b['pic'])];s=json.dumps(b,separators=(',',':'))
                        open(OUT+'tcb_%s.json'%q['id'],'w').write(s);q['box']=b['track']
                json.dump({'made':TO['made'],'boxes':{k:b['track'] for k,b in bx.items()}},open(OUT+'tcbi.json','w'),separators=(',',':'))
            except Exception as e:warn.append('hurricane grid not used: '+repr(e)[:200])
    q=tohalf(slp(an));i=np.argmin(np.where(np.abs(da.la5)[:,None]<70,q,2000));say('deepest low now %.0f mb near %.0fN %.0fE'%(q.flat[i],da.la5[i//720],da.lo5[i%720]));[say('NOTE',w) for w in warn[:12]]
    for f in glob.glob(W+'*.bin'):
        if not __import__('re').match(r'((in|inc|st|sv)_)?le\d|cur_|ak_',os.path.basename(f)):os.remove(f) # the versions of the two weeks may still be running
    say('OK',iso(TH),cnt,'%.0f s'%(time.time()-t0))
def thin(R,full,days,per): # which runs to let go: all of the last 'full' days stay, then 'per' a day back to 'days' days. R: oldest first -> (gone, kept)
    ti=lambda x:dt.datetime.strptime(x['made'][:19],'%Y-%m-%dT%H:%M:%S');R=sorted(R,key=ti)
    if not R:return [],[]
    n=ti(R[-1]);kept=[];have={}
    for x in R[::-1]:
        a=(n-ti(x)).total_seconds()/86400;b=int(ti(x).timestamp()//(86400/per))
        if a<=full-.02 or a<days and b not in have:kept.append(x)
        if a>full-.02:have.setdefault(b,1)
    return [x for x in R if x not in kept],[x for x in R if x in kept]
def asfile(r,pre,part): # a finished run that is only looked back at: one file beside the page instead of pieces in its database, which holds 100 MB at most and was 90 % full on 1 Jan 2027. r: its entry in the list, pre: name, part: the pieces -> the entry for publish_files
    t=''.join(json.load(open(W+'out/'+part%i))['s'] for i in range(r['parts']));json.loads(t);os.makedirs(W+'out/old',exist_ok=True);n='old/%s_%s.json'%(pre,r['id']);open(W+'out/'+n,'w').write(t);r['f']=1;return {'as':n,'path':W+'out/'+n}
def letgo(gone,pre,db): # runs that are too old: -> files to take away, records to delete
    return ['old/%s_%s.json'%(pre,x['id']) for x in gone if x.get('f')],[{'op':'delete','path':'arch/%s%s_%d'%(db,x['id'],i),'ifVersion':1} for x in gone if not x.get('f') for i in range(x['parts'])]
def writes(f,g=None,x3=None): # f: saved answer of db_list on the collection "core". Prints the files argument for db_write_files.
    V={}
    if f!='none':
        for l in open(f):
            try:d=json.loads(l)
            except Exception:continue
            if 'id' in d:V[d['id']]=d
    m=json.load(open(W+'out/meta.json'));m['done']=in_();cur=(V.get('meta') or {}).get('data') or {};slot='b' if cur.get('slot')=='a' else 'a';m['slot']=slot
    if cur.get('slot') in('a','b') and cur.get('made')!=m['made']:m['prev']={k:cur.get(k) for k in('run','an','made','parts','slot')} # the run before stays readable in the other set of records
    json.dump(m,open(W+'out/meta_%s.json'%slot,'w'))
    e=lambda path,file:{'op':'set','path':'core/'+path,'file_path':W+'out/'+file,**({'ifVersion':V[path]['version']} if path in V else {})}
    L=[e('%s%d'%(slot,i),'part%d.json'%i) for i in range(m['parts'])];C=[L[i:i+4] for i in range(0,len(L),4)];end=[e('meta','meta_%s.json'%slot)];old=[]
    if os.path.exists(W+'out/arch.json'): # the finished forecast of this run, for the list of older runs: a week of them is kept
        r={**json.load(open(W+'out/arch.json')),'done':m['done']};R=[x for x in ((V.get('runs') or {}).get('data') or {}).get('runs',[]) if x['id']!=r['id']]+[r];R.sort(key=lambda x:x['made']);gone,R=thin(R,3,7,1);PF=[] if os.environ.get('NOFILES') else [asfile(r,'run','arch%d.json')]
        Q=[{'op':'set','path':'arch/%s_%d'%(r['id'],i),'file_path':W+'out/arch%d.json'%i} for i in range(0 if PF else r['parts'])];C+=[Q[i:i+3] for i in range(0,len(Q),3)];json.dump({'runs':R},open(W+'out/runs_%s.json'%slot,'w'));end.append(e('runs','runs_%s.json'%slot));rm_,old=letgo(gone[:6],'run','');print('PAGE FILES files: %s remove: %s'%(json.dumps(PF),json.dumps(rm_))) if PF or rm_ else None
        json.dump({'runs':gone[6:]+R},open(W+'out/runs_%s.json'%slot,'w'))
    if os.path.exists(W+'out/score.json'):end.append(e('score','score.json'))
    if os.path.exists(W+'out/seen.json'): # what really happened, every 12 hours, to look back at the two-week forecasts
        x=json.load(open(W+'out/seen.json'));I={'runs':[],'seen':[],**((V.get('lruns') or {}).get('data') or {})}
        if x['v'] not in I['seen']:I['seen'].append(x['v']);C.append([{'op':'set','path':'arch/S'+x['v'][:13].translate(str.maketrans('','','-T')),'file_path':W+'out/seen.json'}]);g2=I['seen'][:-SEEN];I['seen']=I['seen'][-SEEN:];old+=[{'op':'delete','path':'arch/S'+v[:13].translate(str.maketrans('','','-T')),'ifVersion':1} for v in g2];json.dump(I,open(W+'out/lruns_%s.json'%slot,'w'));end.append(e('lruns','lruns_%s.json'%slot))
    if g and os.path.exists(W+'out/us.json'): # g: saved answer of db_list on the collection "us"
        U={}
        if g!='none':
            for l in open(g):
                try:d=json.loads(l)
                except Exception:continue
                if 'id' in d:U[d['id']]=d
        t=open(W+'out/us.json').read();u=json.loads(t);su='b' if ((U.get('meta') or {}).get('data') or {}).get('slot')=='a' else 'a';N=228000;P=[t[i:i+N] for i in range(0,len(t),N)];o=lambda p,f:{'op':'set','path':'us/'+p,'file_path':W+'out/'+f,**({'ifVersion':U[p]['version']} if p in U else {})};X=[]
        for i,x in enumerate(P):json.dump({'run':u['run'],'i':i,'s':x},open(W+'out/us_%d.json'%i,'w'));X.append(o('%s%d'%(su,i),'us_%d.json'%i))
        json.dump({'run':u['run'],'an':u['an'],'made':m['made'],'parts':len(P),'slot':su},open(W+'out/usmeta_%s.json'%su,'w'));C+=[X[i:i+4] for i in range(0,len(X),4)];end.append(o('meta','usmeta_%s.json'%su))
        if os.path.exists(W+'out/sndmeta.json'): # the air columns for the page's soundings: new documents each run, the ones of the run before are removed at the end
            q=json.load(open(W+'out/sndmeta.json'));was=(U.get('snd') or {}).get('data') or {};X=[];z=0
            if q['id']!=was.get('id'):
                for i in range(q['hours']):
                    f1=W+'out/snd%d.json'%i;b=os.path.getsize(f1)
                    if not X or z+b>900000 or len(X)>7:X=[];C.append(X);z=0
                    X.append({'op':'set','path':'arch/P%s_%d'%(q['id'],i),'file_path':f1});z+=b
                end.append(o('snd','sndmeta.json'));old+=[{'op':'delete','path':'arch/P%s_%d'%(was['id'],i),'ifVersion':1} for i in range(was['hours'])] if was.get('id') else []
    if os.path.exists(W+'out/tc.json'):end.append(e('tc','tc.json'))
    # the list of hourly reports that a finished run has used. Only reports on it may be removed, and only after 10 days
    now=dt.datetime.now(dt.timezone.utc);day=lambda n:(now-dt.timedelta(days=n)).strftime('%Y%m%d%H');ids=set(((V.get('used') or {}).get('data') or {}).get('ids',[]))
    def rows(p):
        for l in open(p) if p and p!='none' and os.path.exists(p) else []:
            try:d=json.loads(l)
            except Exception:continue
            if re.fullmatch(r'20\d{8}',str(d.get('id',''))):yield d
    past=[d for d in rows(x3) if d['id']<day(OBSDAYS) and d['id'] in ids]
    if past: # first into the library on GitHub (branch "reports"); only what is safely there is taken off the page
        try:import github;safe=github.library(past)
        except Exception as x:safe=set();print('NOTE old reports stay on the page, the library did not take them:',repr(x)[:200])
        old+=[{'op':'delete','path':'obs/'+d['id'],'ifVersion':d['version']} for d in past if d['id'] in safe]
    ids|={d['id'] for d in rows(W+'in/obs.txt') if d['id']<=re.sub(r'\D','',m['an'])[:10]};json.dump({'ids':sorted(i for i in ids if i>=day(2*OBSDAYS))},open(W+'out/used_%s.json'%slot,'w'));end.append(e('used','used_%s.json'%slot))
    for i,c in enumerate(C):print('CALL',i+1,json.dumps(c))
    print('LAST CALL',json.dumps(end))
    if old:print('THEN, with db_write, ops:',json.dumps(old))
def long_rapids(U,n=3): # the runs of OLF-Rapid that went on past their first day (every 4 hours), for the page: one file a run beside it, kept for 3 days. Taken from the copy on GitHub. -> files to add, files to take away, the new list
    import github;old=((U.get('rold') or {}).get('data') or {}).get('runs',[]);age=lambda x:(dt.datetime.now(dt.timezone.utc).replace(tzinfo=None)-dt.datetime.strptime(x['t0'][:19],'%Y-%m-%dT%H:%M:%S')).total_seconds()/86400
    p=W+'out/rh_list.json';github.one('data/us/rarch.json',p);A=json.load(open(p));T=lambda k,back:{(dt.datetime.strptime(h['t0'][:19],'%Y-%m-%dT%H:%M:%S')-dt.timedelta(hours=back)).strftime('%Y-%m-%dT%H:%M:%SZ'):h for h in A.get(k) or []}
    R1={a:T(a,0) for a in 'wme'};R2={a:T(a+'2',24) for a in 'wme'};L=sorted(set.intersection(*(set(x) for x in [*R1.values(),*R2.values()])),reverse=True);files=[];new=[];os.makedirs(W+'out/old',exist_ok=True)
    def run(h):
        q=[json.loads(github.git('cat-file','blob','refs/remotes/origin/%s:data/arch/%s_%d.json'%(github.BR,h['id'],i),t=120)) for i in range(h['parts'])];assert all(x['made']==h['made'] for x in q),'pieces of another run';return json.loads(''.join(x['s'] for x in q))
    for t in L:
        m='.'.join(R2[a][t]['id'] for a in 'wme')
        if len(files)>=n or age({'t0':t})>3 or any(x['t0']==t and x.get('m')==m for x in old):continue
        try:o={'t0':t,'R':[run(R1[a][t]) for a in 'wme'],'R2':[run(R2[a][t]) for a in 'wme']}
        except Exception as e:print('NOTE long Rapid run of',t,'not kept:',repr(e)[:160]);continue
        f='old/x_%s.json'%t[:13].translate(str.maketrans('','','-:T'));json.dump(o,open(W+'out/'+f,'w'),separators=(',',':'));files.append({'as':f,'path':W+'out/'+f});new.append({'t0':t,'f':f,'to':min(int(R2[a][t].get('to') or 48) for a in 'wme'),'m':m})
    G={x['t0']:x for x in old+new};K=sorted((x for x in G.values() if age(x)<=3.05),key=lambda x:x['t0'],reverse=True)[:19];return files,[x['f'] for x in old if x['f'] not in {y['f'] for y in K}],K
def uswrites(f,g): # what the US machine saves. f, g: saved answers of db_list on "core" and "us". Prints the files arguments, as writes() does
    def rd(p):
        o={}
        for l in open(p) if p!='none' else []:
            try:d=json.loads(l)
            except Exception:continue
            if 'id' in d:o[d['id']]=d
        return o
    V,U=rd(f),rd(g);t=open(W+'out/us.json').read();u=json.loads(t);su='b' if ((U.get('meta') or {}).get('data') or {}).get('slot')=='a' else 'a';N=228000;P=[t[i:i+N] for i in range(0,len(t),N)];o=lambda p,f:{'op':'set','path':'us/'+p,'file_path':W+'out/'+f,**({'ifVersion':U[p]['version']} if p in U else {})};e=lambda path,file:{'op':'set','path':'core/'+path,'file_path':W+'out/'+file,**({'ifVersion':V[path]['version']} if path in V else {})};X=[];C=[];end=[];old=[]
    for i,x in enumerate(P):json.dump({'run':u['run'],'i':i,'s':x},open(W+'out/us_%d.json'%i,'w'));X.append(o('%s%d'%(su,i),'us_%d.json'%i))
    json.dump({'run':u['run'],'an':u['an'],'made':u['made'],'done':in_(),'parts':len(P),'slot':su},open(W+'out/usmeta_%s.json'%su,'w'));C+=[X[i:i+4] for i in range(0,len(X),4)];end.append(o('meta','usmeta_%s.json'%su))
    try: # the detailed US maps of this run, as files beside the page: the runs of the last 3 days, and the 3-mile maps for the last two
        i_='%s'%u['made'][:16].translate(str.maketrans('','','-:T'));os.makedirs(W+'out/old',exist_ok=True);open(W+'out/old/us_%s.json'%i_,'w').write(t);RR=[]
        def pc(m,k): # a piece of a Rapid run: they lie in a collection of their own, the copy on GitHub is the short way to them
            try:import github;f=W+'out/rh_piece.json';github.one('data/arch/%s_%d.json'%(m['id'],k),f);return json.load(open(f))
            except Exception as x:print('NOTE piece of Rapid not read:',repr(x)[:120]);return {}
        for a in'wme':
            m=(U.get('rmeta_'+a) or {}).get('data') or {};p=[pc(m,k) for k in range(m.get('parts',0))] if m.get('id') else []
            if p and all(z.get('made')==m['made'] for z in p) and -3<=(dt.datetime.strptime(u['an'][:19],'%Y-%m-%dT%H:%M:%S')-dt.datetime.strptime(m['t0'][:19],'%Y-%m-%dT%H:%M:%S')).total_seconds()/3600<=6:RR.append(json.loads(''.join(z['s'] for z in p)))
        files=[{'as':'old/us_%s.json'%i_,'path':W+'out/old/us_%s.json'%i_}]
        if RR:json.dump(RR,open(W+'out/old/r_%s.json'%i_,'w'),separators=(',',':'));files.append({'as':'old/r_%s.json'%i_,'path':W+'out/old/r_%s.json'%i_})
        I=[x for x in ((U.get('uruns') or {}).get('data') or {}).get('runs',[]) if x['id']!=i_]+[{'id':i_,'an':u['an'],'run':u['run'],'made':u['made'],'done':in_(),'r':int(bool(RR))}];rm=['old/us_%s.json'%x['id'] for x in I[:-18]]+['old/r_%s.json'%x['id'] for x in I[:-2] if x.get('r')];I=I[-18:]
        for x in I[:-2]:x['r']=0
        json.dump({'runs':I},open(W+'out/uruns.json','w'));end.append(o('uruns','uruns.json'))
        try:fx,rx,K=long_rapids(U);json.dump({'runs':K},open(W+'out/rold.json','w'));end.append(o('rold','rold.json'));files+=fx;rm+=rx
        except Exception as x:print('NOTE the longer Rapid runs were not kept beside the page:',repr(x)[:200])
        print('PAGE FILES files:',json.dumps(files),'remove:',json.dumps(rm))
    except Exception as x:print('NOTE detailed maps of this run not kept:',repr(x)[:200])
    if os.path.exists(W+'out/sndmeta.json'):
        q=json.load(open(W+'out/sndmeta.json'));was=(U.get('snd') or {}).get('data') or {};X=[];z=0
        if q['id']!=was.get('id'):
            for i in range(q['hours']):
                f1=W+'out/snd%d.json'%i;b=os.path.getsize(f1)
                if not X or z+b>900000 or len(X)>7:X=[];C.append(X);z=0
                X.append({'op':'set','path':'arch/P%s_%d'%(q['id'],i),'file_path':f1});z+=b
            end.append(o('snd','sndmeta.json'));pv=was.pop('prev',None) or {} # the soundings of the run before stay until the next run: the page shows them while the other parts of a new run are not in
            old+=[{'op':'delete','path':'arch/P%s_%d'%(pv['id'],i),'ifVersion':1} for i in range(pv['hours'])] if pv.get('id') and pv['id'] not in(was.get('id'),q['id']) else []
            if was.get('id'):q['prev']=was;json.dump(q,open(W+'out/sndmeta.json','w'))
    bx=[os.path.basename(f)[:-5] for f in glob.glob(W+'out/tcb_*.json')];C+=[[e(b,b+'.json') for b in bx[i:i+3]] for i in range(0,len(bx),3)];old+=[{'op':'delete','path':'core/'+k,'ifVersion':V[k]['version']} for k in V if k.startswith('tcb_') and k not in bx]
    if not os.path.exists(W+'out/tcbi.json'):json.dump({'made':u['made'],'boxes':{}},open(W+'out/tcbi.json','w'))
    end.append(e('tcbi','tcbi.json'))
    for i,c in enumerate(C):print('CALL',i+1,json.dumps(c))
    print('LAST CALL',json.dumps(end))
    if old:print('THEN, with db_write, ops:',json.dumps(old))
def akwrites(g): # what the Alaska machine saves: its maps as a file beside the page (the runs of three days), and their list. g: saved answer of db_list on "us"
    U={}
    for l in open(g) if g!='none' else []:
        try:d=json.loads(l);U[d['id']]=d
        except Exception:pass
    t=open(W+'out/ak.json').read();u=json.loads(t);i_=u['made'][:16].translate(str.maketrans('','','-:T'));os.makedirs(W+'out/old',exist_ok=True);open(W+'out/old/ak_%s.json'%i_,'w').write(t)
    I=[x for x in ((U.get('ak') or {}).get('data') or {}).get('runs',[]) if x['id']!=i_]+[{'id':i_,'an':u['an'],'run':u['run'],'made':u['made'],'done':in_()}];rm=['old/ak_%s.json'%x['id'] for x in I[:-18]];json.dump({'runs':I[-18:]},open(W+'out/akruns.json','w'))
    print('PAGE FILES files:',json.dumps([{'as':'old/ak_%s.json'%i_,'path':W+'out/old/ak_%s.json'%i_}]),'remove:',json.dumps(rm));print('LAST CALL',json.dumps([{'op':'set','path':'us/ak','file_path':W+'out/akruns.json',**({'ifVersion':U['ak']['version']} if 'ak' in U else {})}]))
def longwrites(f): # the two weeks, saved after the rest. f: saved answer of db_list on "core", listed again now
    V={}
    if f!='none':
        for l in open(f):
            try:d=json.loads(l)
            except Exception:continue
            if 'id' in d:V[d['id']]=d
    l=json.load(open(W+'out/longmeta.json'));sl='b' if ((V.get('long') or {}).get('data') or {}).get('slot')=='a' else 'a';p=(V.get('long') or {}).get('data') or {};json.dump({**l,'done':in_(),'slot':sl,**({'prev':{k:p[k] for k in('run','made','parts','mparts','n','days','slot') if k in p}} if p.get('slot') else {})},open(W+'out/longmeta_%s.json'%sl,'w'));e=lambda path,file:{'op':'set','path':'core/'+path,'file_path':W+'out/'+file,**({'ifVersion':V[path]['version']} if path in V else {})}
    X=[e('l%s%d'%(sl,i),'long%d.json'%i) for i in range(l['parts'])]+[e('m%s%d'%(sl,i),'longmap%d.json'%i) for i in range(l.get('mparts',0))]
    for i in range(0,len(X),4):print('CALL',i//4+1,json.dumps(X[i:i+4]))
    end=[e('long','longmeta_%s.json'%sl)];old=[]
    if os.path.exists(W+'out/longkeep.json'):
        r=json.load(open(W+'out/longkeep.json'));I={'runs':[],'seen':[],**((V.get('lruns') or {}).get('data') or {})};R=[x for x in I['runs'] if x['id']!=r['id']]+[r];gone,I['runs']=thin(R,4/6,9,1);PF=[] if os.environ.get('NOFILES') else [asfile(r,'L','longkeep%d.json')];json.dump(I,open(W+'out/lruns_%s.json'%sl,'w'));K=[{'op':'set','path':'arch/L%s_%d'%(r['id'],i),'file_path':W+'out/longkeep%d.json'%i} for i in range(0 if PF else r['parts'])];[print('CALL',10+i//4,json.dumps(K[i:i+4])) for i in range(0,len(K),4)];end.append(e('lruns','lruns_%s.json'%sl));rm_,old=letgo(gone,'L','L');print('PAGE FILES files: %s remove: %s'%(json.dumps(PF),json.dumps(rm_))) if PF or rm_ else None
    print('LAST CALL',json.dumps(end))
    if old:print('THEN, with db_write, ops:',json.dumps(old))
in_=lambda:dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ') # when a run is in: the page tells from it how long runs take
OBSDAYS=10;SEEN=70 # maps of what happened: 35 days
if __name__=='__main__':
    if sys.argv[1:2] in(['writes'],['longwrites'],['uswrites'],['akwrites']): # what they list also goes to GitHub, see github.py
        try:import github;print=github.tee
        except Exception as e:print('NOTE no github.py:',repr(e)[:80])
    if sys.argv[1:2]==['writes']:writes(*sys.argv[2:5])
    elif sys.argv[1:2]==['longwrites']:longwrites(sys.argv[2])
    elif sys.argv[1:2]==['uswrites']:uswrites(*sys.argv[2:4])
    elif sys.argv[1:2]==['akwrites']:akwrites(sys.argv[2])
    else:main()
