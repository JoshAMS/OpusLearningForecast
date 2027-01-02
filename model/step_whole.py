"""Opus Core, one run: python3 step.py run | writes LISTFILE (or none)
Fetches the newest shared weather reports by itself, corrects the running state with them, makes the forecast, checks earlier forecasts and learns.
Everything it needs is in this folder; ./in may hold obs* (saved radar and station reports from the page), results come out in ./out."""
import sys,os,json,time,datetime as dt,re,base64,io,glob,math
H0=dt.datetime(1970,1,1);NOW=dt.datetime.now(dt.timezone.utc).replace(tzinfo=None);W=os.path.dirname(os.path.abspath(__file__))+'/'
if os.environ.get('NOW'):NOW=dt.datetime.strptime(os.environ['NOW'],'%Y%m%d%H%M')
hf=lambda d:(d-H0).total_seconds()/3600;day=lambda h:H0+dt.timedelta(hours=h);iso=lambda h:day(h).strftime('%Y-%m-%dT%H:%M:%SZ')
TH=int((hf(NOW)-70/60)//3*3);B0=TH//6*6 # TH: time of the newest map; B0: first hour of the pages' 6-hour steps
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
def main():
    import numpy as np,cv2,warnings;warnings.filterwarnings('ignore');import oc,da,oi,obs,dec,learn,winds,metar;from oc import S,LA,LO,CO,L,TCL,ZH,half,tohalf,onp,slp,zp,run,load,qsat,SF,G,KAP
    I,OUT=W+'in/',W+'out/';os.makedirs(OUT,exist_ok=True);os.makedirs(I,exist_ok=True);warn=[];say=lambda *a:print(*a,flush=True);t0=time.time();say('newest map time',iso(TH))
    old=json.load(open(W+'state.json'))
    if old['ta']==iso(TH):say('ALREADY DONE: stop here.');return
    import why;fresh=not old.get('why');CS=why.settings(old,oc.RES);os.environ.update(CS);say('settings learned from the search for causes:',CS or 'none, the usual ones') # used by every run of the model below
    q16=oc.squeeze;pack=lambda b:base64.b64encode(b).decode();unz=lambda s:oc.unsqueeze(base64.b64decode(s))
    C=unz(old['state']);C['q']=np.exp(C.pop('lq'));C0=C;C=oc.regrid(C);t=old['h'];say('running state is from',iso(t))
    # ---- newest reports ----
    tab={int(k):obs.unpack(v) for k,v in old['surf'].items()};bal={int(k):v for k,v in old['bal'].items()};R=obs.fetch(os.environ.get('CACHE') or W+'dl',max(old['seen'],hf(NOW)-47),hf(NOW),lambda *a:say(*a));nb=obs.balloons(R['rs']);ns=obs.surface(R['sy'],R['sh'])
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
    try:import polar;SND=polar.fetch(t,TH+1.6,CD+'/snd',say);SB=dict(old.get('sbias') or {})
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
    if os.environ.get('NOSND'):SND=None
    EH=lambda h:hf(day(h))-hf(day(h).replace(month=1,day=1,hour=0,minute=0))
    try:why.dump(C0,t,TH,tab,bal,rad,None,oc,EH(t)) # for the search for causes after this run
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
    LONG=os.environ.get('LONG','1')!='0';lately=oc.Shelf('late');inct=np.zeros((L,)+LA.shape,np.float32);snap=oc.Shelf('snap');old_=None;keepst=oc.Shelf('old');an=None;t1=time.time();cnt={'sat':0,'stations':0,'marine':0,'balloons':0,'winds':0}
    while True:
        ta=int(round(t+1.5));last=ta>=TH;h=tab.get(ta);b=bal.get(ta);h=h if h is not None and len(h)>300 else None;b=b if b and len(b)>=20 else None;inc=None;
        if old_ is None or t<=TH-13:keepst['s']=C;old_=(t,) # the state the next run starts from: old enough that late reports still get in
        if h is not None or b or last or wt.get(ta) is not None:
            run(C,TCL,EH(t),1.5,'cy',1.5,off=1.5);bg=load(W+'cy_000.bin');w=wt.get(ta);an,msg=oi.analyse(bg,ta,b,h,winds=w,snd=SND,bias=SB);say(iso(ta),msg[:1500]);inc={k:an[k]-bg[k] for k in('u','v','T','q','lnps','ts')};
            
            if LONG:
                lately[ta]={k:inc[k] for k in('u','v','T','q','lnps')}
                if len(lately)>5:lately.drop(min(lately))
           
            if ta in(B0-12,B0-6,B0,TH-6,TH-3,TH):snap[ta]={k:v.astype(np.float32) for k,v in an.items()}
            if ta>TH-12:inct+=inc['T'];cnt['balloons']+=len(b or []);cnt['winds']+=0 if w is None else len(w)
            if h is not None:cnt['stations']=int((h[:,6]==1).sum());cnt['marine']=int((h[:,6]==0).sum())
            assert np.isfinite(an['T']).all() and 176<an['T'].min() and an['T'].max()<330,('analysis out of range',an['T'].min(),an['T'].max())
        if last:break
        run(C,TCL,EH(t),3,'cy',3,inc=inc,off=3);C=load(W+'cy_000.bin');t+=3
    cnt['sat']=sum(int(o.sum()) for v,o in da.swath(TH).values());say('cycle took %.0f s'%(time.time()-t1));p=slp(an);m=np.abs(LA)<75;assert 920<p[m].min() and p[m].max()<1090,('pressure out of range',p[m].min(),p[m].max())
    # ---- the fine US model first: what it sees over the United States now goes into the global start ----
    first=None
    if not os.environ.get('NOFIRST'):
        try:
            import us;tu=time.time();f4=lambda s:{k:v.astype(np.float32) for k,v in s.items()};X0={h:f4(snap[TH+h]) for h in(-6,-3,0) if TH+h in snap}
            if len(X0)<2:raise RuntimeError('too few analyses')
            m=us.run(X0,TH,[MT,tab],hours=0,balloons=bal,cache=CD,log=lambda x:None);a2=us.into(an,m,share=float(os.environ.get('SHARE',.35)),log=say);assert np.isfinite(a2['T']).all() and np.abs(a2['T']-an['T']).max()<8;an=a2;inc={k:an[k]-bg[k] for k in('u','v','T','q','lnps','ts')};snap[TH]={k:v.astype(np.float32) for k,v in an.items()};first=1;say('US first %.0f s'%(time.time()-tu))
        except Exception as e:warn.append('fine US picture not put into the global start: '+repr(e)[:160])
        m=X0=a2=None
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
    H1=B0+108-TH-3;tf=time.time();import pickle,gc
    pk=oc.Shelf('an');pk['a']=an;pk['i']={'x':inct};C=dict(C);inc=dict(inc);an=inct=bg=None;SND=None;da.SAT.clear() if 0 else None;gc.collect();rss=lambda:int(open('/proc/self/statm').read().split()[1])//256;m0=rss();__import__('ctypes').CDLL('libc.so.6').malloc_trim(0);say('memory before the big run',m0,rss(),'MB')
    if os.environ.get('MEMTEST'):
        for o in sorted((x for x in gc.get_objects() if isinstance(x,(dict,list,tuple))),key=lambda x:-sum(v.nbytes for v in (x.values() if isinstance(x,dict) else x) if isinstance(v,np.ndarray)))[:14]:say(type(o).__name__,sum(v.nbytes for v in (o.values() if isinstance(o,dict) else o) if isinstance(v,np.ndarray))>>20,'MB',str(list(o)[:6] if isinstance(o,dict) else len(o))[:90])
        return
    # # out of the way of the big run
    if os.environ.get('COARSE'):run(C,TC,EH(t),4.5+H1,'fc',3,inc=inc,off=4.5)
    else:oc.run_hi(C,np.asarray(TC,np.float32),EH(t),4.5+H1,'fc',3,inc=inc,off=4.5,free=True)
    C=inc=None;an=pk['a'];inct=pk['i']['x'];fr=lambda k:load(W+'fc_%03d.bin'%(B0+(k-2)*6-TH-3)) if k>2 else (snap.get(B0-12+6*k) or snap[min(snap)] if snap else an) if k<2 else snap.get(B0) or an # one at a time: all together would need 2 GB
    for k in(10,20):x=fr(k);assert np.isfinite(x['T']).all() and np.hypot(x['u'],x['v']).max()<170,'forecast ran away'
    say('forecast took %.0f s'%(time.time()-tf))
    TK=old.get('tc');TO=None
    if TS is not None:
        try:tt=time.time();TO,TK=tropics.forecast(TS,an,lambda h:load(W+'fc_%03d.bin'%(h-TH-3)),TH,B0+108,oc,NOW.strftime('%Y-%m-%dT%H:%M:%SZ'),iso(B0),TK,say);say('storms followed: %d, %.0f s'%(len(TS),time.time()-tt))
        except Exception as e:warn.append('tropical cyclones not followed: '+repr(e)[:200])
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
    if LONG: # what the two-week forecast (long.py) starts from
        try:
            os.makedirs(W+'long_in',exist_ok=True);n1=B0+108-TH-3;b=dict(b0=B0,h=TH-B0,made=NOW.strftime('%Y-%m-%dT%H:%M:%SZ'));q={k:v.astype(np.float32) for k,v in an.items() if k in('u','v','T','q','lnps','ts','t2')}
            if 't2' not in q:q['t2']=bg['t2'].astype(np.float32)
            np.savez(W+'long_in/start.npz',ni=len(lately),**q,**b,**{'i%d_%s'%(j,k):v for j,x in enumerate(lately[a] for a in sorted(lately)) for k,v in x.items()})
            one=lambda a:a.reshape(180,2,360,2).mean((1,3)).astype(np.float32);N={'h':[],'T':[],'R':[],'P':[]}
            for i in range(0,n1+1,3):
                s=load(W+'fc_%03d.bin'%i);ld=TH+3+i-B0;N['h'].append(ld);N['T'].append(one(show(s['t2']-273.15+mem.at('t',max(ld,0),(day(B0).hour+ld)%24))));N['R'].append(one(tohalf(s['rain'])));N['P'].append(one(tohalf(slp(s))))
            np.savez(W+'long_in/near.npz',b0=B0,made=b['made'],**N);np.savez(W+'long_in/day5.npz',b0=B0,h=108,**{k:s[k].astype(np.float32) for k in('u','v','T','q','lnps','ts','t2')});N=q=None
        except Exception as e:warn.append('no start for the two weeks: '+repr(e)[:200])
    if taught and (TH%12==3 or False): # the same start without the lesson, for a fair test at the next runs
        o2=1.5+B0+12-TH;run(C,TCL,EH(t),o2+12,'ct',12,inc=inc,off=o2)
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
    N2={'v':2,'ta':iso(TH),'h':nh,'seen':hf(NOW)-.1,'state':pack(q16(z,{'u':.05,'v':.05,'T':.03,'lnps':1.5e-5,'ts':.05,'t2':.05,'lq':.01})),'surf':{str(h):obs.pack(v) for h,v in tab.items() if h>=nh},'bal':{str(h):[cl(x) for x in v] for h,v in bal.items() if h>=nh},'sat':{'%s_%d_%d_%s'%k:im(a) for k,a in da.SAT.items() if k[0]=='T' and k[2]>=nh-30},'winds':winds.save(wt,wseen,nh) if wt else old.get('winds'),'log':log,'learn':mem.dump(),**({'score':old['score']} if old.get('score') else {}),**({'long':old['long']} if old.get('long') else {}),**({'season':json.load(open(W+'season.json'))} if os.path.exists(W+'season.json') else {'season':old['season']} if old.get('season') else {}),'models':json.load(open(W+'pages/models.json')) if os.path.exists(W+'pages/models.json') else old.get('models',{}),**({'why':old['why']} if old.get('why') else {}),**({'tc':TK} if TK else {}),'sbias':SB,'fc':keep+[{'g':oc.GID,**({'y':1} if CS else {}),'h':B0,'a':TH,'f':F,'c':CR,'k':KK}]}
    json.dump(N2,open(OUT+'state.json','w'),separators=(',',':'));say('pages: %d parts, %d KB; state %d KB'%(len(parts),len(s)//1024,os.path.getsize(OUT+'state.json')//1024))
    # ---- the 12-mile US model, inside this forecast, for the first 48 hours ----
    if not os.environ.get('NOUS'):
        try:
            import us;tu=time.time();fl=lambda s:{k:v.astype(np.float32) for k,v in s.items()}
            class Lazy(dict): # global states read when they are needed: all of them would not fit in memory
                last={}
                def __getitem__(s,h):
                    if h not in s.last:
                        while len(s.last)>1:s.last.pop(next(iter(s.last)))
                        s.last[h]=snap[TH+h] if h<=0 else fl(load(W+'fc_%03d.bin'%(h-3)))
                    return s.last[h]
            snap[TH]=fl(an);ST=Lazy({h:0 for h in range(-6,49,3) if h>0 or TH+h in snap});old_=C=x=nx=None
            f=us.run(ST,TH,[MT,tab],hours=int(os.environ.get('USH',48)),balloons=bal,cache=CD,log=say);us.export(f,OUT+'us.json',run=iso(B0),an=iso(TH),made=NOW.strftime('%Y-%m-%dT%H:%M:%SZ'))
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
                        b=bx[q['id']];b['made']=TO['made'];s=json.dumps(b,separators=(',',':'))
                        if len(s)>245000:b['pic']=[x if i%2==0 else None for i,x in enumerate(b['pic'])];s=json.dumps(b,separators=(',',':'))
                        open(OUT+'tcb_%s.json'%q['id'],'w').write(s);q['box']=b['track']
                json.dump(TO,open(OUT+'tc.json','w'),separators=(',',':'))
            except Exception as e:warn.append('hurricane grid not used: '+repr(e)[:200])
    q=tohalf(slp(an));i=np.argmin(np.where(np.abs(da.la5)[:,None]<70,q,2000));say('deepest low now %.0f mb near %.0fN %.0fE'%(q.flat[i],da.la5[i//720],da.lo5[i%720]));[say('NOTE',w) for w in warn[:12]]
    for f in glob.glob(W+'*.bin'):os.remove(f)
    say('OK',iso(TH),cnt,'%.0f s'%(time.time()-t0))
def writes(f,g=None,x3=None): # f: saved answer of db_list on the collection "core". Prints the files argument for db_write_files.
    V={}
    if f!='none':
        for l in open(f):
            try:d=json.loads(l)
            except Exception:continue
            if 'id' in d:V[d['id']]=d
    m=json.load(open(W+'out/meta.json'));cur=(V.get('meta') or {}).get('data') or {};slot='b' if cur.get('slot')=='a' else 'a';m['slot']=slot;json.dump(m,open(W+'out/meta_%s.json'%slot,'w'))
    e=lambda path,file:{'op':'set','path':'core/'+path,'file_path':W+'out/'+file,**({'ifVersion':V[path]['version']} if path in V else {})}
    L=[e('%s%d'%(slot,i),'part%d.json'%i) for i in range(m['parts'])];C=[L[i:i+4] for i in range(0,len(L),4)];end=[e('meta','meta_%s.json'%slot)];old=[]
    if os.path.exists(W+'out/arch.json'): # the finished forecast of this run, for the list of older runs: a week of them is kept
        r=json.load(open(W+'out/arch.json'));R=[x for x in ((V.get('runs') or {}).get('data') or {}).get('runs',[]) if x['id']!=r['id']]+[r];R.sort(key=lambda x:x['made']);gone,R=R[:-KEEP],R[-KEEP:]
        Q=[{'op':'set','path':'arch/%s_%d'%(r['id'],i),'file_path':W+'out/arch%d.json'%i} for i in range(r['parts'])];C+=[Q[i:i+3] for i in range(0,len(Q),3)];json.dump({'runs':R},open(W+'out/runs_%s.json'%slot,'w'));end.append(e('runs','runs_%s.json'%slot));old=[{'op':'delete','path':'arch/%s_%d'%(x['id'],i),'ifVersion':1} for x in gone[:6] for i in range(x['parts'])]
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
    bx=[os.path.basename(f)[:-5] for f in glob.glob(W+'out/tcb_*.json')];C+=[[e(b,b+'.json') for b in bx[i:i+3]] for i in range(0,len(bx),3)];old+=[{'op':'delete','path':'core/'+k,'ifVersion':V[k]['version']} for k in V if k.startswith('tcb_') and k not in bx]
    # the list of hourly reports that a finished run has used. Only reports on it may be removed, and only after 30 days
    now=dt.datetime.now(dt.timezone.utc);day=lambda n:(now-dt.timedelta(days=n)).strftime('%Y%m%d%H');ids=set(((V.get('used') or {}).get('data') or {}).get('ids',[]))
    def rows(p):
        for l in open(p) if p and p!='none' and os.path.exists(p) else []:
            try:d=json.loads(l)
            except Exception:continue
            if re.fullmatch(r'20\d{8}',str(d.get('id',''))):yield d
    old+=[{'op':'delete','path':'obs/'+d['id'],'ifVersion':d['version']} for d in rows(x3) if d['id']<day(OBSDAYS) and d['id'] in ids]
    ids|={d['id'] for d in rows(W+'in/obs.txt') if d['id']<=re.sub(r'\D','',m['an'])[:10]};json.dump({'ids':sorted(i for i in ids if i>=day(2*OBSDAYS))},open(W+'out/used_%s.json'%slot,'w'));end.append(e('used','used_%s.json'%slot))
    for i,c in enumerate(C):print('CALL',i+1,json.dumps(c))
    print('LAST CALL',json.dumps(end))
    if old:print('THEN, with db_write, ops:',json.dumps(old))
def longwrites(f): # the two weeks, saved after the rest. f: saved answer of db_list on "core", listed again now
    V={}
    if f!='none':
        for l in open(f):
            try:d=json.loads(l)
            except Exception:continue
            if 'id' in d:V[d['id']]=d
    l=json.load(open(W+'out/longmeta.json'));sl='b' if ((V.get('long') or {}).get('data') or {}).get('slot')=='a' else 'a';json.dump({**l,'slot':sl},open(W+'out/longmeta_%s.json'%sl,'w'));e=lambda path,file:{'op':'set','path':'core/'+path,'file_path':W+'out/'+file,**({'ifVersion':V[path]['version']} if path in V else {})}
    X=[e('l%s%d'%(sl,i),'long%d.json'%i) for i in range(l['parts'])]+[e('m%s%d'%(sl,i),'longmap%d.json'%i) for i in range(l.get('mparts',0))]
    for i in range(0,len(X),4):print('CALL',i//4+1,json.dumps(X[i:i+4]))
    end=[e('long','longmeta_%s.json'%sl)];old=[]
    if os.path.exists(W+'out/longkeep.json'):
        r=json.load(open(W+'out/longkeep.json'));I={'runs':[],'seen':[],**((V.get('lruns') or {}).get('data') or {})};R=[x for x in I['runs'] if x['id']!=r['id']]+[r];gone,I['runs']=R[:-LKEEP],R[-LKEEP:];json.dump(I,open(W+'out/lruns_%s.json'%sl,'w'));K=[{'op':'set','path':'arch/L%s_%d'%(r['id'],i),'file_path':W+'out/longkeep%d.json'%i} for i in range(r['parts'])];[print('CALL',10+i//4,json.dumps(K[i:i+4])) for i in range(0,len(K),4)];end.append(e('lruns','lruns_%s.json'%sl));old=[{'op':'delete','path':'arch/L%s_%d'%(x['id'],i),'ifVersion':1} for x in gone for i in range(x['parts'])]
    print('LAST CALL',json.dumps(end))
    if old:print('THEN, with db_write, ops:',json.dumps(old))
OBSDAYS=30;KEEP=38;LKEEP=33;SEEN=70 # runs kept: six days of them; two-week runs: 16 days; maps of what happened: 35 days
if __name__=='__main__':
    if sys.argv[1:2]==['writes']:writes(*sys.argv[2:5])
    elif sys.argv[1:2]==['longwrites']:longwrites(sys.argv[2])
    else:main()
