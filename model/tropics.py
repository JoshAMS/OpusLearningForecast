"""Tropical cyclones. The hurricane centers of the world (NHC, JTWC and others) post where each storm is, how strong and how big, every six hours; NOAA keeps these reports in one small public
file ("tcvitals"). A global model starts such storms too weak and often in the wrong place, because few stations are near them.
storms(): the reports for a time. implant(): puts each storm into a model state: the state's own weak vortex is moved to the reported place, and its ring winds are brought to the reported ones
as far as this grid can carry them, with the pressure and the warm core that balance those winds, and moist air in the middle. The surroundings that steer it stay as they are."""
import numpy as np,datetime as dt,os,re,urllib.request
S3='https://noaa-gfs-bdp-pds.s3.amazonaws.com/';NOM='https://nomads.ncep.noaa.gov/pub/data/nccf/com/gfs/prod/';H0=dt.datetime(1970,1,1)
def parse(txt):
    o={}
    for l in txt.split('\n'):
        w=l[19:].split()
        if len(w)<16 or not re.fullmatch(r'\d{8}',w[0]):continue
        try:
            n=[float(x) for x in w[4:15]];la=float(w[2][:-1])/10*(1 if w[2][-1]=='N' else -1);lo=float(w[3][:-1])/10*(1 if w[3][-1]=='E' else -1);t=dt.datetime.strptime(w[0]+w[1],'%Y%m%d%H%M')
            r34=[x for x in n[7:11] if x>0];s={'id':l[5:8],'name':l[9:18].strip().title(),'t':(t-H0).total_seconds()/3600,'la':la,'lo':lo,'dir':n[0],'spd':max(n[1]/10,0),'p':n[2],'pe':n[3],'roci':n[4] if n[4]>0 else 350.,'v':n[5],'rmw':n[6] if n[6]>0 else 60.,'r34':float(np.mean(r34)) if r34 else 0.,'deep':(w[15] if len(w)>15 else 'M')[0],'by':l[:4].strip()}
            if 850<s['p']<1020 and 5<s['v']<110 and abs(la)<55:o[s['id']]=s
        except ValueError:continue
    return o
def get(u):
    for _ in range(3):
        try:return urllib.request.urlopen(u,timeout=30).read().decode('ascii','replace')
        except urllib.error.HTTPError as e:
            if e.code in(403,404):return None
        except Exception:pass
def storms(h,back=12): # newest reports not later than hour h, brought forward to h with the storm's own motion
    o={};ok=False
    for b in range(0,back+1,6):
        t=H0+dt.timedelta(hours=float(h//6*6-b));p='gfs.%s/atmos/gfs.t%sz.syndata.tcvitals.tm00'%(t.strftime('%Y%m%d/%H'),t.strftime('%H'));x=get(S3+p);y=None if x else get(NOM+p);x=y if y is not None else x;ok|=x is not None # an empty file means that there are no storms
        for k,s in parse(x or '').items():
            if k not in o and h-12<=s['t']<=h+.1:o[k]=s
        if o:break
    if not ok:raise RuntimeError('the storm reports could not be read')
    for s in o.values():d=(h-s['t'])*3.6*s['spd'];s['la0'],s['lo0']=s['la'],s['lo'];a=np.radians(s['dir']);s['la']+=d*np.cos(a)/111.2;s['lo']+=d*np.sin(a)/(111.2*np.cos(np.radians(s['la'])));s['lo']=(s['lo']+180)%360-180
    return list(o.values())
PEAK=.78
def implant(st,L,oc,say=print,moist=.88):
    from scipy.ndimage import map_coordinates
    R,G,A=oc.R,oc.G,oc.A;LA,LO,LAT=oc.LA,oc.LO,oc.LAT;nj,ni=LA.shape;dx=np.pi*A/1e3/nj;SF=oc.SF;st={k:np.array(v,float) for k,v in st.items()};done=[]
    for s in L:
        la,lo=s['la'],s['lo'];y=(LA-la)*111.2;x=((LO-lo+180)%360-180)*111.2*np.cos(np.radians((LA+la)/2));r=np.hypot(x,y);near=r<1300
        if not near.any():continue
        jj=np.where(near.any(1))[0];J=slice(max(jj[0]-3,0),jj[-1]+4);f=1.458e-4*np.sin(np.radians(la));sg=1 if la>0 else -1;f=abs(f)
        ij=lambda a,b:[np.interp(-np.asarray(a),-LAT,np.arange(nj)),(np.asarray(b)%360)/360*ni]
        smp=lambda F,q:map_coordinates(np.concatenate([F,F[:,:3]],1),q,order=1,mode='nearest')
        # 1 where the state has it: the turning of the wind low down, then the weight centre of the pressure hole
        ps=oc.slp(st);lim=350.;w=np.where(r<lim,1,0);pm=np.where(r<lim,ps,9e9);hole=np.maximum(np.where((r>lim)&(r<lim+150),ps,np.nan)[near&(r>lim)&(r<lim+150)].mean()-ps,0)*w;hole=np.where(hole>.6*hole.max(),hole,0);tot=hole.sum()
        d=(float((hole*x).sum()/tot),float((hole*y).sum()/tot)) if tot>0 and hole.max()>1.2 else (0.,0.);far=float(np.hypot(*d))
        if 15<far<300: # move it: fields are read from the shifted place, less and less with distance
            tp=np.clip((900-r)/600,0,1);tp=tp*tp*(3-2*tp);q=ij(np.clip(LA+d[1]*tp/111.2,-89,89)[J],(LO+d[0]*tp/(111.2*np.cos(np.radians(LA))))[J]);zs=oc.S['zs']
            for k in('u','v','T','q'):
                for i in range(len(SF)):st[k][i][J]=np.where(near[J],smp(st[k][i],q),st[k][i][J])
            z2=smp(zs,q);st['lnps'][J]=np.where(near[J],smp(st['lnps'],q)+(z2-zs[J])/(R*280),st['lnps'][J])
        # 2 ring winds: what the report says, on this grid
        # The real core is often narrower than a grid cell. Its peak is widened to what the grid can hold, a little lower, and falls to gale force where the report has the gales
        v=s['v']/.82;rm=max(s['rmw'],15.);r34=max(s['r34'],0);rg=max(rm,1.5*dx);ro=np.clip(max(s['roci'],r34*1.7,300.),300,900)
        x0=np.clip(np.log(max(v/21.,1.02))/np.log(max(r34,rm*1.6)/rm),.35,.8) if r34 else .55;vp=max(v*(rg/rm)**-x0,PEAK*v);r2=max(r34,1.6*rg);ex=np.clip(np.log(max(vp/21.,1.02))/np.log(r2/rg),.35,1.) if vp>21 else .5
        prof=lambda a:vp*np.where(a<rg,a/rg,(np.maximum(a,rg)/rg)**-ex)*np.clip((ro*1.5-a)/(ro*.8),0,1)
        rr=np.arange(dx/4,1500,dx/2);th=np.arange(48)*np.pi/24;X,Y=np.meshgrid(rr,th);px,py=X*np.cos(Y),X*np.sin(Y);qla=la+py/111.2;q=ij(qla,lo+px/(111.2*np.cos(np.radians((qla+la)/2))))
        VE=np.stack([(-smp(st['u'][k],q)*np.sin(Y)+smp(st['v'][k],q)*np.cos(Y)).mean(0)*sg for k in range(len(SF))])*np.clip((1200-rr)/400,0,1)
        top={'D':(.13,.45),'M':(.28,.62),'S':(.5,.82)}.get(s['deep'],(.28,.62));vz=np.clip((np.log(SF)-np.log(top[0]))/(np.log(top[1])-np.log(top[0])),0,1);VT=prof(rr)[None]*vz[:,None]
        blend=np.clip((ro*1.4-rr)/(ro*.5),0,1)[None] # outside the storm the state's own winds count
        VT=np.where((rr<1.6*rg)[None],np.maximum(VT,np.minimum(VE,vp)*vz[:,None]),VT);VT=VE+(VT-VE)*blend;low=vz<=0;VT[low]=VE[low];bl=int(np.argmin(np.abs(SF-.9)))
        if VE[SF>.8].mean(0).max()>prof(rr).max():VT=np.maximum(VT,np.minimum(VE,prof(rr).max()*1.1))
        # 3 pressure and temperature that hold these winds (gradient balance), as a difference to what holds the present ones
        ph=lambda V:-np.cumsum((V*np.abs(V)/rr[None]/1e3+f*V)[:,::-1],1)[:,::-1]*(rr[1]-rr[0])*1e3;VT2,VE2=VT.copy(),VE.copy();VT2[bl:]=VT[bl];VE2[bl:]=VE[bl] # the layers next to the ground are slowed by friction: their wind says nothing about warmth
        dph=ph(VT2)-ph(VE2);dph-=dph[:,-1:]
        lx=np.log(SF);dT=np.zeros_like(dph);dT[1:-1]=-(dph[2:]-dph[:-2])/(lx[2:]-lx[:-2])[:,None]/R;dT[-1]=dT[-2]*.5;dT=np.clip(dT,-3,14);Ts=float(st['T'][-1][near&(r<200)].mean()) if (near&(r<200)).any() else 299.;dl=dph[-1]/(R*Ts)
        at=lambda F:np.interp(r[J],rr,F);ang=np.arctan2(y[J],x[J])
        for k in range(len(SF)):
            dv=at(VT[k]-VE[k])*sg*(r[J]<1450);st['u'][k][J]-=dv*np.sin(ang);st['v'][k][J]+=dv*np.cos(ang);qs=oc.qsat(st['T'][k][J],SF[k]*np.exp(st['lnps'][J]));rh=st['q'][k][J]/qs;T2=st['T'][k][J]+at(dT[k]);p2=SF[k]*np.exp(st['lnps'][J]+at(dl));want=moist*np.clip((SF[k]-.25)/.2,0,1)*np.clip(1.6-r[J]/max(2.2*rg,200),0,1)*min(1,s['v']/25)
            st['T'][k][J]=T2;st['q'][k][J]=np.maximum(rh,np.minimum(want,.92))*oc.qsat(T2,p2)
        st['lnps'][J]+=at(dl)
        if 't2' in st:st['t2'][J]=st['t2'][J]+at(dT[-1])
        done.append({**s,'moved':round(far)});say('storm %s %s at %.1f %.1f: %d mb, %d kt; the start had it %d km away'%(s['id'],s['name'],la,lo,s['p'],s['v']*1.944,far),'| ring wind low down before %.0f after %.0f m/s, center pressure %+.1f mb'%(VE[SF>.8].mean(0).max(),VT[SF>.8].mean(0).max(),(np.exp(dl[0])-1)*1010))
    return st,done
# ---- the forecast: the global model steers the storm, a separate model says how strong it is ----
import json
W_=os.path.dirname(os.path.abspath(__file__))+'/';_M={}
def model():
    if not _M:
        import base64,cv2
        m=json.load(open(W_+'tcmodel.json'));q=(cv2.imdecode(np.frombuffer(base64.b64decode(m['land']),np.uint8),0).astype(float)-100)/3;m['LD']=np.sign(q)*q**2
        for t in m['tree']['T']:
            for k in t:t[k]=np.array(t[k])
        _M.update(m)
    return _M
dist=lambda q,p:float(model()['LD'][int(np.clip(round((90-q)*2),0,360)),int(round((p%360)*2))%720])
def gain(x): # change of the wind in 12 hours, m/s
    m=model();x=np.array(x);a=float(x@np.array(m['lin']['w']))+m['lin']['b'];b=m['tree']['b']
    for t in m['tree']['T']:
        i=0
        while t['f'][i]>=0:i=t['l'][i] if x[t['f'][i]]<=t['t'][i] else t['r'][i]
        b+=t['v'][i]
    return (a+b)/2
def landstep(v,dv,P): # over land a storm loses its fuel and weakens toward 14 m/s
    P=np.array(P);fr=float(np.mean(P<0));v1=v+dv*(1-fr)
    if fr>0:
        big=np.clip(-P.min()/60,.3,1);al=.095*big*12*fr
        if v1>13.5:v1=13.5+(v1*.95-13.5)*np.exp(-al)
    return max(float(v1),7.)
def grid1(x,oc): # the winds, moisture and warmth around storms, on a one-degree grid
    from scipy.ndimage import map_coordinates
    la=np.linspace(90,-90,181);ij=np.meshgrid(np.interp(-la,-oc.LAT,np.arange(oc.NLAT)),np.arange(360)/360*oc.NLON,indexing='ij');f=lambda a:map_coordinates(np.concatenate([a,a[:,:2]],1),ij,order=1,mode='nearest');L=x['lnps'];rh=lambda p:100*np.clip(oc.onp(x['q'],L,p)/oc.qsat(oc.onp(x['T'],L,p),p*100.),0,1.05)
    return np.stack([f(a) for a in(oc.onp(x['u'],L,200),oc.onp(x['v'],L,200),oc.onp(x['u'],L,850),oc.onp(x['v'],L,850),rh(700),rh(500),np.where(oc.S['land']>.5,x['ts'],np.maximum(oc.S['sst'],271)),oc.onp(x['T'],L,200))])
class Follow: # finds a storm again in every map
    def __init__(s,q,h):s.q=q;s.P={h:(q['la'],q['lo'])};s.gone=0;a=np.radians(q['dir']);s.mv=(q['spd']*3.6*np.cos(a),q['spd']*3.6*np.sin(a));s.h=h;s.last=h;s.deep={}
    def step(s,x,ps,oc,h):
        from scipy.ndimage import map_coordinates
        if s.gone>2:return
        la,lo=s.P[s.h];dt_=h-s.h;gla=la+s.mv[0]*dt_/111.2;glo=lo+s.mv[1]*dt_/(111.2*np.cos(np.radians(gla)));g=np.arange(-26,27)*20.;X,Y=np.meshgrid(g,g);qa=gla+Y/111.2;qo=glo+X/(111.2*np.cos(np.radians(qa)));p=map_coordinates(np.concatenate([ps,ps[:,:3]],1),[np.interp(-qa,-oc.LAT,np.arange(oc.NLAT)),(qo%360)/360*oc.NLON],order=3,mode='nearest');r=np.hypot(X,Y)
        u,v=[map_coordinates(np.concatenate([a,a[:,:3]],1),[np.interp(-qa,-oc.LAT,np.arange(oc.NLAT)),(qo%360)/360*oc.NLON],order=1,mode='nearest') for a in(oc.level(x['u'],.85),oc.level(x['v'],.85))];z=(np.gradient(v,2e4,axis=1)-np.gradient(u,2e4,axis=0))*(1 if gla>0 else -1)*1e5 # spin
        c=np.where(r<max(90+22*dt_,150),(p.max()-p)*.5+np.clip(z,0,40)*.25-(r/100)**2*.8,-1e9);j,i=np.unravel_index(c.argmax(),c.shape);d=np.hypot(X-X[j,i],Y-Y[j,i]);ring=(d>300)&(d<420);hole=np.maximum(p[ring].mean()-p,0)*(d<170);dp=float(p[ring].mean()-p[d<100].min());spin=float(z[d<150].mean())
        w=hole**2+1e-9;n=(gla+float((w*Y).sum()/w.sum())/111.2,glo+float((w*X).sum()/w.sum())/(111.2*np.cos(np.radians(gla))));kmh=111.2*np.hypot(n[0]-la,((n[1]-lo+180)%360-180)*np.cos(np.radians(la)))/dt_
        if (dp<.9 and (spin<2.5 or abs(gla)>28)) or kmh>np.interp(abs(la),[25,45],[48,100]) or abs(gla)>62:s.gone+=1;n=(gla,glo) # too weak to be seen now, or not the same storm: carried on for a while
        else:s.gone=0;s.last=h
        m=((n[0]-la)*111.2/dt_,((n[1]-lo+180)%360-180)*111.2*np.cos(np.radians(la))/dt_);s.mv=tuple(.6*a+.4*b for a,b in zip(m,s.mv)) if not s.gone else s.mv;s.P[h]=(float(n[0]),float((n[1]+180)%360-180));s.deep[h]=round(dp,1);s.h=h
STEER=np.array([.0435,.3486,.0698,.4259,.142,-.056,.1344,-.1223,-.0525,-.0679,.0715,.0321,-2.604,-.788,.4421,.2292]) # how the winds within 300, 600 and 900 km at 850 and 200 mb carry a storm, by strength, with the drift every storm has. Fitted to 4,454 half-days since 2021
def steer(e,v,la): # km/h toward east and north
    s=np.sign(la);vv=np.clip((v-25)/20,-1,2);o=[]
    for c in(0,1):w=e[[c,2+c,4+c,6+c,8+c,10+c]];dr=np.zeros(4);dr[2*c]=s if c else 1.;dr[2*c+1]=dr[2*c]*vv;o.append(float(np.r_[w,w*vv,dr]@STEER))
    return np.array(o)
def path(q,F,E,pull=.4,mem=12.): # where the winds around the storm carry it, held close to the center that is seen in the model. On the 90-mile grid 6, 17 and 12% closer after 1, 2 and 3 days than the center alone (59 storms); on the 32-mile grid no closer on days 1 and 2 (12 storms), but the storm is not lost
    from tcfeat import win
    def ring(la,lo,G):r,x,y,W=win(la,lo%360,G[:4]);return np.array([np.nanmean(W[k][(r>=a)&(r<b)])*3.6 for a,b in((0,300),(300,600),(600,900)) for k in range(4)])
    hs=sorted(E);H=hs[0];la,lo=F.P[H];T={H:(la,lo)};a=np.radians(q['dir']);own=np.array([np.sin(a),np.cos(a)])*q['spd']*3.6;bias=None
    for h in hs[:-1]:
        for t in(h,h+3):
            f=(t-h)/6;m=steer(ring(la,lo,E[h]*(1-f)+E[h+6]*f),q['v'],la)
            if bias is None:bias=own-m if q['spd']>.3 else m*0
            m=m+bias*np.exp(-(t-H)/mem);la2=la+m[1]*3/111.2;lo2=lo+m[0]*3/(111.2*np.cos(np.radians(la)))
            if t+3<=F.last and t+3 in F.P:p=F.P[t+3];la2+=pull*(p[0]-la2);lo2+=pull*((p[1]-lo2+180)%360-180)
            la=float(np.clip(la2,-70,70));lo=float((lo2+180)%360-180);T[t+3]=(la,lo)
    return T
def strength(q,F,E,dv0=0.,sea=False): # q: report, F: Follow, E: hour -> grid1. sea: how strong if it stays just off the coast
    import sys;from tcfeat import around,row
    H=sorted(F.P);h0=H[0];V={h0:q['v']};v=q['v'];tr=dv0;at=lambda h:(lambda k:F.P[H[k]] if H[k]==h else (F.P[H[k-1]][0]+(F.P[H[k]][0]-F.P[H[k-1]][0])*(h-H[k-1])/(H[k]-H[k-1]),F.P[H[k-1]][1]+((F.P[H[k]][1]-F.P[H[k-1]][1]+180)%360-180)*(h-H[k-1])/(H[k]-H[k-1])))(int(np.searchsorted(H,h)));LD=np.maximum(model()['LD'],80) if sea else model()['LD'];h=h0
    while h+12<=H[-1]:
        ks=sorted(E);n=lambda t:min(ks,key=lambda k:abs(k-t));a,b=at(h),at(h+12);e0,e1=around(a[0],a[1]%360,E[n(h)],LD),around(b[0],b[1]%360,E[n(h+12)],LD);sp=111.2*np.hypot(b[0]-a[0],((b[1]-a[1]+180)%360-180)*np.cos(np.radians(a[0])))/43.2;w=landstep(v,gain(row(v,tr,e0,e1,a[0],sp)),[80 if sea else dist(*at(h+12*f)) for f in np.linspace(0,1,7)]);tr=w-v;v=w;h+=12;V[h]=v
    return V
def nice(q): # 'Zita', or 'Depression 21W' for one without a name yet
    n=q['name'];return ('Depression '+q['id']) if re.match(r'(One|Two|Three|Four|Five|Six|Seven|Eight|Nine|Ten|Eleven|Twelve|[A-Z][a-z]+teen|Twenty|Thirty|Forty|Invest|Genesis\d*|Db\d*)([- ].*)?$',n) else n
"""the pages' small record: see out()"""
def out(L,made,run,cone): # L: [(report, Follow, V, V if the center stays off the coast)]
    o=[]
    for q,F,V,V2 in L:
        h0=min(F.P);sp=model()['spread'];d0=max((max(q['v'],8)*1.944/6.7)**(1/.644),1.);off=(q['pe']-q['p'])-d0;T=[]
        for h in sorted(F.P):
            n=(h-h0)
            if n%6 and n:continue
            k=max(j for j in V if j<=h);k2=min((j for j in V if j>=h),default=k);v=V[k]+(V[k2]-V[k])*((h-k)/(k2-k) if k2>k else 0);i=min(n/12,6)-1;s=[np.interp(i,range(-1,6),[0]+[r[c] for r in sp]) for c in(0,4)];p=q['pe']-(v*1.944/6.7)**(1/.644)-off*max(0,1-n/72);T.append([int(n),round(F.P[h][0],2),round(F.P[h][1],2),round(v*1.944),round(max(v-s[1],5)*1.944),round(max(v-s[0],V2[k]+(V2[k2]-V2[k])*((h-k)/(k2-k) if k2>k else 0) if v<V2[k] else 0)*1.944),round(p),round(float(np.interp(n,[0,12,24,48,72,96,120],cone)))])
        o.append({'id':q['id'],'name':nice(q),'by':q['by'],'t0':(H0+dt.timedelta(hours=float(h0))).strftime('%Y-%m-%dT%H:%M:%SZ'),'seen':(H0+dt.timedelta(hours=q['t'])).strftime('%Y-%m-%dT%H:%M:%SZ'),'v':round(q['v']*1.944),'p':round(q['p']),'track':T,'lost':F.gone>2})
    return {'made':made,'run':run,'storms':o,'note':'hours, lat, lon, wind kt, low and high end, pressure mb, how far off the track usually is, km'}
CONE=[30,70,118,205,320,440,560];LEADS=[12,24,48,72,96]
def begin(an,TH,oc,say=print): # the storms that are out there now, put into the start of the forecast
    L=[q for q in storms(TH) if not q['id'][:2].isdigit() or int(q['id'][:2])<90]
    if not L:say('no tropical cyclones reported');return an,[]
    a2,L=implant(an,L,oc,say);assert np.isfinite(a2['T']).all() and all(np.abs(a2[k]-an[k]).max()<75 for k in('u','v')) and np.abs(a2['T']-an['T']).max()<25 and np.abs(a2['lnps']-an['lnps']).max()<.12,'a storm did not fit';return a2,L
def forecast(L,an,maps,TH,end,oc,made,run,s,say=print): # maps(h) -> state at hour h. s: what is kept between runs. -> record for the pages, what to keep
    s=s or {};pend=s.get('pend',[]);err=s.get('err',{});seen=s.get('seen',{});F=[Follow(q,TH) for q in L];E={TH:grid1(an,oc)} if L else {}
    # how earlier forecasts did: every new report against all tracks that reach it
    for q in L:
        if seen.get(q['id'])==q['t']:continue
        seen[q['id']]=q['t']
        for p in pend:
            if p['id']!=q['id'] or not p['T'][0][0]<q['t']<=p['T'][-1][0]+.1:continue
            h=[t[0] for t in p['T']];la=np.interp(q['t'],h,[t[1] for t in p['T']]);lo=np.interp(q['t'],h,np.unwrap([t[2] for t in p['T']],period=360));v=np.interp(q['t'],h,[t[3] for t in p['T']]);ld=min(LEADS,key=lambda k:abs(k-(q['t']-h[0])))
            if abs(ld-(q['t']-h[0]))>4.5:continue
            k=111.2*np.hypot(la-q['la0'],((lo-q['lo0']+180)%360-180)*np.cos(np.radians(la)));e=err.setdefault(str(ld),[0,0.,0.,0.]);e[0]+=1;e[1]+=k;e[2]+=abs(v-q['v']);e[3]+=v-q['v'];say('storm check %s at %d hours: %d km off, wind %+.0f kt'%(q['id'],q['t']-h[0],k,(v-q['v'])*1.944))
    pend=[p for p in pend if p['T'][-1][0]>TH-12]
    for h in range(TH+3,end+1,3):
        if not L:break
        x=maps(h);ps=oc.slp(x)
        for f in F:f.step(x,ps,oc,h)
        if (h-TH)%6==0:E[h]=grid1(x,oc)
    R=[]
    for q,f in zip(L,F):
        for h in sorted(f.P): # the part in which it could not be found any more is dropped
            if h>f.last:f.P.pop(h)
        lost=f.last<end-2;f.P=path(q,f,E);V=strength(q,f,E,0.)
        if lost: # goes on after the model has lost it only as long as it should be a tropical storm, two days at most
            stop=f.last
            while stop+3 in f.P and stop+3<=f.last+48 and np.interp(stop+3,sorted(V),[V[k] for k in sorted(V)])>=17 and abs(f.P[stop+3][0])<45:stop+=3
            for h in sorted(f.P):
                if h>stop:f.P.pop(h)
            V=strength(q,f,E,0.)
        f.gone=3 if max(f.P)<end-3 else 0;R.append((q,f,V,strength(q,f,E,0.,True)));pend.append({'id':q['id'],'T':[[int(h),round(f.P[h][0],2),round(f.P[h][1],2),round(float(np.interp(h,sorted(V),[V[k] for k in sorted(V)])),1)] for h in sorted(f.P) if (h-TH)%6==0]})
    cone=[CONE[0]]+[round((CONE[i+1]*20+1.1*err[str(k)][1])/(20+err[str(k)][0])) if str(k) in err else CONE[i+1] for i,k in enumerate(LEADS)]+[CONE[6]]
    o=out(R,made,run,cone);o['score']={k:[e[0]]+[round(a/e[0],1) for a in e[1:]] for k,e in err.items()}
    for q in o['storms']:say('storm %s %s:'%(q['id'],q['name']),' '.join('%dh %.1f %.1f %dkt'%(t[0],t[1],t[2],t[3]) for t in q['track'] if t[0]%24==0))
    return o,{'pend':pend[-60:],'err':err,'seen':{k:v for k,v in seen.items() if v>TH-240}}
