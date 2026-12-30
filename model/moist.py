"""Moisture for the start of the forecast, from NOAA's public observation files:
 polar satellites (MHS on two, ATMS on three): microwaves near 183 GHz that water vapour gives off, seen through most clouds, over the whole globe;
 weather satellites that stand still over the equator (GOES-18, GOES-19, Himawari): infrared of water vapour where the sky is clear, every hour;
 GPS receivers on the ground: how much their signal is slowed tells the total water vapour above them."""
import os,numpy as np,datetime as dt,winds as wn,polar
from polar import TM,when,stream
W=os.path.dirname(os.path.abspath(__file__))+'/';H0=dt.datetime(1970,1,1)
def rows(b,types,S,cap=60000000): # S: {name:slot}. -> list of blocks (values [subset, element], slot of each element)
    o=stream(b,types,S,cap);k=np.append(np.flatnonzero((o[:,0]==-2)|(o[:,0]==-1)),len(o));R=[]
    for a,e in zip(k[:-1],k[1:]):
        q=o[a+1:e];n=int(o[a,1]) if o[a,0]==-2 else 1
        if len(q)==0 or len(q)%n:continue
        q=q.reshape(-1,n,2);R.append((q[:,:,1].T,(q[:,0,0]%100).astype(int)))
    return R
def pick(v,i,slots):return np.stack([v[:,np.flatnonzero(i==s)[0]] for s in slots],1)
def mw(b,kind): # -> hour, lat, lon, satellite, spot, zenith angle, land/sea, 5 channels: 183+-1, +-1.8, +-3, +-4.5, +-7 (missing ones nan)
    S={**TM,'CLAT':5,'CLON':6,'CLATH':5,'CLONH':6,'SAID':7,'FOVN':8,'SAZA':9,'LSQL':10,'CHNM':11,'TMBR':12} if kind=='mhs' else {**TM,'CLATH':5,'CLONH':6,'SAID':7,'FOVN':8,'SAZA':9,'CHNM':11,'TMANT':12};R=[]
    for v,i in rows(b,('NC021027',) if kind=='mhs' else ('NC021203',),S):
        t=v[:,i==12];h=pick(v,i,range(10));sea=v[:,np.flatnonzero(i==10)[0]] if (i==10).any() else np.full(len(v),np.nan);n=np.full(len(v),np.nan)
        if kind=='mhs' and t.shape[1]>=5:T=[t[:,2],n,t[:,3],n,t[:,4]]
        elif kind!='mhs' and t.shape[1]>=22:T=[t[:,21],t[:,20],t[:,19],t[:,18],t[:,17]]
        else:continue
        R.append(np.column_stack([h,sea,*T]))
    X=np.concatenate(R);X[X>1e29]=np.nan;X=X[np.isfinite(X[:,:10]).all(1)];return np.column_stack([when(X[:,:5]),X[:,5:]])
def geo(b,kind): # -> hour, lat, lon, satellite, zenith angle, clear share (%), brightness temperature of the 3 vapour channels (upper, middle, lower) and of the window
    S={**TM,'CLATH':5,'CLONH':6,'SAID':7,'SAZA':8,'NCLDMNT':9,'TMBRST':10,'CLDMNT':11};R=[]
    for v,i in rows(b,('NC021046',) if kind=='abi' else ('NC021044',),S):
        t=v[:,i==10];c=v[:,i==9]
        if t.shape[1]<10 or c.shape[1]<10:continue
        R.append(np.column_stack([pick(v,i,range(9)),c[:,7 if c.shape[1]>=10 else -1],t[:,1],t[:,2],t[:,3],t[:,6]]))
    X=np.concatenate(R);X[X>1e29]=np.nan;X=X[np.isfinite(X[:,:9]).all(1)];return np.column_stack([when(X[:,:5]),X[:,5:]])
G16='https://noaa-goes%d.s3.amazonaws.com/'
def goes(t,cache,log=print): # the newest hour, which NOAA's collected file does not have yet: straight from the pictures of GOES-19 and GOES-18 (whole disk, every 10 minutes). Same rows as geo(); clear share 99: the place is even, but whether that is ground or cloud is checked against the model's ground later
    import netCDF4,re,vapor;R=[]
    for sat,said in((19,273.),(18,272.)):
        f='%s/goes%d_%d.npy'%(cache,sat,t)
        if not os.path.exists(f):
            try:
                T=[];d0=H0+dt.timedelta(hours=float(t))
                for ch in(8,9,10,13):
                    k=[]
                    for h in(d0,d0-dt.timedelta(hours=1)):
                        b=wn.rd(G16%sat+'?list-type=2&prefix=ABI-L2-CMIPF/%d/%03d/%02d/OR_ABI-L2-CMIPF-M6C%02d'%(h.year,h.timetuple().tm_yday,h.hour,ch),t=40).decode();k+=[(abs((dt.datetime.strptime(x,'%Y%j%H%M%S')-d0).total_seconds()),n) for n,x in re.findall(r'<Key>([^<]+_s(\d{13})\d_e[^<]+)</Key>',b)]
                    e,n=min(k)
                    if e>1800:raise LookupError('no picture near that hour')
                    d=netCDF4.Dataset('goes',memory=wn.rd(G16%sat+n,t=120));v=np.ma.filled(d['CMI'][:].astype(np.float32),np.nan);m=v.shape[0]//16;v=v[:m*16,:m*16].reshape(m,16,m,16).transpose(0,2,1,3).reshape(m,m,256)
                    if ch==8:x=np.asarray(d['x'][:m*16]).reshape(m,16).mean(1);y=np.asarray(d['y'][:m*16]).reshape(m,16).mean(1);l0=float(d['goes_imager_projection'].longitude_of_projection_origin)
                    d.close();T.append(v.mean(2));sd=v.std(2)
                X,Y=np.meshgrid(x,y);h_,a,b_=42164160.,6378137.,6356752.31414;A=np.sin(X)**2+np.cos(X)**2*(np.cos(Y)**2+(a/b_)**2*np.sin(Y)**2);B=-2*h_*np.cos(X)*np.cos(Y);C=h_**2-a**2;D=B*B-4*A*C;ok=D>0;r=(-B-np.sqrt(np.where(ok,D,1)))/(2*A);sx,sy,sz=r*np.cos(X)*np.cos(Y),-r*np.sin(X),r*np.cos(X)*np.sin(Y);la=np.degrees(np.arctan((a/b_)**2*sz/np.hypot(h_-sx,sy)));lo=l0-np.degrees(np.arctan2(sy,h_-sx));lo=(lo+180)%360-180
                za=vapor.scan(la,lo,l0)[2];ok&=np.isfinite(np.stack(T)).all(0)&(sd<1.2)&(za<62);np.save(f,np.column_stack([np.full(ok.sum(),float(t)),la[ok],lo[ok],np.full(ok.sum(),said),za[ok],np.full(ok.sum(),99.)]+[z[ok] for z in T]).astype(np.float64))
            except Exception as e:log('no picture of GOES-%d: %s'%(sat,repr(e)[:90]));continue
        R.append(np.load(f))
    return np.concatenate(R) if R else None
def gps(b): # -> hour, lat, lon, height of the station, total water vapour (mm), delay by the dry and wet air (m), pressure (mb)
    S={**TM,'CLATH':5,'CLONH':6,'SELV':7,'TPWT':8,'APDS':9,'PRES':10,'TPMI':11,'ELEV':12};R=[]
    for v,i in rows(b,('NC012004',),S):
        if not all((i==s).any() for s in range(9)):continue
        el=v[:,i==12];ap=v[:,i==9];z=np.where((el>89)&(el<91),ap,np.nan) if el.shape==ap.shape else np.full((len(v),1),np.nan);z[z>1e29]=np.nan
        with np.errstate(all='ignore'):R.append(np.column_stack([pick(v,i,range(9)),np.nanmax(np.concatenate([z,np.full((len(v),1),-1.)],1),1),pick(v,i,[10])]))
    X=np.concatenate(R);X[X>1e29]=np.nan;X=X[np.isfinite(X[:,:8]).all(1)];return np.column_stack([when(X[:,:5]),X[:,5:]])
# ---- what each instrument should see over a column of air ----
H2=np.array([[22.2351,.1314e-13,2.144,.00281,.69,.01349,.61],[183.3101,.2273e-11,.668,.00281,.64,.01491,.85],[321.2256,.8036e-13,6.179,.0023,.67,.0108,.54],[325.1529,.2694e-11,1.541,.00278,.68,.0135,.74],[380.1974,.2438e-10,1.048,.00287,.54,.01541,.89],[439.1508,.2179e-11,3.595,.0021,.63,.009,.52],[443.0183,.4624e-12,5.048,.00186,.6,.00788,.5],[448.0011,.2562e-10,1.405,.00263,.66,.01275,.67],[470.889,.8369e-12,3.597,.00215,.66,.00983,.65],[474.6891,.3263e-11,2.379,.00236,.65,.01095,.64],[488.4911,.6659e-12,2.852,.0026,.69,.01313,.72],[556.936,.1531e-8,.159,.00321,.69,.0132,1.],[620.7008,.1707e-10,2.391,.00244,.71,.0114,.68],[752.0332,.1011e-8,.396,.00306,.68,.01253,.84],[916.1712,.4227e-10,1.441,.00267,.7,.01275,.78]])
def ab(f,p,T,q): # absorption per km by water vapour and nitrogen (Rosenkranz 1998). p mb, T K, q kg/kg
    e=q*p/(.622+.378*q);rho=e*217/T;pd=p-e;ti=300/T;s=0
    for F,S1,B2,W3,X,WS,XS in H2:
        w=W3*pd*ti**X+WS*e*ti**XS;ww=w*w;b=w/(562500+ww);r=0
        for d in(f-F,f+F):
            if abs(d)<750:r=r+w/(d*d+ww)-b
        s=s+S1*ti**2.5*np.exp(B2*(1-ti))*r*(f/F)**2
    return .3183e-4*3.335e16*rho*s+(5.43e-10*pd*ti**3+1.8e-8*e*ti**7.5)*e*f*f+6.4e-14*pd*pd*f*f*ti**3.55
SIDE=((1.,),(1.8,),(3.,),(4.5,),(7.,));C2=.0479924 # h/k in K per GHz
def seen(P,T,q,sec,ts,em,ch,kind='mhs'): # P,T,q: [level from the top, place], mb, K, kg/kg. -> brightness temperature, and how much of the ground shows through
    lp=np.log(P);tb=0;tr=0;fr=[183.31-SIDE[ch][0],183.31+SIDE[ch][0]] if not(kind=='mhs' and ch==4) else [190.31];Tv=T*(1+.608*q)
    for f in fr:
        k=ab(f,P,T,q);dz=29.27*(Tv[1:]+Tv[:-1])/2*(lp[1:]-lp[:-1])/1000;ka,kb=np.maximum(k[:-1],1e-9),np.maximum(k[1:],1e-9);r=np.log(kb/ka);m=np.where(np.abs(r)<.02,(ka+kb)/2,(kb-ka)/np.where(np.abs(r)<.02,1,r));t=m*dz*sec;tau=np.concatenate([np.zeros((1,)+t.shape[1:]),np.cumsum(t,0)]);x=np.exp(-tau);xd=np.exp(-(tau[-1]-tau));Tm=(T[1:]+T[:-1])/2
        up=(Tm*(x[:-1]-x[1:])).sum(0)+2.73*0;dn=(Tm*(xd[1:]-xd[:-1])).sum(0)+2.73*xd[0];tb=tb+up+x[-1]*(em*ts+(1-em)*dn);tr=tr+x[-1]
    return tb/len(fr),tr/len(fr)
IR={'ahi':((40.,.515,1.458),(7.47,.54,1.303),(3.85,.428,1.965)),'abi':((32.9,.495,1.355),(7.0,.508,1.226),(2.78,.403,1.639))} # infrared vapour channels: transmission exp(-(k u)^a), u the path of vapour weighted with pressure^b. Fitted once to one hour of NOAA's analysis
def seenir(P,T,q,sec,c,co):
    k,a,b=co;dp=P[1:]-P[:-1];qm=(q[1:]+q[:-1])/2;pm=(P[1:]+P[:-1])/2;u=np.concatenate([np.zeros((1,)+P.shape[1:]),np.cumsum(qm*dp*100/9.80665*(pm/1000)**b*sec,0)]);x=np.exp(-(k*u)**a);nu=(1615.,1439.,1363.)[c]*1.4388;B=lambda t:1/(np.exp(nu/t)-1);Tm=(T[1:]+T[:-1])/2;r=(B(Tm)*(x[:-1]-x[1:])).sum(0)+x[-1]*B(T[-1]);return nu/np.log(1+1/r),x[-1]
def delay(P,T,q,zs,z,g=9.80665): # total delay (m) from a station at height z (m); P..: levels from the top to the ground at height zs
    Tv=T*(1+.608*q);lp=np.log(P);dz=287.04/g*(Tv[1:]+Tv[:-1])/2*(lp[1:]-lp[:-1]);h=np.concatenate([np.cumsum(dz[::-1],0)[::-1],np.zeros((1,)+P.shape[1:])])+zs;e=q*P/(.622+.378*q);N=77.6*(P-e)/T+70.4*e/T+3.739e5*e/T**2;Nm=(N[1:]-N[:-1])/np.where(np.abs(np.log(N[1:]/N[:-1]))<1e-6,1,np.log(N[1:]/N[:-1]));top=.0022768*P[0]
    lo,hi=h[1:],h[:-1];part=np.clip((hi-np.maximum(lo,z))/(hi-lo),0,1);s=(Nm*(hi-lo)*part).sum(0)*1e-6;under=np.where(z<h[-1],(h[-1]-z)*N[-1]*1e-6,0);return s+under+top

# the same with the change for a small change of the vapour in every layer: d Tb / d ln q of layer l
def grad(P,T,q,sec,ts,em,ch,kind):
    lp=np.log(P);Tv=T*(1+.608*q);fr=[183.31-SIDE[ch][0],183.31+SIDE[ch][0]] if not(kind=='mhs' and ch==4) else [190.31];Tm=(T[1:]+T[:-1])/2;tb=tr=0;J=0
    for f in fr:
        k=np.maximum(ab(f,P,T,q),1e-9);dz=29.27*(Tv[1:]+Tv[:-1])/2*(lp[1:]-lp[:-1])/1000;ka,kb=k[:-1],k[1:];r=np.log(kb/ka);sm=np.abs(r)<.02;m=np.where(sm,(ka+kb)/2,(kb-ka)/np.where(sm,1,r));t=m*dz*sec;x=np.exp(-np.concatenate([np.zeros((1,)+t.shape[1:]),np.cumsum(t,0)]));e=Tm*(x[:-1]-x[1:]);dn=T[-1];g=em*ts+(1-em)*dn;tb=tb+e.sum(0)+x[-1]*g;tr=tr+x[-1];below=np.cumsum(e[::-1],0)[::-1]-e+x[-1]*g;J=J+t*(Tm*x[1:]-below)
    n=len(fr);return tb/n,tr/n,J/n
def gradir(P,T,q,sec,c,co):
    k,a,b=co;dp=P[1:]-P[:-1];qm=(q[1:]+q[:-1])/2;pm=(P[1:]+P[:-1])/2;u=qm*dp*100/9.80665*(pm/1000)**b*sec;U=np.concatenate([np.zeros((1,)+P.shape[1:]),np.cumsum(u,0)]);z=(k*U)**a;x=np.exp(-z);nu=(1615.,1439.,1363.)[c]*1.4388;B=lambda t:1/(np.exp(nu/t)-1);Tm=(T[1:]+T[:-1])/2;Bm=B(Tm);Bs=B(T[-1]);r=(Bm*(x[:-1]-x[1:])).sum(0)+x[-1]*Bs;tb=nu/np.log(1+1/r)
    dx=-a*z[1:]/np.maximum(U[1:],1e-9)*x[1:];step=np.concatenate([Bm[1:],Bs[None]])-Bm;S=np.cumsum((step*dx)[::-1],0)[::-1];dB=B(tb)*(1+B(tb))*nu/tb**2;return tb,x[-1],u*S/dB # a change of layer l moves every x below it
def graddelay(P,T,q,zs,z):
    Tv=T*(1+.608*q);lp=np.log(P);dz=287.04/9.80665*(Tv[1:]+Tv[:-1])/2*(lp[1:]-lp[:-1]);h=np.concatenate([np.cumsum(dz[::-1],0)[::-1],np.zeros((1,)+P.shape[1:])])+zs;e=q*P/(.622+.378*q);w=3.739e5*e/T**2-7.2*e/T;wm=(w[1:]+w[:-1])/2;part=np.clip((h[:-1]-np.maximum(h[1:],z))/(h[:-1]-h[1:]),0,1);return delay(P,T,q,zs,z),wm*(h[:-1]-h[1:])*part*1e-6
NOM=polar.NOM
# what each instrument reads too much, measured against NOAA's analyses of 26 December 2026 and, once more with the air aloft no longer too cold, of 30 December (K; delay in m)
BIAS={'mhs':[-.2,0,-1.0,0,-1.1],'atms':[-.75,-1.1,-1.4,-1.6,-1.7],'ahi':[.13,.16,0],'abi':[.2,.18,.2],'gps':.004}
ERR={'mhs':[1.6,0,1.6,0,2.2],'atms':[1.9,1.8,1.7,1.9,2.4],'ahi':[1.1,1.1,1.3],'abi':[1.1,1.1,1.3],'gps':.010}
def part(u,share,piece=2500000): # big files: pieces spread evenly over the file, with the tables from its start
    import urllib.request
    n=int(urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=60).headers['Content-Length']);m=max(2,int(np.ceil(n*share/piece)))
    if m*piece>=n:return wn.rd(u,t=200)
    return b''.join(wn.rd(u,'%d-%d'%(a,a+piece-1),t=120) for a in np.linspace(0,n-piece,m).astype(int))
def fetch(t0,t1,cache,log=print): # everything measured between two times. Files cover 6 hours each
    os.makedirs(cache,exist_ok=True);O={k:[] for k in('mhs','atms','ahi','abi','gps')};got=[]
    F={'mhs':('1bmhs.tm00.bufr_d',1,lambda b:mw(b,'mhs')),'atms':('atms.tm00.bufr_d',.25,lambda b:mw(b,'atms')),'ahi':('ahicsr.tm00.bufr_d',1,lambda b:geo(b,'ahi')),'abi':('gsrcsr.tm00.bufr_d',.3,lambda b:geo(b,'abi')),'gps':('gpsipw.tm00.bufr_d.nr',1,gps)}
    for c in range(int(t0+3)//6*6,int(t1+3)//6*6+1,6):
        for k,(fn,sh,rd) in F.items():
            for src in('gdas','gfs'):
                t=H0+dt.timedelta(hours=c);f='%s/q%s_%s_%s.npy'%(cache,k,src,t.strftime('%Y%m%d%H'))
                if not os.path.exists(f):
                    try:x=rd(part(NOM+'%s.%s/%s.t%02dz.%s'%(src,t.strftime('%Y%m%d'),src,t.hour,fn),sh));np.save(f,x.astype(np.float64))
                    except Exception as e:
                        if src=='gfs':log('no %s for %s: %s'%(k,t.strftime('%d %Hz'),repr(e)[:60]))
                        continue
                O[k].append(np.load(f));got.append(k+t.strftime('%H'));break
    if not os.environ.get('NOGOES'):
        T_=np.concatenate([x[:,0] for x in O['abi']]) if O['abi'] else np.zeros(0)
        for h in range(int(np.ceil(t0/3))*3,int(t1)+1,3)[-3:]:
            if (np.abs(T_-h)<1).sum()>500:continue
            x=goes(h,cache,log)
            if x is not None:O['abi'].append(x);got.append('GOES pictures of '+(H0+dt.timedelta(hours=h)).strftime('%Hz'))
    log('moisture satellites and GPS stations read:',' '.join(got));return {k:(lambda x:x[(x[:,0]>=t0)&(x[:,0]<t1)])(np.concatenate(v)) for k,v in O.items() if v}
CL=np.array([1000,925,850,750,650,550,450,350,270,200,140.]) # levels of the moisture correction
SG=np.array([.06,.09,.17,.27,.36,.4,.42,.42,.40,.36,.30]) # how far off ln q of the short forecast may be there
def boxes(x,cols,km): # means over boxes: lat, lon (as directions) and the columns asked for
    la,lo=x[:,1],x[:,2];n=int(round(np.pi*6371/km));j=np.clip(((la+90)/180*n).astype(int),0,n-1);m=np.maximum(np.round(2*n*np.cos(np.radians((j+.5)*180/n-90))),3);_,i=np.unique(j*100000+((lo%360)/360*m).astype(int),return_inverse=True);c=np.bincount(i);a=lambda v:np.bincount(i,v)/c;r=np.radians(lo);return np.column_stack([a(la),np.degrees(np.arctan2(a(np.sin(r)),a(np.cos(r))))]+[a(x[:,k]) for k in cols]),c
def add(st,t,D,oc,at,gridfit,share=1.): # corrects the moisture of the state st (in place). Returns text
    lnP=lambda la,lo:np.log(oc.SF)[:,None]+at(st['lnps'],la,lo);S=oc.S;msg=[];R=[];LC=np.log(CL);B=SG[:,None]*SG[None]*np.exp(-(LC[:,None]-LC[None])**2/2/.33**2);keep=[k for k in range(oc.L) if oc.SF[k]*1000>70]
    qs=np.stack([np.log(np.maximum(st['q'][k],1e-8)) for k in keep]);t2=st.get('t2',st['T'][-1])
    def col(la,lo):P=np.exp(np.stack([lnP(la,lo)[k] for k in keep]))/100;ps=np.exp(at(st['lnps'],la,lo))/100;T=np.stack([at(st['T'][k],la,lo) for k in keep]);q=np.exp(np.stack([at(a,la,lo) for a in qs]));return np.vstack([P,ps]),np.vstack([T,at(t2,la,lo)]),np.vstack([q,q[-1]])
    for kind in('mhs','atms','ahi','abi','gps'):
        x=D.get(kind)
        if x is None:continue
        x=x[np.abs(x[:,0]-t)<=(1.5 if kind!='gps' else 1.)]
        if len(x)<40:continue
        for sat in(np.unique(x[:,3]) if kind!='gps' else [0]):
            y=x[x[:,3]==sat] if kind!='gps' else x
            if kind in('mhs','atms'):ch=[0,2,4] if kind=='mhs' else [0,1,2,3,4];y=y[np.isfinite(y[:,[7+c for c in ch]]).all(1)];y=y[(y[:,7]-y[:,11]<-9)&(y[:,5]<58)];b,c=boxes(y,[5]+[7+k for k in ch],140) if len(y) else (np.zeros((0,3)),0)
            elif kind!='gps':ch=[0,1,2];y=y[np.isfinite(y[:,6:9]).all(1)&(y[:,5]>70)&(y[:,4]<62)];y=y[(y[:,5]!=99)|(y[:,9]>at(t2,y[:,1],y[:,2])-6)];b,c=boxes(y,[4,6,7,8],140) if len(y) else (np.zeros((0,3)),0)
            else:ch=[0];y=y[np.isfinite(y[:,5])&(y[:,5]>1.2)];b,c=y[:,[1,2,3,5]],np.ones(len(y))
            if len(b)<20:continue
            la,lo=b[:,0],b[:,1];P,T,q=col(la,lo);mid=(np.log(P[1:])+np.log(P[:-1]))/2;H=[];d=[];e=[]
            i=np.clip(np.searchsorted(-LC,-mid),1,len(CL)-1);f=np.clip((mid-LC[i-1])/(LC[i]-LC[i-1]),0,1) # hats: layer -> two correction levels
            for a,k in enumerate(ch):
                if kind=='gps':zs=at(S['zs'],la,lo)/9.80665;v,J=graddelay(P,T,q,zs,b[:,2]);ok=(np.abs(zs-b[:,2])<250)
                elif kind in('mhs','atms'):land=at(S['land']*1.,la,lo)>.5;v,tr,J=grad(P,T,q,1/np.cos(np.radians(b[:,2])),np.where(land,at(st['ts'],la,lo),at(S['sst'],la,lo)),np.where(land,.94,.75),k,kind);ok=tr<.08
                else:v,tr,J=gradir(P,T,q,1/np.cos(np.radians(b[:,2])),k,IR[kind][k]);ok=tr<.1
                bi=BIAS[kind] if kind=='gps' else BIAS[kind][k];er=ERR[kind] if kind=='gps' else ERR[kind][k];dd=b[:,3+a]-v-bi;ok=ok&(np.abs(dd)<(8 if kind!='gps' else .06));ok=ok&((dd>-4.5) if kind in('mhs','atms') else True);h=np.zeros((len(b),len(CL)));r=np.arange(len(b))
                for l in range(len(J)):np.add.at(h,(r,i[l]-1),J[l]*(1-f[l]));np.add.at(h,(r,i[l]),J[l]*f[l])
                H.append(np.where(ok[:,None],h,0)/er);d.append(np.where(ok,dd,0)/er);e.append(ok);
                if ok.sum()>20:msg.append('%s%s %d %.2f(%+.2f)'%(kind,'' if kind=='gps' else '%d.%d'%(sat%100,k),ok.sum(),np.sqrt(np.mean(dd[ok]**2))*(1000 if kind=='gps' else 1),np.mean(dd[ok])*(1000 if kind=='gps' else 1)))
            H=np.stack(H,1);d=np.stack(d,1);A=np.einsum('nki,ij,nlj->nkl',H,B,H)+np.eye(len(ch))*(1 if kind=='gps' else 1)+(.5 if len(ch)>1 else 0);g=np.linalg.solve(A,d[:,:,None])[:,:,0];z=np.einsum('ij,nkj,nk->ni',B,H,g);K=np.einsum('ij,nkj->nik',B,H);red=1-np.einsum('nik,nkl,nil->ni',K,np.linalg.inv(A),K)/np.diag(B);ok=np.any(e,0);w=np.clip(1-red,0,1);R.append((la[ok],lo[ok],np.clip(z[ok],-1,1),w[ok]))
    if not R:return 'no moisture satellites'
    la,lo,z,w=[np.concatenate([r[i] for r in R]) for i in range(4)];F=[]
    for l in range(len(CL)):
        k=w[:,l]>.05
        if k.sum()<30:F.append(np.zeros(oc.LA.shape));continue
        F.append(gridfit(la[k],lo[k],z[k,l]/1.,np.maximum(w[k,l],.05),((320,.5),(180,.5)))[0])
    F=np.stack(F);p=np.exp(np.log(oc.SF)[:,None,None]+st['lnps'][None])/100;x=np.log(p);i=np.clip(np.searchsorted(-LC,-x),1,len(CL)-1);h=np.clip((x-LC[i-1])/(LC[i]-LC[i-1]),0,1);dq=np.take_along_axis(F,i-1,0)*(1-h)+np.take_along_axis(F,i,0)*h;dq*=np.clip((p-90)/60,0,1);sat_=oc.qsat(st['T'],p*100);st['q']=np.where(p>90,np.minimum(st['q']*np.exp(np.clip(dq*share,-.9,.9)),np.maximum(st['q'],1.0*sat_)),st['q']);return 'moisture %d places, '%len(la)+' '.join(msg)
