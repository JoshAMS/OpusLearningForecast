"""Radar pictures (Weather Service MRMS, every 2 minutes) for OLF-Rapid: not only how much rain fell, but what hangs in the air.
 rain that reaches the ground; echoes aloft with nothing below (rain or snow that dries up on its way: a dry layer or the edge of a dry slot); no echo at all (dry slot, clear air).
 From the pictures of the last 40 minutes it works out where every echo is moving, and carries them on for up to an hour and a half, trusted as far as the same trick would have worked half an hour ago.
slots(...) -> pieces of time, each with five maps on the model's grid: rain (mm an hour, -1 unknown), share with echo aloft, share without any echo, top of the echo (km above sea), what falls up there (mm an hour). file() writes them for us.c"""
import numpy as np,os,re,urllib.request,gzip,datetime as dt,radar as rr
from scipy.ndimage import map_coordinates,gaussian_filter,maximum_filter
H0=dt.datetime(1970,1,1);U='https://mrms.ncep.noaa.gov/2D/%s/';_L={};KM=4.83 # KM: size of the model's cells, set by whoever calls (4.83 km Rapid, 9.66 km the long run)
def names(prod): # {time: file} of the last day
    if prod not in _L:
        b=urllib.request.urlopen(U%prod,timeout=60).read().decode('latin1');_L[prod]={dt.datetime.strptime(m,'%Y%m%d-%H%M%S'):n for n,m in re.findall(r'"(MRMS_%s_[\d.]+_(\d{8}-\d{6})\.grib2\.gz)"'%prod,b)}
    return _L[prod]
def pic(prod,t,cache,tol=4): # the picture nearest to t, not later than a minute after it
    import eccodes as E
    N=names(prod);k=[x for x in N if -tol*60<=(x-t).total_seconds()<=60]
    if not k:raise LookupError('no %s near %s'%(prod,t.strftime('%H:%M')))
    n=N[max(k)];f='%s/%s'%(cache,n)
    if not os.path.exists(f):b=urllib.request.urlopen(U%prod+n,timeout=60).read();gzip.decompress(b);open(f,'wb').write(b)
    h=E.codes_new_from_message(gzip.decompress(open(f,'rb').read()));v=E.codes_get_array(h,'values').astype(np.float32);E.codes_release(h);return v.reshape(3500,7000)
def cells(v,grid,shape,known): # means over the model's cells; v already without missing values. known: share that must be seen
    s=2 if KM<3.6 else 3 if KM<7 else 7;c=lambda a:a[:3500//s*s,:7000//s*s].reshape(3500//s,s,7000//s,s).mean((1,3));q=[(55-grid[0])*100/s-.5,(grid[1]+130)*100/s-.5];return map_coordinates(c(v),q,order=1,cval=0).astype(np.float32),map_coordinates(c(known.astype(np.float32)),q,order=1,cval=0)>.6
def look(t,grid,shape,cache,rate=True): # one moment: rain rate, echo strength (dBZ), top (km), seen
    Z=pic('MergedReflectivityQCComposite',t,cache);Q=pic('RadarQualityIndex',t,cache,8);T=pic('EchoTop_18',t,cache);kn=(Z>-900)&(Q>=.3)
    z,ok=cells(np.where(Z>-30,10**(Z/10),0),grid,shape,kn);has=T>0;top,_=cells(np.where(has,T,0),grid,shape,kn);sh,_=cells(has*1.,grid,shape,kn);r=None
    if rate:R=pic('PrecipRate',t,cache);r,k2=cells(np.maximum(R,0),grid,shape,(R>=0)&(Q>=.3));r=np.where(k2,r*rr.RATE.get(tuple(shape),1),-1) # as the gauges of the last hours say
    return dict(r=r,z=np.where(ok,10*np.log10(np.maximum(z,1e-2)),-99).astype(np.float32),top=np.where(sh>.02,top/np.maximum(sh,.02),0).astype(np.float32),ok=ok)
def kinds(P): # share of the pictures with an echo aloft, and without any echo near
    a=np.mean([np.clip((p['z']-4)/11,0,1)*p['ok'] for p in P],0);c=np.mean([(maximum_filter(p['z'],3)<2)&p['ok'] for p in P],0);n=sum((p['top']>0)*1. for p in P);top=sum(p['top'] for p in P)/np.maximum(n,1);e=np.mean([np.minimum((10**(np.minimum(p['z'],40)/10)/200)**.625,4)*(p['z']>5)*p['ok'] for p in P],0);return a.astype(np.float32),c.astype(np.float32),top.astype(np.float32),e.astype(np.float32) # last: how much falls up there, mm an hour
def flow(a,b): # movement from picture a to picture b, in cells
    import cv2
    f=lambda p:np.clip(gaussian_filter(np.clip(p['z'],0,50),1.2)*5,0,255).astype(np.uint8);o=cv2.DISOpticalFlow_create(cv2.DISOPTICAL_FLOW_PRESET_MEDIUM);o.setFinestScale(1);A,B=f(a),f(b);v=o.calc(A,B,None);w=(np.minimum(A,B)>25)*1.;return v,w
def motion(P,step): # P: pictures, oldest first, step minutes apart. -> cells a minute, smooth
    S=0;W=0
    for k in range(len(P)-1):
        v,w=flow(P[k],P[k+1]);sp=np.hypot(v[...,0],v[...,1])*KM/step*60;w=w*(sp<160)*(k+1);S=S+v/step*w[...,None];W=W+w # faster than 160 km/h: not a movement
    m=np.array([(S[...,q]).sum()/max(W.sum(),1) for q in(0,1)]);out=[]
    for q in(0,1):
        s=W.max()*.004+1e-6;x=np.zeros_like(W)
        g1,g2=14*4.83/KM,45*4.83/KM;n1,d1=gaussian_filter(S[...,q],g1),gaussian_filter(W,g1);n2,d2=gaussian_filter(S[...,q],g2),gaussian_filter(W,g2);wide=(n2+s*m[q])/(d2+s);out.append((n1+s*8*wide)/(d1+s*8))
    return np.stack(out,-1),W.sum()
def carry(f,V,minutes,order=1,cval=0.):
    ny,nx=f.shape;J,I=np.mgrid[:ny,:nx].astype(float);y,x=J-V[...,1]*minutes,I-V[...,0]*minutes
    for _ in range(2):y,x=J-map_coordinates(V[...,1],[y,x],order=1,mode='nearest')*minutes,I-map_coordinates(V[...,0],[y,x],order=1,mode='nearest')*minutes
    return map_coordinates(f,[y,x],order=order,cval=cval)
def ahead(t0,now,grid,shape,cache,log=print,far=90): # carries the newest pictures on. -> slots after the newest picture
    n=(now-dt.timedelta(minutes=4)).replace(second=0,microsecond=0);n-=dt.timedelta(minutes=n.minute%2);P=[look(n-dt.timedelta(minutes=m),grid,shape,cache,rate=m in(0,30)) for m in(50,40,30,20,10,0)]
    V0,_=motion(P[:3],10);e=carry(np.clip(P[2]['z'],0,60),V0,30);o=np.clip(P[5]['z'],0,60);p=np.clip(P[2]['z'],0,60);k=P[5]['ok']&P[2]['ok']&((o>5)|(e>5)|(p>5))
    if k.sum()<300*(4.83/KM)**2:log('storm tracking: next to no echoes');good=still=0
    else:good,still=[float(np.corrcoef(x[k],o[k])[0,1]) for x in(gaussian_filter(e,1),gaussian_filter(p,1))]
    V,w=motion(P[2:],10);sp=np.hypot(V[...,0],V[...,1])*60*KM/1.609 # miles an hour
    q=float(np.clip(good,0,.95));S=[];z=P[5];lead0=(n-t0).total_seconds()/60;m=0
    if q>.3:
        while m<far:
            l=m+7.5;wt=q**(l/30.)
            if wt<.3:break
            r=carry(np.where(z['r']>=0,z['r'],0),V,l);kn=carry(((z['r']>=0)&z['ok'])*1.,V,l)>.7;zz=carry(np.maximum(z['z'],-10),V,l,cval=-10);tp=carry(z['top'],V,l);th=carry((z['top']>0)*1.,V,l)
            s=l/40;r,zz=[gaussian_filter(x,s) for x in(r,zz)] # small echoes live short
            a,c,top,fl=kinds([dict(z=np.where(kn,zz,-99),ok=kn,top=np.where(th>.3,tp/np.maximum(th,.3),0))]);S.append((lead0/60+m/60,lead0/60+(m+15)/60,wt,np.where(kn,r,-1),a,c*kn,top,fl));m+=15
    k=z['ok']&(z['z']>5);log('storm tracking: echoes move %.0f mph (typical), half an hour ahead it would have matched %.2f (standing still %.2f); used for %d minutes'%(np.median(sp[k]) if k.any() else 0,good,still,m));return S,lead0/60
def slots(t0,hours,now,grid,shape,cache,rain=None,log=print,nowcast=True): # t0: start of the forecast (datetime), hours: how far back, rain: {hour offset: mm in the hour up to it}
    os.makedirs(cache,exist_ok=True);S=[];n=0
    for h in range(-hours+1,1):
        r=rain.get(h) if rain else None;P=[]
        for m in(45,30,15,0):
            try:P.append(look(t0+dt.timedelta(hours=h,minutes=-m),grid,shape,cache,rate=False))
            except Exception as e:log('radar picture missing:',repr(e)[:90]) if not n else None;n+=1
        if P:K=kinds(P)
        else:K=[np.zeros(shape,np.float32)]*4
        if r is None:r=np.full(shape,-1,np.float32)
        S.append((h-1.,float(h),1.,r,*K))
    e=0.
    if now is not None:
        for k in range(1,17): # since the start: every quarter of an hour
            t=t0+dt.timedelta(minutes=15*k)
            if t>now-dt.timedelta(minutes=4):break
            try:
                P=[look(t-dt.timedelta(minutes=m),grid,shape,cache) for m in(8,0)];k_=(P[0]['r']>=0)&(P[1]['r']>=0);S.append((k/4-.25,k/4,1.,np.where(k_,(P[0]['r']+P[1]['r'])/2,-1).astype(np.float32),*kinds(P)));e=k/4
            except Exception as x:log('no radar picture since the start:',repr(x)[:90]);break
        if nowcast:
            try:
                A,l0=ahead(t0,now,grid,shape,cache,log);A=[(max(a[0],e),*a[1:]) for a in A if a[1]>e+.02]
                if A:A[0]=(e,*A[0][1:])
                S+=A
            except Exception as x:log('NOTE storms not tracked:',repr(x)[:160])
    s=[q for q in S if q[1]<=0 and (q[3]>=0).any()]
    if s:x=s[-1];k=x[3]>=0;log('radar pictures: of the area seen in the last hour %.1f %% rain at the ground, %.1f %% echo aloft but dry below, %.1f %% no echo'%(100*(x[3][k]>=.1).mean(),100*((x[4]>.35)&(x[3]<.1))[k].mean(),100*(x[5]>.7)[k].mean()))
    return S
def file(S,path):
    with open(path,'wb') as f:
        f.write(np.array([-len(S)],'<f4').tobytes());f.write(np.array([[s[0],s[1],s[2]] for s in S],'<f4').tobytes())
        for s in S:
            for a in s[3:]:f.write(np.asarray(a,'<f4').tobytes())
