"""Decodes the world's shared weather reports (WMO BUFR) from DWD open data into small tables. Observations only."""
import sys,math,glob,json,numpy as np,eccodes as E
from multiprocessing import Pool
LV=np.array([1000,925,850,700,500,400,300,250,200,150,100,70,50.])
M=E.CODES_MISSING_DOUBLE
def arr(h,k):
    try:return np.asarray(E.codes_get_array(h,k),float)
    except E.CodesInternalError:return None
def one(h,k,d=None):
    try:v=E.codes_get(h,k)
    except E.CodesInternalError:return d
    return d if v in(E.CODES_MISSING_LONG,M) or (isinstance(v,float) and abs(v)>1e20) else v
def when(y,m,d,H,mi):
    import datetime as D
    try:return round((D.datetime(int(y),int(m),int(d),int(H)%24,int(mi or 0)%60)-D.datetime(1970,1,1)).total_seconds()/3600,3)
    except Exception:return None
def msgs(f):
    with open(f,'rb') as fh:
        while 1:
            try:h=E.codes_bufr_new_from_file(fh)
            except Exception:continue
            if h is None:return
            yield h
            E.codes_release(h)
def sonde(f):
    o=[]
    for h in msgs(f):
        try:
            E.codes_set(h,'skipExtraKeyAttributes',1);E.codes_set(h,'unpack',1);n=one(h,'numberOfSubsets',1)
            if n!=1:
                if one(h,'compressedData',0):continue
            la,lo=one(h,'#1#latitude'),one(h,'#1#longitude');t=when(*[one(h,'#1#'+k,0) for k in('year','month','day','hour','minute')])
            p,z,T,Td,dd,ff=[arr(h,k) for k in('pressure','nonCoordinateGeopotentialHeight','airTemperature','dewpointTemperature','windDirection','windSpeed')]
            if la is None or t is None or p is None or T is None:continue
            N=min(len(x) for x in(p,T,Td,dd,ff) if x is not None);g=lambda x:np.where(np.abs(x[:N])>1e9,np.nan,x[:N]) if x is not None and len(x)>=N else np.full(N,np.nan);p,z,T,Td,dd,ff=map(g,(p,z,T,Td,dd,ff));ok=np.isfinite(p)&(p>4000)&(p<108000)
            if ok.sum()<4:continue
            p,z,T,Td,dd,ff=[x[ok] for x in(p,z,T,Td,dd,ff)];i=np.argsort(-p,kind='stable')
            if np.mean(np.diff(p)<=0)<.8 and len(p)>40:continue
            p,z,T,Td,dd,ff=[x[i] for x in(p,z,T,Td,dd,ff)];lp=np.log(p/100);L=np.log(LV)
            def I(x,ang=False,gap=.12):
                m=np.isfinite(x)
                if m.sum()<2:return np.full(len(L),np.nan)
                a,b=lp[m][::-1],x[m][::-1];r=np.interp(L,a,b,left=np.nan,right=np.nan);k=np.clip(np.searchsorted(a,L),1,len(a)-1);near=np.minimum(np.abs(a[k]-L),np.abs(a[k-1]-L));r[(a[k]-a[k-1]>.45)&(near>.004)]=np.nan;return r
            T=np.where((T>150)&(T<330),T,np.nan);ff=np.where(ff<130,ff,np.nan);u,v=-ff*np.sin(np.radians(dd)),-ff*np.cos(np.radians(dd))
            q=np.stack([I(z),I(T),I(np.where((T-Td>=0)&(T-Td<60),T-Td,np.nan)),I(u),I(v)]);
            q[0]=np.where((q[0]>-600)&(q[0]<22000),q[0],np.nan);ps=float(p[0]/100)
            wmo=(one(h,'#1#blockNumber'),one(h,'#1#stationNumber'));id='%02d%03d'%wmo if None not in wmo else 's%.1f,%.1f'%(la,lo);o.append([id,round(la,3),round(lo,3),t,round(ps,1),len(p),np.round(q,2).tolist()])
        except E.CodesInternalError:continue
    return o
def surf(f): # land, ship and buoy reports: id, lat, lon, height, time, sea-level pressure, 2 m temperature, dew point, u, v, rain (mm, hours)
    o=[]
    for h in msgs(f):
        try:
            E.codes_set(h,'skipExtraKeyAttributes',1);E.codes_set(h,'unpack',1);n=one(h,'numberOfSubsets',1);comp=one(h,'compressedData',0)
            K={'la':'latitude','lo':'longitude','P':'pressureReducedToMeanSeaLevel','T':'airTemperature','D':'dewpointTemperature','dd':'windDirection','ff':'windSpeed','y':'year','m':'month','d':'day','H':'hour','mi':'minute','b':'blockNumber','s':'stationNumber','e':'heightOfStationGroundAboveMeanSeaLevel','ps':'nonCoordinatePressure','R':'totalPrecipitationOrTotalWaterEquivalent'}
            if comp or n==1:
                V={}
                for k,q in K.items():
                    a=arr(h,'#1#'+q)
                    if a is None:a=arr(h,q) if n==1 else None
                    V[k]=np.full(n,np.nan) if a is None or not len(a) else np.where(np.abs(a)>1e9,np.nan,np.resize(a,n) if len(a) in(1,n) else np.full(n,a[0] if n==1 else np.nan))
            else:
                V={}
                for k,q in K.items():
                    a=[]
                    for i in range(1,n+1):pass
                    V=None;break
            if V is None: # several uncompressed subsets: take them out one by one
                o+=subsets(h,n,K);continue
            o+=rows(V,n)
        except E.CodesInternalError:continue
    return o
def rows(V,n):
    o=[]
    for i in range(n):
        g=lambda k:float(V[k][i]) if np.isfinite(V[k][i]) else None
        la,lo=g('la'),g('lo')
        if la is None or lo is None or g('y') is None or g('H') is None:continue
        t=when(g('y'),g('m') or 0,g('d') or 0,g('H'),g('mi') or 0)
        if t is None:continue
        P,T,D,dd,ff=g('P'),g('T'),g('D'),g('dd'),g('ff');P=P/100 if P and 88000<P<109000 else None;T=T-273.15 if T and 180<T<330 else None;D=D-273.15 if D and 170<D<310 else None;u=v=None
        if ff is not None and ff<70 and dd is not None:u,v=-ff*math.sin(math.radians(dd)),-ff*math.cos(math.radians(dd))
        if P is None and T is None and u is None:continue
        ps=g('ps');b,s=g('b'),g('s');o.append(['%02d%03d'%(b,s) if b and s is not None else '%.2f,%.2f'%(la,lo),round(la,3),round(lo,3),g('e'),t,None if P is None else round(P,1),None if T is None else round(T,1),None if D is None else round(D,1),None if u is None else round(u,1),None if v is None else round(v,1),None if not ps or not 45000<ps<109000 else round(ps/100,1)])
    return o
def subsets(h,n,K):
    o=[]
    for i in range(1,n+1):
        try:
            E.codes_set(h,'extractSubset',i);E.codes_set(h,'doExtractSubsets',1);c=E.codes_clone(h);E.codes_set(c,'skipExtraKeyAttributes',1);E.codes_set(c,'unpack',1);V={}
            for k,q in K.items():a=arr(c,'#1#'+q);V[k]=np.array([np.nan if a is None or not len(a) or abs(a[0])>1e9 else a[0]])
            o+=rows(V,1);E.codes_release(c)
        except E.CodesInternalError:continue
    return o
if __name__=='__main__':
    import time
    for name,fn,d in(('sonde',sonde,'rs'),('ship',surf,'sh'),('synop',surf,'sy')):
        t0=time.time();F=sorted(glob.glob(d+'/*'))
        with Pool(2) as p:R=[x for r in p.imap_unordered(fn,F,4) for x in r]
        json.dump(R,open(name+'.json','w'));print(name,len(F),'files',len(R),'reports','%.0f s'%(time.time()-t0),flush=True)
