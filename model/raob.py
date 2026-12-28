"""Weather balloons of the whole world from NOAA's open collection (NOMADS obsproc, gfs/gdas.tHHz.adpupa: reports only, no model in them).
Germany's shared feed lacks most balloons of China and India and many of Russia and South America; this one has them, about three hours after launch.
fetch(h0,h1,cache) -> rows as dec.sonde gives them (id, lat, lon, time, surface pressure, number of levels, [height, T, T-Td, u, v] on dec.LV)."""
import os,urllib.request,datetime as dt,numpy as np,metar,dec
U='https://nomads.ncep.noaa.gov/pub/data/nccf/com/obsproc/prod/%s.%s/%s.t%02dz.adpupa.tm00.bufr_d';H0=dt.datetime(1970,1,1)
KEEP=set('YEAR MNTH DAYS HOUR MINU RPID CLAT CLON WMOB WMOS PRLC TMDB TMDP WDIR WSPD GP07 GP10 QMAT QMDD QMWN QMGP'.split())
def reports(b): # -> {place: [time, lat, lon, id, levels]}, the parts of one launch put together
    B,D=metar.tables(b);DR={'DRPSTAK':8,'DRP8BIT':8,'DRP1BIT':1,'DRP16BIT':16};O={}
    def comp(L):
        P=[];i=0
        while i<len(L):
            f=L[i]
            if f in D and D[f][0] in DR:P.append((1,DR[D[f][0]],comp([L[i+1]]),D[L[i+1]][0]=='UARLV'));i+=2;continue
            if f in D:P+=comp(D[f][1])
            elif f in B:n,u,sc,rf,w=B[f];P.append((0,w,n if n in KEEP else None,rf,10.**-sc if 'CCITT' not in u else 0))
            i+=1
        return P
    root=next((f for f,v in D.items() if v[0]=='NC002001'),None)
    if not root:return O
    P=comp(D[root][1]);i=0
    while 1:
        i=b.find(b'BUFR',i)
        if i<0:break
        n=int.from_bytes(b[i+4:i+7],'big')
        if b[i+16]!=2 or b[i+17]!=1 or n<30:i+=max(n,4);continue
        p=i+8+int.from_bytes(b[i+8:i+11],'big')
        if b[i+15]&128:p+=int.from_bytes(b[p:p+3],'big')
        ns=int.from_bytes(b[p+4:p+6],'big');p+=int.from_bytes(b[p:p+3],'big')+4;i+=n
        for _ in range(ns):
            m=int.from_bytes(b[p:p+2],'big')
            if m<3:break
            x=int.from_bytes(b[p:p+m],'big');pos=[m*8-16];p+=m;top={};lev=[]
            def walk(P,o):
                for q in P:
                    pos[0]-=q[1]
                    if pos[0]<0:raise EOFError
                    v=(x>>pos[0])&((1<<q[1])-1)
                    if q[0]:
                        for _ in range(v):
                            if q[3]:r={};lev.append(r);walk(q[2],r)
                            else:walk(q[2],o)
                    elif q[2] and v!=(1<<q[1])-1 and q[2] not in o:o[q[2]]=v.to_bytes(q[1]//8,'big').decode('latin1').strip() if q[4]==0 else (v+q[3])*q[4]
            try:walk(P,top)
            except EOFError:pass
            try:t=(dt.datetime(*[int(top[k]) for k in('YEAR','MNTH','DAYS','HOUR')])-H0).total_seconds()/3600;la,lo=top['CLAT'],top['CLON']
            except(KeyError,ValueError):continue
            r=O.setdefault((round(la,1),round(lo,1),round((t+.6)/3)),[t,la,lo,top,[]]);r[4]+=lev
    return O
def rows(b):
    o=[];L=np.log(dec.LV)
    for t,la,lo,top,lev in reports(b).values():
        S={}
        for r in lev: # one line for each pressure
            if not 40<=r.get('PRLC',0)/100<1080:continue
            q=S.setdefault(round(r['PRLC']/10),[r['PRLC']/100]+[np.nan]*5);g=lambda k,m:r[k] if k in r and not 12<=r.get(m,0)<=15 else np.nan
            T,D,z=g('TMDB','QMAT'),g('TMDP','QMDD'),g('GP10','QMGP') if 'GP10' in r else g('GP07','QMGP');w,a=g('WSPD','QMWN'),g('WDIR','QMWN')
            for k,v in enumerate((z/9.80665,T if 150<T<330 else np.nan,T-D if 0<=T-D<60 else np.nan,-w*np.sin(np.radians(a)) if w<130 else np.nan,-w*np.cos(np.radians(a)) if w<130 else np.nan)):
                if q[k+1]!=q[k+1]:q[k+1]=v
        if len(S)<4:continue
        A=np.array([S[k] for k in sorted(S)],float);lp=np.log(A[:,0]) # lowest pressure first
        def I(x):
            m=np.isfinite(x)
            if m.sum()<2:return np.full(len(L),np.nan)
            a,b_=lp[m],x[m];r=np.interp(L,a,b_,left=np.nan,right=np.nan);k=np.clip(np.searchsorted(a,L),1,len(a)-1);near=np.minimum(np.abs(a[k]-L),np.abs(a[k-1]-L));r[(a[k]-a[k-1]>.45)&(near>.004)]=np.nan;return r
        q=np.stack([I(A[:,k]) for k in range(1,6)]);q[0]=np.where((q[0]>-600)&(q[0]<22000),q[0],np.nan);n=np.isfinite(A[:,2]);ps=A[n,0].max() if n.any() else A[-1,0]
        id=top.get('RPID','');id=id if len(id)==5 and id.isdigit() else 's%.1f,%.1f'%(la,lo);o.append([id,round(la,3),round(lo,3),t,round(float(ps),1),len(A),np.round(q,2).tolist()])
    return o
def fetch(h0,h1,cache,log=print):
    os.makedirs(cache,exist_ok=True);R=[];n={}
    for h in range(int(-(-h0//6))*6,int(h1)+1,6):
        t=H0+dt.timedelta(hours=h);b=None
        for m in('gdas','gfs'):
            f='%s/%s_%d'%(cache,m,h)
            try:
                if not os.path.exists(f):b=urllib.request.urlopen(U%(m,t.strftime('%Y%m%d'),m,t.hour),timeout=60).read();open(f,'wb').write(b)
                b=open(f,'rb').read();break
            except Exception as e:b=None
        if b:x=rows(b);R+=x;n[t.strftime('%dT%H')]=len(x)
    log('balloons of the world from NOAA:',n);return R
