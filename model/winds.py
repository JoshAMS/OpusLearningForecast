"""Winds measured from satellites (cloud and vapor drift, ocean radar), radars, profilers, aircraft, ships and buoys, gathered into averages the analysis can use.
Observations only: of NOAA's files just the observed values and quality marks are read, never the forecast or analysis values stored beside them.
Sources: NOAA obsproc 'prepbufr' (radar on the ocean, ships, profiles, planes; every 6 h, 3 h late) and 'satwnd' of the same place (hourly Meteosat, Himawari and polar winds with a quality
index: the first 44 of 100 MB; the rest is GOES), GOES-18/19 winds straight from NOAA's hourly files (25 to 45 min late)."""
import os,re,io,json,threading,time,base64,lzma,ctypes,subprocess,urllib.request,datetime as dt,concurrent.futures as cf,numpy as np
W=os.path.dirname(os.path.abspath(__file__))+'/';H0=dt.datetime(1970,1,1);day=lambda h:H0+dt.timedelta(hours=float(h));RE=6371.
NOM='https://nomads.ncep.noaa.gov/pub/data/nccf/com/obsproc/prod/';GOES=('goes19','goes18')
KIND={'sat':1,'polar':2,'scat':3,'radar':4,'plane':5,'ship':6,'balloon':7} # the last column of the tables
BOX=float(os.environ.get('BOX',300)) # km, size of the averaging boxes
EDGE=np.array([1100,930,790,650,550,450,350,275,225,175,125,75]) # hPa: averages never mix these layers
def rd(u,rng=None,t=60,tries=3):
    for k in range(tries):
        try:return urllib.request.urlopen(urllib.request.Request(u,headers={'Range':'bytes=%s'%rng} if rng else {}),timeout=t).read()
        except urllib.error.HTTPError as e:
            if e.code in(403,404):raise
            x=e
        except Exception as e:x=e
        time.sleep(1+k)
    raise x
# ---- BUFR with its own tables ----
NS=26;HD=8;LIBL=threading.Lock()
SL={k:i for i,k in enumerate('XOB YOB DHR ELV TYP'.split())};SL|={k:i+HD for i,k in enumerate('POB PQM UOB VOB WQM XDR YDR HRDR QIFN'.split())}
SP={'CLONH':0,'CLATH':1,'CLON':0,'CLAT':1,'DAYS':2,'HOUR':3,'MINU':4,'SAID':5,'PRLC':8,'PCCF':9,'UWND':10,'VWND':11,'WDIR':12,'WSPD':13}
OP=np.dtype([('op','i4'),('w','i4'),('slot','i4'),('len','i4'),('ref','f8'),('sc','f8')],align=True)
def lib():
  with LIBL:
    if not hasattr(lib,'x'):
        if not os.path.exists(W+'wnd.so') or os.path.getmtime(W+'wnd.so')<os.path.getmtime(W+'wnd.c'):subprocess.run(['gcc','-w','-O3','-fsigned-char','-shared','-fPIC',W+'wnd.c','-o',W+'wnd.so','-lm'],check=True)
        lib.x=ctypes.CDLL(W+'wnd.so');lib.x.decode.restype=ctypes.c_long
    return lib.x
def tables(b):
    A,B,D={},{},{};i=b.find(b'BUFR')
    while i>=0 and b[i+16]!=11:i=b.find(b'BUFR',i+4)
    while i>=0 and b[i+16]==11:
        n=int.from_bytes(b[i+4:i+7],'big');p=i+8+int.from_bytes(b[i+8:i+11],'big')
        if b[i+15]&128:p+=int.from_bytes(b[p:p+3],'big')
        p+=int.from_bytes(b[p:p+3],'big')+4;s=lambda n:b[p:p+n].decode('latin1');m=b[p];p+=1
        for _ in range(m):A[s(3)]=b[p+3:p+67].decode('latin1').strip();p+=67
        m=b[p];p+=1
        for _ in range(m):B[s(6)]=(b[p+6:p+14].decode('latin1').strip(),b[p+70:p+94].decode('latin1').strip(),int(b[p+94:p+98]),int(b[p+98:p+109]),int(b[p+109:p+112]));p+=112
        m=b[p];p+=1
        for _ in range(m):k=b[p+70];D[s(6)]=(b[p+6:p+14].decode('latin1').strip(),[b[p+71+6*j:p+77+6*j].decode() for j in range(k)]);p+=71+6*k
        i=b.find(b'BUFR',i+n)
    return A,B,D
def decode(b,types,slots,cap=1500000): # -> records of NS values (see SL, SP) for the wanted message types
    A,B,D=tables(b);P=[];st=np.zeros(256,np.int32);en=np.zeros(256,np.int32);root={v[0]:k for k,v in D.items()}
    def holds(f):return f in D and (D[f][0]=='P__EVENT' or any(holds(x) for x in D[f][1] if x in D and D[x][1][:1]!=['101000']))
    def seq(L):
        i=ds=dw=0
        while i<len(L):
            f=L[i]
            if f[0]=='2':
                y=int(f[3:]);assert f[:3] in('201','202','207'),f
                if f[:3]=='207':ds=y
                if f[:3]=='201':dw=y-128 if y else 0
                if f[:3]=='202':raise ValueError(f)
                i+=1
            elif f in D and D[f][0][:3]=='DRP': # what follows is repeated a counted number of times
                w={'DRPSTAK':8,'DRP8BIT':8,'DRP1BIT':1,'DRP16BIT':16}[D[f][0]];k=len(P);P.append(None);seq([L[i+1]]);P[k]=(1,w,int(D[f][0]!='DRPSTAK' and w>1 and holds(L[i+1])),len(P)-k-1,0,0);i+=2
            elif f[0]=='1':n=int(f[1:3]);k=len(P);P.append(None);seq(L[i+1:i+1+n]);P[k]=(2,int(f[3:]),0,len(P)-k-1,0,0);i+=1+n
            elif f in D:seq(D[f][1]);i+=1
            else:
                n,u,sc,rf,w=B[f];i+=1
                if 'CCITT' in u:P.append((3,w,-1,0,0,0));continue
                if 'TABLE' not in u:sc+=ds;rf*=10**ds;w+=(10*ds+2)//3+dw
                P.append((0,w,slots.get(n,-1),0,rf,10.**-sc))
    for a,v in A.items():
        n=v.split()[0]
        if n in types and n in root:k=int(n[-3:]) if n[:2]=='NC' else int(a);st[k]=len(P);seq(D[root[n]][1]);en[k]=len(P)
    P=np.array(P,OP);o=np.empty((cap,NS+1),np.float32);p=lambda a:a.ctypes.data_as(ctypes.c_void_p);n=lib().decode(b,ctypes.c_longlong(len(b)),p(P),p(st),p(en),p(o),ctypes.c_long(cap));return o[:n]
def prep(b,c,log=None): # one prepbufr file of cycle c (hours since 1970) -> lat, lon, p, u, v, hour, kind
    r=decode(b,('AIRCFT','AIRCAR','SATWND','PROFLR','VADWND','SFCSHP','ASCATW','ADPUPA'),SL);g=lambda k:r[:,SL[k]];y=g('TYP').astype(int);k=np.zeros(len(r),int)
    for a,z,n in((240,260,'sat'),(290,291,'scat'),(223,224,'radar'),(224,225,'radar'),(228,229,'radar'),(230,235,'plane'),(280,280,'ship'),(282,282,'ship'),(221,221,'balloon'),(232,232,'balloon')):k[(y>=a)&(y<=z)]=KIND[n]
    # quality mark 0 to 3: kept by NOAA's checks; above: rejected, or not for use
    ok=(k>0)&(g('WQM')<=3)&np.isfinite(g('UOB')+g('VOB')+g('POB'));r,k,y=r[ok],k[ok],y[ok];return np.stack([g('YOB'),g('XOB'),g('POB'),g('UOB'),g('VOB'),c+g('DHR'),k,np.where(np.isin(y,(243,253,254)),1.7,1)],1).astype(np.float64)
def drift(b,c): # Meteosat, Himawari and polar winds; the satellite file carries new tables where the message types change
    i=0;cut=[];last=0
    while (i:=b.find(b'BUFR',i))>=0 and i+20<len(b):
        t=b[i+16]
        if t==11 and last!=11:cut.append(i)
        last=t;i+=max(int.from_bytes(b[i+4:i+7],'big'),4)
    o=[];H=lambda r:(dt.datetime(day(c).year,day(c).month,1)-H0).total_seconds()/3600+(r[:,2]-1.)*24+r[:,3]+r[:,4]/60.
    for a,z in zip(cut,cut[1:]+[len(b)]):
        for types,geo in((('NC005044','NC005045','NC005046','NC005067','NC005068','NC005069'),1),(('NC005081','NC005091','NC005080','NC005090'),0)):
            r=decode(b[a:z],types,SP,1200000)
            if not len(r):continue
            g=lambda k:r[:,SP[k]].astype(float);h=H(r);h=np.where(h>c+240,h-24*(day(c).replace(day=1)-dt.timedelta(1)).day,np.where(h<c-240,h+24*((day(c).replace(day=28)+dt.timedelta(5)).replace(day=1)-day(c).replace(day=1)).days,h)) # reports of the neighbouring month
            a_=np.radians(g('WDIR'));q=g('PCCF');ok=(q>=(80 if geo else 60))&(g('WSPD')>0)&(np.abs(h-c)<4)&((geo>0)|(np.abs(g('CLATH'))>55));o.append(np.stack([g('CLATH'),g('CLONH'),g('PRLC')/100,-g('WSPD')*np.sin(a_),-g('WSPD')*np.cos(a_),h,np.full(len(r),KIND['sat' if geo else 'polar']),np.where(g('PRLC')>70000,np.interp(q,[80,92],[1.4,1]),np.interp(q,[80,92],[2.,1])) if geo else q*0+1],1)[ok&np.isfinite(g('PRLC'))])
    return np.concatenate(o) if o else np.zeros((0,8))
def piece(u): # the front part of the big satellite file, up to the GOES winds: messages come in blocks by type, so a few small looks find the end
    q=urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=60);N=int(q.headers['Content-Length']);a,z=0,N
    def typ(p):
        b=rd(u,'%d-%d'%(p,min(p+150000,N)-1));i=b.find(b'BUFR')
        while i>=0 and i+20<len(b):
            j=i+int.from_bytes(b[i+4:i+7],'big')
            if b[i+7]==3 and b[i+16] in(5,11) and (j+4>len(b) or b[j:j+4]==b'BUFR'):return b[i+17] if b[i+16]==5 else 0
            i=b.find(b'BUFR',i+4)
        return -1
    while z-a>400000:
        m=(a+z)//2;t=typ(m)
        if t==0 or 40<=t<=99:a=m
        else:z=m
    z=min(z+100000,N);K=[(p,min(p+12000000,z)) for p in range(0,z,12000000)]
    with cf.ThreadPoolExecutor(4) as ex:return b''.join(ex.map(lambda k:rd(u,'%d-%d'%(k[0],k[1]-1),t=120),K))
LOCK=threading.Lock() # the netCDF library allows only one reader at a time
def goes(b):
    with LOCK:return goes_(b)
def goes_(b):
    import netCDF4
    d=netCDF4.Dataset('x',memory=b);v=lambda k:np.ma.filled(d[k][:].astype(np.float64),np.nan);s,a=v('wind_speed'),np.radians(v('wind_direction'));o=np.stack([v('lat'),v('lon'),v('pressure'),-s*np.sin(a),-s*np.cos(a),v('time')/3600+(dt.datetime(2000,1,1,12)-H0).total_seconds()/3600,np.full(len(s),KIND['sat']),np.ones(len(s))],1);o=o[(v('DQF')==0)&(v('local_zenith_angle')<65)&np.isfinite(o).all(1)];d.close();return o
def ships(R): # ship and buoy winds that obs.fetch already read (its list 'sh')
    a=np.array([(r[1],r[2],1013,r[8],r[9],r[4],KIND['ship'],1) for r in R if r[8] is not None and abs(r[1])<90],float).reshape(-1,8);return a[np.hypot(a[:,3],a[:,4])<45]
# ---- averages ----
E0={1:lambda p:np.interp(p,[250,300,400,500,700,850],[3.4,3.6,4.2,4.2,3.,2.1]),2:lambda p:np.interp(p,[300,900],[2.9,2.5]),3:lambda p:p*0+1.3,4:lambda p:np.interp(p,[500,850],[8.,5.5]),5:lambda p:p*0+3.,6:lambda p:p*0+3.,7:lambda p:p*0+3.}
def frame(la,lo):a,o=np.radians(la),np.radians(lo);z=0*o;return np.stack([np.cos(a)*np.cos(o),np.cos(a)*np.sin(o),np.sin(a)],1),np.stack([-np.sin(o),np.cos(o),z],1),np.stack([-np.sin(a)*np.cos(o),-np.sin(a)*np.sin(o),np.cos(a)],1)
def boxes(la,lo,km=None):
    n=int(round(np.pi*RE/(km or BOX)));j=np.clip(((la+90)/180*n).astype(int),0,n-1);m=np.maximum(np.round(2*n*np.cos(np.radians((j+.5)*180/n-90))),3).astype(int);return j*4000+((lo%360)/360*m).astype(int)
def gather(r,h): # single winds around step h -> one mean wind for each box, layer and kind (as vectors, so that it also works at the poles)
    d=np.abs(r[:,5]-h);s=np.hypot(r[:,3],r[:,4]);r=r[(d<=1.55)&(s<120)&(r[:,2]>75)&(r[:,2]<1090)&(np.abs(r[:,0])<=90)&~((r[:,2]>700)&(s>65))]
    if not len(r):return np.zeros((0,7),np.float32)
    w=1/(1+(r[:,5]-h)**2)/r[:,7]**2;x,e,n=frame(r[:,0],r[:,1]);v=r[:,3:4]*e+r[:,4:5]*n;l=np.searchsorted(-EDGE,-r[:,2]);l[np.isin(r[:,6],(3,6))]=0;key=(boxes(r[:,0],r[:,1])*100+l)*10+r[:,6].astype(int)
    for k in range(3): # winds far from the others of their box are dropped, then the mean is taken again
        u,i,c=np.unique(key,return_inverse=True,return_counts=True);S=np.bincount(i,w);m=lambda q:np.bincount(i,w*q)/S;V=np.stack([m(v[:,j]) for j in range(3)],1);q=((v-V[i])**2).sum(1);s2=m(q)
        if k==2:break
        ok=q<np.maximum(6.*s2[i],16.);key,w,v,x,r=key[ok],w[ok],v[ok],x[ok],r[ok]
    X=np.stack([m(x[:,j]) for j in range(3)],1);X/=np.linalg.norm(X,axis=1)[:,None];la,lo=np.degrees(np.arcsin(np.clip(X[:,2],-1,1))),np.degrees(np.arctan2(X[:,1],X[:,0]));_,e,n=frame(la,lo);p=np.exp(m(np.log(r[:,2])));K=u%10
    E=np.empty(len(u));f=m(r[:,7])
    for k in np.unique(K):j=K==k;b=E0[k](p[j])*f[j];E[j]=np.sqrt(b*b*(.75+.6/np.minimum(c[j],6))+.12*np.minimum(s2[j],40))
    o=np.stack([la,lo,p,(V*e).sum(1),(V*n).sum(1),E,K],1);return o[~((K==1)&(c<2))].astype(np.float32) # a lone cloud wind has no witness
def rows(r,n=6): # the same in strips of the globe, to save memory
    k=boxes(r[:,0],r[:,1])//4000%n;return np.concatenate([gather(r[k==i].astype(float),0) for i in range(n)])
def merge(a,b,km=None): # the same box, layer and kind in both: the mean (the same report twice stays the same)
    if a is None or not len(a):return b
    if (b is None or not len(b)) and not km:return a
    r=np.concatenate([a,b]).astype(float);l=np.searchsorted(-EDGE,-r[:,2]);l[np.isin(r[:,6],(3,6))]=0;k=(boxes(r[:,0],r[:,1],km)*100+l)*10+r[:,6].astype(int);u,i=np.unique(k,return_inverse=True);w=1/r[:,5]**2;S=np.bincount(i,w);m=lambda q:np.bincount(i,w*q)/S;x,e,n=frame(r[:,0],r[:,1]);v=r[:,3:4]*e+r[:,4:5]*n
    X=np.stack([m(x[:,j]) for j in range(3)],1);X/=np.linalg.norm(X,axis=1)[:,None];V=np.stack([m(v[:,j]) for j in range(3)],1);la,lo=np.degrees(np.arcsin(np.clip(X[:,2],-1,1))),np.degrees(np.arctan2(X[:,1],X[:,0]));_,e,n=frame(la,lo);E=np.full(len(u),99.);np.minimum.at(E,i,r[:,5]);return np.stack([la,lo,m(r[:,2]),(V*e).sum(1),(V*n).sum(1),E,u%10],1).astype(np.float32)
Q=(.2,.2,5.,.5,.5,.25,1.) # steps of the saved numbers
def pack(t): # neighbours of one kind and layer follow each other, and only the differences are kept
    t=np.asarray(t,float);q=np.rint(t/Q).astype(np.int32);l=np.searchsorted(-EDGE,-t[:,2]);q=q[np.lexsort((boxes(t[:,0],t[:,1]),l,q[:,6]))];o=[]
    for i in range(7):x=np.diff(q[:,i],prepend=0);x=x*2^(x>>31);o.append((x&255).astype(np.uint8).tobytes()+((x>>8)&255).astype(np.uint8).tobytes())
    return base64.b85encode(lzma.compress(b''.join(o),lzma.FORMAT_RAW,filters=FL)).decode()
FL=[{'id':lzma.FILTER_LZMA2,'preset':9,'lc':0,'lp':0,'pb':0}]
def unpack(s):
    a=np.frombuffer(lzma.decompress(base64.b85decode(s),lzma.FORMAT_RAW,filters=FL),np.uint8).reshape(14,-1).astype(np.int32);o=[]
    for i in range(7):x=a[2*i]|a[2*i+1]<<8;o.append(np.cumsum((x>>1)^-(x&1))*Q[i])
    return np.stack(o,1).astype(np.float32)
def thin(t,km=500): # a coarser copy for the saved state: means of the averages, over bigger boxes
    return merge(t,t[:0],km)
# ---- fetching ----
def fetch(since,until,cache,log=print,seen=None,now=None): # tables for the 3-hourly steps from since to until; seen: names of files already used by earlier runs, grows
    os.makedirs(cache,exist_ok=True);seen=seen if seen is not None else [];ST=list(range(int(-(-since//3)*3),int(until)+1,3));ST+=[ST[-1]+3]*bool(ST);T={};now=now or ((dt.datetime.strptime(os.environ['NOW'],'%Y%m%d%H%M') if os.environ.get('NOW') else dt.datetime.now(dt.timezone.utc).replace(tzinfo=None))-H0).total_seconds()/3600;t0=time.time()
    if not ST:return T
    def keep(n,f): # through the folder of downloads
        p=cache+'/'+n
        if not os.path.exists(p):
            b=f();open(p+'.tmp','wb').write(b);os.replace(p+'.tmp',p)
        return open(p,'rb').read()
    def cyc(c): # everything of NOAA's 6-hourly files
        d,z=day(c).strftime('%Y%m%d'),day(c).hour;o=[];N=[];sat=False
        for what in('drift','prep'):
            if any('%s_%s%02d_%s'%(k,d,z,what) in seen for k in('gdas','gfs')):sat|=what=='drift';continue
            for k,ready in(('gdas',now>c+6.8),('gfs',now>c+2.9)): # the later file is fuller
                n='%s_%s%02d_%s'%(k,d,z,what)
                if not ready:continue
                u=NOM+'%s.%s/%s.t%02dz.'%(k,d,k,z)
                try:
                    b=keep(n,(lambda:rd(u+'prepbufr.nr',t=120)) if what=='prep' else (lambda:piece(u+'satwnd.tm00.bufr_d')));r=(prep if what=='prep' else drift)(b,c)
                    if what=='drift':sat=len(r)>1000
                    elif sat:r=r[r[:,6]!=KIND['sat']] # the same satellite winds came with their quality index
                    o.append(r);N.append(n);break
                except Exception as e:log('NOTE winds',n,str(e)[:90])
        return N,np.concatenate(o) if o else np.zeros((0,8))
    def hour(s,h):
        d=day(h);n='%s_%s'%(s,d.strftime('%Y%m%d%H'))
        if n in seen:return
        try:F=re.findall(r'<Key>([^<]+\.nc)</Key>',rd('https://noaa-%s.s3.amazonaws.com/?list-type=2&prefix=ABI-L2-DMWF/%s/'%(s,d.strftime('%Y/%j/%H'))).decode())
        except Exception as e:log('NOTE winds',n,str(e)[:90]);return
        o=[]
        for f in F:
            try:o.append(goes(keep(f.split('/')[-1],lambda:rd('https://noaa-%s.s3.amazonaws.com/%s'%(s,f)))))
            except Exception as e:log('NOTE winds',f[-60:],str(e)[:90])
        return ([n] if len(F)>=5 and now>h+.9 else []),np.concatenate(o) if o else np.zeros((0,8))
    J=[(cyc,c) for c in range(int((ST[0]-4.5)//6*6),int(ST[-1]+4.5)+1,6) if c-3<ST[-1]+1.5 and c+3>ST[0]-1.5]+[(hour,s,h) for h in range(ST[0]-1,ST[-1]-1) for s in GOES if now>h+.3];cnt={}
    with cf.ThreadPoolExecutor(3) as ex:
        Fu=[ex.submit(*j) for j in J]
        while Fu: # one at a time, and forgotten at once: they are big
            f=next(cf.as_completed(Fu));Fu.remove(f);x=f.result();f=None
            if x is None:continue
            n,r=x;x=None
            seen+=n
            for s in ST:
                if len(r) and r[:,5].min()<s+1.55 and r[:,5].max()>s-1.55:q=r[np.abs(r[:,5]-s)<=1.55];q[:,5]-=s;T.setdefault(s,[]).append(q.astype(np.float32)) # small numbers: millions of them
            for k,v in KIND.items():cnt[k]=cnt.get(k,0)+int((r[:,6]==v).sum())
    out={s:rows(np.concatenate(T.pop(s))) for s in sorted(T)};log('winds: single',{k:v for k,v in cnt.items() if v},'| averages',{day(s).strftime('%dT%H'):len(v) for s,v in out.items()},'%.0f s'%(time.time()-t0));return out
def update(old,since,until,cache,log=print,ships_=None): # one call for a whole run. old: what the last run saved ({'seen':[...],'t':{hour: packed}}) or None -> tables for all steps, what to save
    old=old or {};seen=list(old.get('seen',[]));T={int(h):unpack(x) for h,x in old.get('t',{}).items() if int(h)>=since}
    try:
        for h,t in fetch(since,until,cache,log,seen).items():T[h]=merge(T.get(h),t)
    except Exception as e:log('NOTE winds not fetched:',str(e)[:120])
    if ships_:
        r=ships(ships_)
        for h in range(int(-(-since//3)*3),int(until)+4,3):
            q=gather(r,h) if len(r) else r
            if len(q):T[h]=merge(T.get(h),q)
    return T,seen
def save(T,seen,since): # for the state file, about 60 KB a step
    f=lambda n:(dt.datetime.strptime(re.search(r'\d{10}',n)[0],'%Y%m%d%H')-H0).total_seconds()/3600;return {'seen':[n for n in seen if f(n)>since-12],'t':{str(h):pack(thin(t)) for h,t in sorted(T.items()) if h>=since}}
if __name__=='__main__':
    import sys;a,b=[float(x) for x in sys.argv[1:3]];seen=[];T=fetch(a,b,sys.argv[3],print,seen);print(len(seen),{k:len(pack(v)) for k,v in T.items()})
    for s,t in T.items():print(s,{n:int((t[:,6]==k).sum()) for n,k in KIND.items()});u=unpack(pack(t));print(np.abs(u[np.lexsort(u.T[:2])][:,:3]-np.round(t/np.array(Q))[np.lexsort((np.round(t/np.array(Q))).T[:2])][:,:3]*np.array(Q)[:3]).max(0))
