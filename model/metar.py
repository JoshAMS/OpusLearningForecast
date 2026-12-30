"""US and Canadian airport reports (METAR), hour by hour, from the raw observation files on NOMADS (obsproc, rap.tHHz.adpsfc: reports only, no model in them).
DWD's shared feed has no land stations in the United States at all, so the regional model needs these.
fetch(h0,h1,cache) -> {hour since 1970: float32 table}, columns COL; missing = nan."""
import os,urllib.request,datetime as dt,numpy as np,concurrent.futures as cf
COL='lat lon elev T Td u v slp alt rain wx min'.split() # C, m/s, mb, mm in the hour before, WMO present-weather code, minutes from the hour
U='https://nomads.ncep.noaa.gov/pub/data/nccf/com/obsproc/prod/rap.%s/rap.t%02dz.adpsfc.tm00.bufr_d.nr';H0=dt.datetime(1970,1,1)
def tables(b): # the file carries its own BUFR tables
    B,D={},{};i=b.find(b'BUFR')
    while i>=0 and b[i+16]==11:
        L=int.from_bytes(b[i+4:i+7],'big');p=i+8+int.from_bytes(b[i+8:i+11],'big');p+=int.from_bytes(b[p:p+3],'big')+4;n=b[p];p+=1+67*n;n=b[p];p+=1
        for _ in range(n):B[b[p:p+6].decode()]=(b[p+6:p+14].decode('latin1').strip(),b[p+70:p+94].decode('latin1'),int(b[p+94:p+98]),int(b[p+98:p+109]),int(b[p+109:p+112]));p+=112
        n=b[p];p+=1
        for _ in range(n):f=b[p:p+6].decode();m=b[p+70];D[f]=(b[p+6:p+14].decode('latin1').strip(),[b[p+71+6*k:p+77+6*k].decode() for k in range(m)]);p+=71+6*m
        i=b.find(b'BUFR',i+L)
    return B,D
KEEP={k:i for i,k in enumerate('YEAR MNTH DAYS HOUR MINU RPID CLAT CLON SELV WDIR WSPD TMDB TMDP ALSE PMSL TP01 PRWE'.split())}
def decode(b,hour):
    B,D=tables(b);DR={'DRPSTAK':8,'DRP8BIT':8,'DRP1BIT':1,'DRP16BIT':16};best={}
    def comp(L): # descriptors -> small program: (0,width,slot,ref,scale) element, (1,width of the count,program) repeat
        P=[];i=0
        while i<len(L):
            f=L[i]
            if f in D and D[f][0] in DR:P.append((1,DR[D[f][0]],comp([L[i+1]])));i+=2;continue
            if f in D:P+=comp(D[f][1])
            elif f in B:n,u,sc,rf,w=B[f];P.append((0,w,KEEP.get(n,-1),rf,10.**-sc if 'CCITT' not in u else 0))
            i+=1
        return P
    root=next(f for f,v in D.items() if v[0]=='NC000007');P=comp(D[root][1]);i=0
    while 1:
        i=b.find(b'BUFR',i)
        if i<0:break
        L=int.from_bytes(b[i+4:i+7],'big')
        if b[i+16]!=0 or b[i+17]!=7:i+=L;continue
        p=i+8+int.from_bytes(b[i+8:i+11],'big')
        if b[i+15]&128:p+=int.from_bytes(b[p:p+3],'big')
        ns=int.from_bytes(b[p+4:p+6],'big');p+=int.from_bytes(b[p:p+3],'big')+4;i+=L
        for _ in range(ns):
            n=int.from_bytes(b[p:p+2],'big')
            if n<3:break
            x=int.from_bytes(b[p:p+n],'big');pos=[n*8-16];V=[None]*len(KEEP)
            def walk(P):
                for q in P:
                    if q[0]:
                        pos[0]-=q[1];c=(x>>max(pos[0],0))&((1<<q[1])-1)
                        for _ in range(c):walk(q[2])
                    else:
                        pos[0]-=q[1]
                        if q[2]>=0 and V[q[2]] is None and pos[0]>=0:
                            v=(x>>pos[0])&((1<<q[1])-1)
                            if v!=(1<<q[1])-1:V[q[2]]=v if q[4]==0 else (v+q[3])*q[4]
                    if pos[0]<0:raise EOFError
            try:walk(P)
            except EOFError:pass
            p+=n;y=[V[KEEP[k]] for k in('YEAR','MNTH','DAYS','HOUR','MINU')]
            if None in y or V[5] is None or V[6] is None or V[7] is None:continue
            try:t=(dt.datetime(*map(int,y))-H0).total_seconds()/3600
            except ValueError:continue
            m=(t-hour)*60 # the regular report comes at about 5 to 10 minutes before the hour
            if not -35<=m<=10:continue
            g=lambda k:np.nan if V[KEEP[k]] is None else V[KEEP[k]];ws,wd=g('WSPD'),g('WDIR')
            if ws==0:wd=0.
            r=[V[6],V[7],g('SELV'),g('TMDB')-273.15,g('TMDP')-273.15,-ws*np.sin(np.radians(wd)),-ws*np.cos(np.radians(wd)),g('PMSL')/100,g('ALSE')/100,g('TP01'),g('PRWE'),m];d=abs(m+5)+30*(r[3]!=r[3])+15*(r[8]!=r[8])
            if V[5] not in best or d<best[V[5]][0]:best[V[5]]=(d,r)
    a=np.array([v[1] for v in best.values()],np.float32).reshape(-1,len(COL));a[(a[:,3]<-60)|(a[:,3]>55),3]=np.nan;a[(a[:,8]<900)|(a[:,8]>1080),8]=np.nan;a[(a[:,7]<900)|(a[:,7]>1080),7]=np.nan;a[(a[:,2]>4500)|(a[:,2]<-100),2]=np.nan;return a # a height of 9999 means: not known
def one(h,cache=None):
    c=cache and '%s/metar_%d.npy'%(cache,h)
    if c and os.path.exists(c):return np.load(c)
    t=H0+dt.timedelta(hours=int(h))
    try:b=urllib.request.urlopen(U%(t.strftime('%Y%m%d'),t.hour),timeout=60).read()
    except Exception:return None
    a=decode(b,h)
    if c and len(a)>500:os.makedirs(cache,exist_ok=True);np.save(c,a)
    return a
def fetch(h0,h1,cache=None):
    with cf.ThreadPoolExecutor(3) as ex:R=list(ex.map(lambda h:one(h,cache),range(int(h0),int(h1)+1)))
    return {h:a for h,a in zip(range(int(h0),int(h1)+1),R) if a is not None and len(a)>100}
if __name__=='__main__':
    import sys,time;t=time.time();R=fetch(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
    for h,a in R.items():print(h,H0+dt.timedelta(hours=h),a.shape,'T',np.isfinite(a[:,3]).sum(),'slp',np.isfinite(a[:,7]).sum(),'alt',np.isfinite(a[:,8]).sum(),'rain',(a[:,9]>0).sum(),'min',np.median(a[:,11]))
    print('%.0f s'%(time.time()-t));m=(np.abs(a[:,0]-36)<1)&(np.abs(a[:,1]+79)<1.2);np.set_printoptions(precision=2,suppress=True,linewidth=170);print(a[m][:12])
