"""Fetches the newest shared weather reports from DWD open data and keeps the useful part: balloons, land stations, ships and buoys."""
import re,os,html,json,base64,lzma,urllib.request,urllib.parse,datetime as dt,concurrent.futures as cf,numpy as np
from multiprocessing import Pool
import dec
B='https://opendata.dwd.de/weather/weather_reports/';D=(('rs','radiosonde/bufr/',dec.sonde),('sh','ship/bufr/',dec.surf),('sy','synoptic/international/',dec.surf))
ep=dt.datetime(1970,1,1)
def rd(u,t=90):
    for k in range(3):
        try:return urllib.request.urlopen(u,timeout=t).read()
        except Exception as e:x=e
    raise x
def fetch(folder,since,until,log=print): # hours since 1970
    out={}
    for k,d,fn in D:
        o=folder+'/'+k;os.makedirs(o,exist_ok=True)
        try:L=[html.unescape(x) for x in re.findall(r'href="([^"]+)"',rd(B+d).decode('utf8','ignore'))]
        except Exception as e:log('NOTE',d,'not reachable:',str(e)[:80]);out[k]=[];continue
        F=[];loc={}
        if os.environ.get('NOW'):loc={n:o+'/'+n for n in os.listdir(o)};L=list(loc) # tests with saved files
        for n in L:
            m=re.search(r'_(\d{14})_bda01',n)
            if 'bufr' in n and m and since-.1<=(dt.datetime.strptime(m[1],'%Y%m%d%H%M%S')-ep).total_seconds()/3600<=until:F.append(n)
        def g(n):
            if n in loc:return loc[n]
            p=o+'/'+re.sub(r'[^A-Za-z0-9._-]','_',urllib.parse.unquote(n))
            if not os.path.exists(p):
                try:b=rd(B+d+n)
                except Exception:return None
                open(p,'wb').write(b)
            return p
        with cf.ThreadPoolExecutor(8) as ex:P=[p for p in ex.map(g,F) if p]
        with Pool(2) as p:R=[x for r in p.imap_unordered(fn,P,4) for x in r]
        out[k]=R;log(d,len(P),'files,',sum(map(os.path.getsize,P))>>20,'MB,',len(R),'reports')
    return out
def balloons(R): # best report of each launch -> {step hour (multiple of 3): [[id,lat,lon,surface pressure,[z,T,Td dep,u,v] on dec.LV]]}
    best={}
    for r in R:
        q=np.array(r[6],float);n=np.isfinite(q[1]).sum()
        if n<2:continue
        # each height must fit the thickness given by its own temperatures
        z,T=q[0],q[1];lp=np.log(dec.LV);last=None
        for i in range(len(z)):
            if not(np.isfinite(z[i]) and np.isfinite(T[i])):continue
            if last is not None and abs(z[i]-z[last]-287.04/9.80665*.5*(T[i]+T[last])*(lp[last]-lp[i]))>25+70*(lp[last]-lp[i]):q[0,i]=np.nan;continue
            last=i
        h=int(round((r[3]+.6)/3)*3);k=(r[0],h)
        if k not in best or n>best[k][0]:best[k]=(n,[r[0],r[1],r[2],r[4],np.where(np.isfinite(q),np.round(q,1),np.nan).tolist()])
    o={}
    for (i,h),(n,x) in best.items():o.setdefault(h,[]).append(x)
    return o
COL=8 # lat, lon, pressure, temperature, dew point, height, kind (1 land, 0 sea), minutes from the hour
def surface(land,sea): # nearest report of each station to every 3-hour step -> {hour: int16 table}
    best={}
    for kind,R in((1,land),(0,sea)):
        for r in R:
            h=int(round(r[4]/3)*3);d=abs(r[4]-h);k=(kind,r[0],h)
            if d<=1.5 and (r[5] is not None or r[6] is not None) and (k not in best or d<best[k][0] or (d==best[k][0] and best[k][1][5] is None)):best[k]=(d,r)
    o={};n=lambda x,s:-32000 if x is None else int(round(x*s))
    for (kind,i,h),(d,r) in best.items():
        el=r[3] if r[3] is not None and -500<r[3]<8000 else (0 if kind==0 else None)
        P=r[5] if r[5] and 900<r[5]<1085 else None
        if kind==0 and P is None and r[10] and 930<r[10]<1060:P=r[10]
        o.setdefault(h,[]).append([n(r[1],100),n((r[2]+180)%360-180,100),n(P,10),n(r[6],10),n(r[7],10),n(el,1),kind,int(d*60)])
    return {h:np.array(v,np.int16) for h,v in o.items()}
def pack(t):return base64.b64encode(lzma.compress(np.asarray(t[np.lexsort((t[:,1],t[:,0]))],np.int16).T.tobytes(),preset=6)).decode()
def unpack(s):return np.frombuffer(lzma.decompress(base64.b64decode(s)),np.int16).reshape(COL,-1).T.copy()
def merge(a,b): # newer table b fills up or replaces a
    if a is None:return b
    k={(x[0],x[1],x[6]):x for x in a.tolist()}
    for x in b.tolist():
        q=k.get((x[0],x[1],x[6]))
        if q is None or x[7]<=q[7]:k[(x[0],x[1],x[6])]=x
    return np.array(list(k.values()),np.int16)
