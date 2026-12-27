"""Wildfires and their smoke: heat of every fire seen by the two US weather satellites (GOES, every 2 hours through the last day), turned into smoke for the US model.
fetch(t0,cache) -> [lat, lon, megawatts averaged over the day]; write(path,F,us,...) the file for us.c; pack/unpack: the smoke in the air, carried from run to run"""
import numpy as np,os,re,urllib.request,datetime as dt,io,lzma,base64
from concurrent.futures import ThreadPoolExecutor
from threading import Lock
LK=Lock() # the file reader can only do one at a time
H0=dt.datetime(1970,1,1);PM=.025e9 # smoke (fine particles) per megajoule of heat seen: 25 g, in millionths of a gram (dry matter per heat, grams of smoke per kilogram, and the usual factor 3.4 for what satellites miss, as in Europe's fire inventory). Twice that in the northern forests, where the soil burns too
def rd(u,t=60):return urllib.request.urlopen(u,timeout=t).read()
def one(sat,t): # the first scan of an hour -> lat, lon, MW
    import netCDF4
    b='https://noaa-goes%d.s3.amazonaws.com/'%sat;p='ABI-L2-FDCF/%d/%03d/%02d/'%(t.year,t.timetuple().tm_yday,t.hour);k=re.findall(r'<Key>([^<]+)',rd(b+'?list-type=2&max-keys=3&prefix='+p).decode())
    if not k:return None
    q=rd(b+k[0])
    with LK,netCDF4.Dataset('x',memory=q) as h:
        h.set_auto_maskandscale(False);n1=lambda v:float(np.ravel(v)[0])
        M=h['Mask'][:];ok=((M>=10)&(M<=14))|((M>=30)&(M<=34));P=h['Power'][:];ok&=(P>0)&(P<2e4);j,i=np.nonzero(ok);w=np.array([1,1,.8,.5,.3])[M[j,i]%10] # 13, 14: likely false alarms count less
        f=lambda n:h[n][:]*n1(h[n].scale_factor)+n1(h[n].add_offset);x=f('x')[i];y=f('y')[j];g=h['goes_imager_projection'];H=n1(g.perspective_point_height);a=n1(g.semi_major_axis);c=n1(g.semi_minor_axis);l0=n1(g.longitude_of_projection_origin);p=P[j,i]*w
    H+=a;A=np.sin(x)**2+np.cos(x)**2*(np.cos(y)**2+a*a/c/c*np.sin(y)**2);B=-2*H*np.cos(x)*np.cos(y);r=(-B-np.sqrt(np.maximum(B*B-4*A*(H*H-a*a),0)))/2/A;sx,sy,sz=r*np.cos(x)*np.cos(y),-r*np.sin(x),r*np.cos(x)*np.sin(y)
    return np.c_[np.degrees(np.arctan(a*a/c/c*sz/np.hypot(H-sx,sy))),l0-np.degrees(np.arctan2(sy,H-sx)),p].astype(np.float32)
def fetch(t0,cache,log=print,hours=24,east=19,west=18):
    os.makedirs(cache,exist_ok=True);T=[(s,H0+dt.timedelta(hours=int(t0)-h)) for h in range(1,hours+1,2) for s in(east,west)]
    def g(a):
        s,t=a;f='%s/f%d_%s.npy'%(cache,s,t.strftime('%Y%m%d%H'))
        try:
            if not os.path.exists(f):
                x=one(s,t)
                if x is None:return None
                np.save(f,x)
            return np.load(f)
        except Exception as e:return None
    with ThreadPoolExecutor(2) as ex:R=list(ex.map(g,T))
    O=[]
    for s,l in((east,lambda x:x[:,1]>=-103),(west,lambda x:x[:,1]<-103)): # each satellite for its half
        q=[r for r,a in zip(R,T) if a[0]==s and r is not None]
        if not q:q=[r for r,a in zip(R,T) if a[0]!=s and r is not None]
        if q:x=np.concatenate(q);x=x[l(x)];x[:,2]/=len(q);O.append(x)
    if not O:log('no fire pictures');return None
    F=np.concatenate(O);log('fires: %d satellite scans, %d hot spots, %.0f MW in all'%(sum(r is not None for r in R),len(F),F[:,2].sum()));return F
def write(path,F,us,old=None,t0=None,log=print): # old: what unpack gives. The smoke of the last run enters at its own hour
    P=np.zeros((us.NY,us.NX));j,i=us.ll2ij(F[:,0],F[:,1]);j,i=np.rint(j).astype(int),np.rint(i).astype(int);k=(j>3)&(j<us.NY-4)&(i>3)&(i<us.NX-4);np.add.at(P,(j[k],i[k]),F[k,2]);area=(us.DX/us.MM)**2;E=P*PM/area*(1+np.clip((us.LA-45)/4,0,1)) # MW = MJ/s
    h=99.;S=None
    if old and t0 is not None:
        c=[(int(V)-int(t0),a) for V,a in old.items() if -48<=int(V)-int(t0)<=0]
        if c:h,S=max(c,key=lambda x:x[0]);h=float(max(h,-6))
    with open(path,'wb') as f:
        f.write(np.array([h],'<f4').tobytes());f.write(E.astype('<f4').tobytes());f.write(P.astype('<f4').tobytes())
        if S is not None:
            for k in range(us.L):f.write(np.kron(S[min(k//2,len(S)-1)],np.ones((2,2))).astype('<f4').tobytes())
    log('smoke: %d fires on the map, %.0f MW, %s'%((P>5).sum(),P.sum(),'smoke of the last run enters at hour %d'%h if S is not None else 'no smoke from an earlier run'))
def pack(fn,t0,us): # hours 0 and 6 of the run -> {hour: text}
    a=np.fromfile(fn,'<f4').reshape(-1,us.L//2,us.NY//2,us.NX//2);o={}
    for q,x in enumerate(a[:2]):b=np.where(x<.3,0,np.clip(np.rint(np.log(np.maximum(x,.3)/.3)*20)+1,1,255)).astype(np.uint8);o[str(int(t0)+6*q)]=base64.b64encode(lzma.compress(b.tobytes(),preset=9)).decode()
    if sum(map(len,o.values()))>700000:o.pop(str(int(t0)+6),None) # the file must stay small enough to be read with the others
    return o
def unpack(o,us):
    r={}
    for V,b in(o or {}).items():
        try:x=np.frombuffer(lzma.decompress(base64.b64decode(b)),np.uint8).reshape(us.L//2,us.NY//2,us.NX//2);r[int(V)]=np.where(x>0,.3*np.exp((x.astype(np.float32)-1)/20),0)
        except Exception:pass
    return r
