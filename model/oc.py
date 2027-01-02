# Opus Core: grid, fixed fields and helpers. One setting picks the resolution: OCRES=255 (32 miles), 170 (45 miles, 24 layers) or 85 (90 miles, 15 layers)
import numpy as np,cv2,glob,subprocess,os,json,re,io,base64,lzma
from scipy.ndimage import gaussian_filter1d,map_coordinates
W=os.path.dirname(os.path.abspath(__file__))+'/';R=287.04;G=9.80665;CP=1004.6;KAP=R/CP;A=6.371e6;RES=int(os.environ.get('OCRES',255))
GRIDS={85:(256,128,[0,.02,.06,.11,.17,.24,.32,.41,.51,.61,.71,.80,.87,.93,.975,1],10,'statics.b64'), # lon, lat, edges of the layers, time step in minutes, fixed fields
      170:(512,256,[0,.012,.035,.065,.10,.135,.17,.205,.24,.28,.325,.375,.43,.49,.55,.61,.67,.73,.79,.845,.89,.93,.962,.985,1],5,'statics170.b64')}
GRIDS[255]=(768,384,GRIDS[170][2],10/3,'statics255.b64') # 32 miles
OLDL={15:GRIDS[85][2],24:GRIDS[170][2]} # layers of states from the older model
SH40=[0, 0.004, 0.01, 0.018, 0.028, 0.04, 0.054, 0.07, 0.088, 0.108, 0.13, 0.154, 0.18, 0.208, 0.238, 0.27, 0.304, 0.34, 0.378, 0.418, 0.46, 0.503, 0.547, 0.591, 0.635, 0.678, 0.719, 0.758, 0.795, 0.829, 0.86, 0.888, 0.913, 0.933, 0.949, 0.962, 0.973, 0.9815, 0.9885, 0.9945, 1]
if os.environ.get('OLD','0')!='1':GRIDS={85:(256,128,SH40,15,'st85.b64'),170:(512,256,SH40,12,'st170.b64'),255:(768,384,SH40,10,'st255.b64'),511:(1536,768,SH40,7.5,'st511.b64')}
NLON,NLAT,SH,DT,_f=GRIDS[RES];DT=float(os.environ.get('DTM',DT));GID=RES+1000;SH=np.array(SH,float);L=len(SH)-1;DS=np.diff(SH);SF=(SH[1:]+SH[:-1])/2;SFH=np.append(SF[0],SH[2:]*np.exp(SH[1:-1]/DS[1:]*np.log(SH[2:]/SH[1:-1])-1)) if not os.environ.get('OLDZ') else SF;CORE=os.environ.get('CORE') or W+'core%d'%RES
if not os.path.exists(CORE):subprocess.run(['gcc','-w','-O3',*(['-march=native','-mprefer-vector-width=512'] if os.uname().machine=='x86_64' else ['-mcpu=native','-fsigned-char']),'-ffast-math','-fopenmp','-DNT=%d'%RES,'-DNLON=%d'%NLON,'-DNLAT=%d'%NLAT,'-DL=%d'%L,W+'core.c','-o',CORE+'.%d'%os.getpid(),'-lm'],check=True);os.replace(CORE+'.%d'%os.getpid(),CORE)
def gauss(n):x=np.polynomial.legendre.leggauss(n)[0];return np.degrees(np.arcsin(x))[::-1] # Gaussian latitudes, north first
LAT=gauss(NLAT);LON=np.arange(NLON)*360/NLON
LA=np.repeat(LAT[:,None],NLON,1);LO=np.repeat(LON[None],NLAT,0);CO=np.cos(np.radians(LA));F=1.458e-4*np.sin(np.radians(LA))
def half(a,la=LA,lo=LO,order=1): # half-degree field (90..-90, -180..180) -> points
    b=np.concatenate([a[:,-4:],a,a[:,:4]],1);return map_coordinates(b,[(89.75-la)*2,((lo+180)%360)*2-.5+4],order=order,mode='nearest')
def tohalf(a): # gaussian grid -> half degree
    b=np.concatenate([a,a[:,:2]],1);la=89.75-np.arange(360)*.5;lo=(-179.75+np.arange(720)*.5)%360;j=np.interp(-la,-LAT,np.arange(NLAT));return map_coordinates(b,np.meshgrid(j,lo/360*NLON,indexing='ij'),order=1,mode='nearest').astype(np.float32)
def reg(a,la,lo): # regular lat (any order), lon 0..360 -> gaussian
    if la[0]<la[-1]:la=la[::-1];a=a[::-1]
    b=np.concatenate([a,a[:,:1]],1);l2=np.append(lo,lo[0]+360);j=np.interp(-LAT,-la,np.arange(len(la)));i=np.interp((LON-lo[0])%360+lo[0],l2,np.arange(len(l2)));return map_coordinates(b,np.meshgrid(j,i,indexing='ij'),order=1,mode='nearest')
def sm(a,km,lat=None): # smooth over a distance that is the same at every latitude (east-west through a Fourier transform)
    lat=LAT if lat is None else lat;nj,ni=a.shape;b=gaussian_filter1d(a.astype(float),km/(A/1e3*np.pi/nj),axis=0,mode='nearest');s=np.minimum(km/(2*np.pi*A/1e3*np.cos(np.radians(lat))/ni),ni/4)
    return np.fft.irfft(np.fft.rfft(b,axis=1)*np.exp(-.5*(2*np.pi*np.arange(ni//2+1)[None]/ni*s[:,None])**2),ni,axis=1)
def qsat(T,p):
    t=T-273.15;e=np.where(T>=258,611.2*np.exp(17.67*t/(t+243.5)),611.2*np.exp(22.46*t/(t+272.6)));e=np.minimum(e,.4*p);return .622*e/(p-.378*e)
def qsw(Td,p): # the moisture that a reported dew point stands for: over liquid water at any temperature, as all balloons and stations report it
    t=Td-273.15;e=np.minimum(611.2*np.exp(17.67*t/(t+243.5)),.4*p);return .622*e/(p-.378*e)
PREF=lambda zs:1013*(1-.0065*zs/G/288)**5.256 # usual surface pressure at a height, hPa
def column(X,x,y,lapse=0,flat=0): # values X at log pressures x (increasing downward) -> at log pressures y; below the lowest: constant, or warmer downward
    n=x.shape[0];o=np.empty(y.shape)
    for k in range(len(y)):
        i=np.clip((x<y[k][None]).sum(0),1,n-1);a,b=[np.take_along_axis(x,(i+d)[None],0)[0] for d in(-1,0)];w=np.clip((y[k]-a)/(b-a),0,1);v=np.take_along_axis(X,i[None]-1,0)[0]*(1-w)+np.take_along_axis(X,i[None],0)[0]*w;o[k]=v*np.exp(np.maximum(y[k]-x[-1],0)*R*lapse/G) if lapse else v
    return o
def across(a,la0,order=3,sg=1,la1=None): # one field from a Gaussian grid (latitudes la0) to another (la1; this grid if left out), twice as many longitudes as latitudes; coarser targets get a smoothed field
    la1=LAT if la1 is None else la1;nj,ni=a.shape;mj,mi=len(la1),2*len(la1)
    if nj==mj and ni==mi:return a.astype(float)
    if nj>mj:a=sm(a,A/1e3*np.pi/mj*.4,la0)
    w=lambda x:np.concatenate([x[:,-3:],x,x[:,:4]],1);p=sg*np.roll(a,ni//2,1);b=np.concatenate([w(p[2::-1]),w(a),w(p[:-4:-1])]) # the rows go on over the poles (sg=-1 for wind parts)
    j=np.interp(-la1,-la0,np.arange(nj));j=np.where(la1>la0[0],-(la1-la0[0])/(2*(90-la0[0])),np.where(la1<la0[-1],nj-1+(la0[-1]-la1)/(2*(90+la0[-1])),j));return map_coordinates(b,np.meshgrid(j+3,np.arange(mi)*ni/mi+3,indexing='ij'),order=order,mode='nearest')
def statics(fn):
    b=base64.b64decode(open(W+fn).read())
    if b[:2]==b'PK':z=np.load(io.BytesIO(b));return {k:z[k].astype(float) if z[k].dtype!=np.uint8 and k!='zh' else z[k] for k in z.files}
    z=np.load(io.BytesIO(lzma.decompress(b)));return {k:z[k].astype(float)*z[k+'_m'][1]+z[k+'_m'][0] if k+'_m' in z.files else z[k].astype(float) for k in z.files if k[-2:]!='_m'}
_z=statics(_f);S={k[2:]:_z[k] for k in _z if k[:2]=='S_'};ZH=_z['zh'].astype(float);LT=_z['LT'].astype(float);LH=_z['LH'].astype(float)
if os.environ.get('NOTCL'):TCL=0.
elif 'TCL' in _z:TCL=_z['TCL']
else:_y=np.log(SF)[:,None,None]+np.log(PREF(S['zs']))[None];_x=np.log(_z['CP'].astype(float));_c=np.stack([across(c,gauss(_z['CT'].shape[1]),1) for c in _z['CT']]);TCL=column(_c,_x[:,None,None]*np.ones((1,NLAT,NLON)),_y) # normal climate is kept on pressure levels
ZOLD={RES:S['zs'],**({85:_z['zs85']} if 'zs85' in _z else {})} # ground heights of the grids a state may come from
XTRA='snow sleet fzra cloud swe smo tg1 tg2 tg3 sst pblh q2 fog cape shear gust'.split();GROUND='swe veg z0 smo tg1 tg2 tg3'.split()
def load(fn,lazy=False): # lazy: read from the disk where it is looked at
    a=np.memmap(fn,'<f4','r').reshape(-1,NLAT,NLON) if lazy else np.fromfile(fn,'<f4').reshape(-1,NLAT,NLON).astype(float if RES<100 else np.float32);return{'u':a[:L],'v':a[L:2*L],'T':a[2*L:3*L],'q':a[3*L:4*L],'lnps':a[4*L],'ts':a[4*L+1],'t2':a[4*L+2],'u10':a[4*L+3],'v10':a[4*L+4],'rain':a[4*L+5],**{n:a[4*L+6+i] for i,n in enumerate(XTRA) if len(a)>4*L+6+i}}
def save(st,tcl,fn,s=None): # the ground under the forecast (snow, soil, plants) comes with the state if it was carried along, else from ground()
    s=s or S;g=[st.get(k,s.get(k)) for k in GROUND];np.concatenate([st['u'],st['v'],st['T'],np.maximum(st['q'],0),st['lnps'][None],st['ts'][None],s['zs'][None],st.get('sst',s['sst'])[None],s['land'][None],s['ice'][None],s['tdeep'][None],s.get('bare',s['alb'])[None],tcl,s['sd'][None]]+([np.stack(g)] if all(x is not None for x in g) else [])).astype('<f4').tofile(fn)
def guided(cmd,env,out,guide,gh,done=-1): # runs the model and answers each of its maps up to hour gh with a correction: guide(hour, state) -> like inc, or None. See core.c, GUIDE
    p=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,env={**env,'GUIDE':W+'gi_'+out,'GUIDEH':str(gh)});import time
    for h in range(0 if float(env.get('OFF',0) or 0)>0 else int(cmd[5]),gh+1,int(cmd[5])): # with a start before the first map, map 0 waits for an answer too
        if h<=done:continue # went into the state that this run goes on from
        f,g=W+'%s_%03d.bin'%(out,h),W+'gi_%s_%03d.inc'%(out,h);n=-1
        while p.poll() is None:
            m=os.path.getsize(f) if os.path.exists(f) else -1
            if m>0 and m==n:break
            n=m;time.sleep(.4)
        if p.poll() is not None:break
        try:i=guide(h,load(f,lazy=RES>200))
        except Exception as e:print('NOTE no guidance at hour',h,repr(e)[:160],flush=True);i=None
        if i is not None and 'k' in i: # changes in a part of the world only: the rest of the file stays empty
            with open(g+'.tmp','wb') as q:q.truncate(4*(4*L+2)*NLAT*NLON)
            b=np.memmap(g+'.tmp','<f4','r+',shape=(4*L+2,NLAT,NLON))
            for n_,x_ in enumerate('uvTq'):b[n_*L:(n_+1)*L][:,i['k']]=i[x_]
            b.flush();b=None
        else:
            b=np.concatenate([i['u'],i['v'],i['T'],i['q'],i['lnps'][None],i['ts'][None]]).astype('<f4').tobytes() if i is not None else b''
            with open(g+'.tmp','wb') as q:q.write(b)
        os.replace(g+'.tmp',g);i=b=None
    o,e=p.communicate();return subprocess.CompletedProcess(cmd,p.returncode,o,e)
def tough(cmd,env,out,guide=None,gh=0,saveh=12): # a long run that is stopped from outside (memory full) goes on from its last kept state, twice at most, the second time without guidance. The result is the same as without the stop (tested to the last bit)
    import glob,gc,struct,time;sv=W+'sv_%s.bin'%out;done=-1;env={**env,'SAVEF':sv,'SAVEH':str(saveh)}
    pics=sorted(glob.glob(W+'%s_[0-9][0-9][0-9].bin'%out));on=False
    if os.environ.get('GOON_AFTER') and os.path.exists(sv): # the whole machine was restarted: all.py was started again in the same folder, the start was worked out once more, and the run goes on from its last kept state (1 Jan 2027: a run was lost at day 4)
        done=struct.unpack('i',open(sv,'rb').read(4))[0]*float(cmd[6])/60-float(env.get('OFF',0) or 0);h_=lambda f:int(f[-7:-4]);ev=int(cmd[5]);have={h_(f) for f in pics if os.path.getsize(f)==max(map(os.path.getsize,pics))};on=done>0 and all(h in have for h in range(ev,int(done)+1,ev))
        if on:env['RESUME']=sv;[os.remove(f) for f in pics if h_(f)>done];print('NOTE the machine was restarted: the run goes on from forecast hour %.0f'%done,flush=True)
        else:done=-1
    for f in glob.glob(W+'gi_%s_*'%out)+([] if on else glob.glob(sv+'*')+pics):os.remove(f)
    for k in range(3):
        r=guided(cmd,env,out,guide,gh,done) if guide else subprocess.run(cmd,capture_output=True,text=True,env=env)
        if r.returncode==7 and on:on=False;done=-1;env.pop('RESUME',None);print('NOTE the kept state could not be read, the run starts anew',flush=True);continue
        if r.returncode>=0 or k==2 or not os.path.exists(sv):break
        done=struct.unpack('i',open(sv,'rb').read(4))[0]*float(cmd[6])/60-float(env.get('OFF',0) or 0);guide=guide if k==0 else None;env['RESUME']=sv
        print('NOTE the run was stopped (code %d), most likely the memory was full; it goes on from forecast hour %.0f%s'%(r.returncode,done,'' if guide or gh<=done else ', without guidance'),flush=True)
        for f in glob.glob(W+'gi_%s_*'%out):os.remove(f)
        gc.collect();__import__('ctypes').CDLL('libc.so.6').malloc_trim(0);time.sleep(10)
    for f in glob.glob(sv+'*'):os.remove(f)
    x=[l for l in (r.stdout or '').split('\n') if l.startswith('state kept')];x and print('; '.join(x[:6]),flush=True)
    return r
def run(st,tcl,t0,hours,out,every,dt=DT,env={},inc=None,iau=3,off=0,guide=None,gh=0): # inc: corrections to feed in over the first iau hours; off: hours before the first picture
    fn=W+'in_%s.bin'%out;save(st,tcl,fn);env=dict(env)
    if inc is not None:np.concatenate([inc['u'],inc['v'],inc['T'],inc['q'],inc['lnps'][None],inc['ts'][None]]).astype('<f4').tofile(W+'inc_%s.bin'%out);env.update(IAU=W+'inc_%s.bin'%out,IAUH=str(iau))
    if off:env['OFF']=str(off)
    cmd=[CORE,fn,W+out,str(t0),str(hours),str(every),str(dt)];r=tough(cmd,{**os.environ,**env},out,guide,gh,24) if hours>=90 and RES>200 else guided(cmd,{**os.environ,**env},out,guide,gh) if guide else subprocess.run(cmd,capture_output=True,text=True,env={**os.environ,**env})
    if r.returncode<0 and not guide and hours<90: # stopped from outside: this short run is simply done once more
        import gc,time;print('NOTE a run was stopped (code %d), most likely the memory was full; once more'%r.returncode,flush=True);gc.collect();__import__('ctypes').CDLL('libc.so.6').malloc_trim(0);time.sleep(10);r=subprocess.run(cmd,capture_output=True,text=True,env={**os.environ,**env})
    if r.returncode:raise RuntimeError(r.stdout[-600:]+r.stderr)
    return r.stdout
class Shelf: # states that are only needed later wait on the disk, not in memory
    def __init__(s,n):s.n=n;s.k=[]
    def __setitem__(s,k,d):
        np.savez(W+'sh_%s_%s.npz'%(s.n,k),**{a:np.asarray(v,np.float32) for a,v in d.items()})
        if k not in s.k:s.k.append(k)
    def __getitem__(s,k):z=np.load(W+'sh_%s_%s.npz'%(s.n,k));return {a:z[a] for a in z.files}
    def get(s,k,e=None):return s[k] if k in s.k else e
    def __contains__(s,k):return k in s.k
    def __iter__(s):return iter(s.k)
    def __len__(s):return len(s.k)
    def drop(s,k):s.k.remove(k);os.remove(W+'sh_%s_%s.npz'%(s.n,k))
def run_hi(st,tcl,t0,hours,out,every,env={},inc=None,iau=3,off=0,dt=7.5,free=False,guide=None,gh=0): # the same forecast on the 16-mile grid: starts from this 32-mile state, and its results come back on this grid
    assert RES==255;fn=W+'in_%s.bin'%out;save(st,tcl,fn);env={**os.environ,**env};sf=W+'st_%s.bin'%out;c5=os.environ.get('CORE511') or W+'core511'
    subprocess.run([__import__('sys').executable,'-W','ignore','-c','import oc;oc.stat(%r,%r)'%(fn,sf)],check=True,cwd=W,env={**{k:v for k,v in os.environ.items() if k not in('CORE','DTM')},'OCRES':'511','NOTCL':'1',**({'CORE':c5} if os.path.exists(c5) else {})})
    if inc is not None:np.concatenate([inc['u'],inc['v'],inc['T'],inc['q'],inc['lnps'][None],inc['ts'][None]]).astype('<f4').tofile(W+'inc_%s.bin'%out);env.update(IAU=W+'inc_%s.bin'%out,IAUH=str(iau))
    if free:[x.clear() for x in(st,inc) if x is not None];del tcl;__import__('gc').collect() # the big run needs the memory
    if off:env['OFF']=str(off)
    env['STAT']=sf;env.update({'RHC':'%.5g'%min(1.,float(env['RHC'])*.978/.9615)} if 'RHC' in env else {});cmd=[c5,fn,W+out,str(t0),str(hours),str(every),str(dt)];r=tough(cmd,env,out,guide,gh)
    if r.returncode:raise RuntimeError('code %d '%r.returncode+r.stdout[-600:]+r.stderr[-300:])
    return r.stdout
def regrid(st,to=RES): # a state from any known grid and set of layers -> grid 'to' (this one if left out). The source is known from its shape. to=85 with 24 layers is the small form for keeping a state (see keep)
    l,nj,ni=st['T'].shape;r,nl=(to if isinstance(to,tuple) else (to,len(GRIDS[to][2])-1));edges=lambda n:np.array(next(e for e in [g[2] for g in GRIDS.values()]+list(OLDL.values()) if len(e)==n+1),float);r0=next(k for k,g in GRIDS.items() if g[:2]==(ni,nj))
    if (r0,l)==(r,nl):return st
    e0,e1=edges(l),edges(nl);sf,sg_=(e0[1:]+e0[:-1])/2,(e1[1:]+e1[:-1])/2;z0_,z1=ZOLD[r0],ZOLD[r];la0,la1=gauss(nj),gauss(GRIDS[r][1]);H=lambda a,o=3,sg=1:across(a,la0,o,sg,la1)
    lp=H(st['lnps']);T=np.stack([H(x) for x in st['T']]);z0=H(z0_);k=int(np.argmin(np.abs(sf-.9)));Tm=T[k]*(1/sf[k])**(R*.0065/G)-.0065*(z1-z0)/G/2;lps=lp-(z1-z0)/(R*Tm);x=np.log(sf)[:,None,None]+lp[None];y=np.log(sg_)[:,None,None]+lps[None]
    o={'lnps':lps,'T':column(T,x,y,.0065)}
    for n in('u','v'):o[n]=column(np.stack([H(a,3,-1) for a in st[n]]),x,y)
    rh=np.stack([H(a,1) for a in st['q']])/qsat(T,np.exp(x));o['q']=np.maximum(column(rh,x,y)*qsat(o['T'],np.exp(y)),1e-8)
    for n in('ts','t2'): # ground and screen level: moved to the new height of the ground
        if n in st:o[n]=H(st[n],1)-.0065*(z1-z0)/G
    if 'ts' in o and r==RES:o['ts']=np.where(S['land']>.5,o['ts'],np.where(S['ice']>.4,np.minimum(o['ts'],273),S['sst'])) # new water points take the sea temperature
    for n in('u10','v10','rain'):
        if n in st:o[n]=H(st[n],1)
    return o
keep=lambda st:regrid(st,(85,L)) # small form of a state for the file between runs: 256x128 points, all layers; regrid() brings it back
MF=NLAT//128 # how many grid rows stand for one row of the 90-mile grid
def ramp(s,v):return np.interp(SF,s,v) # weights by layer, given at sigma values; zero above the first
def squeeze(d,steps): # fields -> small bytes: rounded to steps, then only what the layer above and the neighbours to the west and north do not tell
    H_=[];p=[]
    for n,a in d.items():
        st=steps[n];lo=float(a.min());q=np.round((a-lo)/st);assert q.max()<65535,n;q=q.astype(np.uint16).view(np.int16)
        for ax in range(-1,-a.ndim-1,-1):q=np.diff(q,axis=ax,prepend=np.zeros_like(q.take([0],ax)))
        z=((q<<1)^(q>>15)).view(np.uint16);p+=[(z&255).astype(np.uint8).tobytes(),(z>>8).astype(np.uint8).tobytes()];H_.append([n,list(a.shape),lo,st])
    h=json.dumps(H_).encode();return lzma.compress(b'OC1'+len(h).to_bytes(4,'little')+h+b''.join(p),preset=6)
def unsqueeze(b):
    b=lzma.decompress(b);o={}
    if b[:3]!=b'OC1': # files of earlier versions
        z=np.load(io.BytesIO(b));return {k:z[k].astype(float)*z[k+'_m'][1]+z[k+'_m'][0] for k in z.files if k[-2:]!='_m'}
    n=int.from_bytes(b[3:7],'little');i=7+n
    for k,sh,lo,st in json.loads(b[7:i]):
        m=int(np.prod(sh));z=np.frombuffer(b,np.uint8,m,i).astype(np.uint16)|(np.frombuffer(b,np.uint8,m,i+m).astype(np.uint16)<<8);i+=2*m;q=((z>>1)^(-(z&1).astype(np.int16)).view(np.uint16)).view(np.int16).reshape(sh)
        for ax in range(len(sh)):q=np.cumsum(q,axis=ax-len(sh),dtype=np.int16)
        o[k]=q.view(np.uint16)*float(st)+lo
    return o
def level(X,s): # a layer field at sigma s
    k=int(np.clip(np.searchsorted(SF,s-1e-9),1,L-1));w=min(max(np.log(s/SF[k-1])/np.log(SF[k]/SF[k-1]),0),1);return X[k-1]*(1-w)+X[k]*w
def phi(st): # height (times g) on full levels
    Tv=st['T']*(1+.608*st['q']);p=S['zs'].copy();o=np.zeros_like(Tv)
    for k in range(L-1,-1,-1):
        lr=np.log(SH[k+1]/SH[k]) if k else 0;al=1-SH[k]/DS[k]*lr if k else np.log(2);o[k]=p+al*R*Tv[k];p=p+lr*R*Tv[k]
    return o
def onp(X,lnps,p,T=False): # to a pressure level (hPa)
    x=np.log(SF)[:,None,None]+lnps[None];t=np.log(p*100.);k=np.clip((x<t).sum(0),1,L-1);a=np.take_along_axis(x,k[None]-1,0)[0];b=np.take_along_axis(x,k[None],0)[0];f=(t-a)/(b-a);h=1+.0217/(b-a) if T else 1;f=np.clip(f,-.5,h);return np.take_along_axis(X,k[None]-1,0)[0]*(1-f)+np.take_along_axis(X,k[None],0)[0]*f
def zp(st,p,ph=None): # height of a pressure level in metres. phi() gives the height where the pressure is SFH, a little less than in the middle of the layer: .07 % at 250 hPa (5 m), 1.4 % at 14 hPa (90 m)
    ph=phi(st) if ph is None else ph;x=np.log(SFH)[:,None,None]+st['lnps'][None];t=np.log(p*100.);k=np.clip((x<t).sum(0),1,L-1);a=np.take_along_axis(x,k[None]-1,0)[0];b=np.take_along_axis(x,k[None],0)[0];f=(t-a)/(b-a);T=st['T'];c=.5*R*np.clip(f,0,1)*(1-np.clip(f,0,1))*(b-a)*(np.take_along_axis(T,k[None],0)[0]-np.take_along_axis(T,k[None]-1,0)[0]) if not os.environ.get('OLDZ') else 0 # the air gets warmer downward inside the layer: a straight line between two heights runs 2 to 3 m too low
    return(np.take_along_axis(ph,k[None]-1,0)[0]*(1-f)+np.take_along_axis(ph,k[None],0)[0]*f+c)/G
def slp(st): # sea-level pressure; under high ground the column is given a temperature close to that at the ground, as weather services do
    z=S['zs']/G;T=level(st['T'],.90)*(1/.90)**(R*.0065/G);T=T*.25+.75*(st['t2'] if 't2' in st else level(st['T'],.98)*(1/.98)**(R*.0065/G)) if RES>85 else T;T=np.where(T>290.5,(T+290.5)/2,T);return np.exp(st['lnps'])/100*(1+.0065*z/T)**(G/R/.0065)
def geo(ph): # balanced wind for a height field, fading out near the equator
    w=np.clip((np.abs(LA)-7)/12,0,1);f=np.where(np.abs(LA)<12,1.458e-4*np.sin(np.radians(12))*np.sign(LA+1e-9),F);dl=2*np.pi/NLON
    e=lambda a:(np.roll(a,-1,-1)-np.roll(a,1,-1))/(2*dl*A*np.maximum(CO,.06));n=lambda a:np.gradient(a,np.radians(LAT),axis=-2)/A;return -n(ph)/f*w,e(ph)/f*w
SMP=json.dumps
# ---- the time of year: measured sea temperature, ice and snow, and the normal climate for the date (season.npz from season.py, clim.b64: yearly course fitted to NOAA's weather maps of 2021 to 2026) ----
def clim(day): # -> normal air temperature on this grid, soil temperature difference against 24 December, day: 0 to 366
    z=np.load(io.BytesIO(lzma.decompress(base64.b64decode(open(W+'clim.b64').read()))));u=lambda k:np.cumsum(np.cumsum(z[k],-2,dtype=np.int16),-1,dtype=np.int16)*.05;c=lambda d:(lambda w:np.array([np.cos(w),np.sin(w),np.cos(2*w),np.sin(2*w)]))(2*np.pi*d/365.25);a,b,e=u('a0')+250,u('a1'),u('s');
    g=lambda f,n:reg(f,90-180/n*(np.arange(n)+.5),(np.arange(2*n)+.5)*180/n)
    if os.environ.get('NOTCL'):return 0.,0.,g(np.tensordot(c(day)-c(358.),e,1),90)
    t=lambda d:np.stack([g(x,90) for x in a])+np.stack([g(x,45) for x in np.tensordot(c(d),b,1)]);y=np.log(SF)[:,None,None]+np.log(PREF(S['zs']))[None];x=np.log(z['lev'].astype(float))[:,None,None]*np.ones((1,NLAT,NLON));v=lambda d:column(t(d),x,y);return v(day),v(358.),g(np.tensordot(c(day)-c(358.),e,1),90)
def plants(la,lo): # plant cover now minus that of 24 December, percent, at points
    fn=os.environ.get('SEASONF') or W+'season.npz'
    if not os.path.exists(fn):return 0.
    v=np.load(fn)
    if 'veg' not in v:return 0.
    a=v['veg'].reshape(180,4,360,4).mean((1,3))-np.load(io.BytesIO(lzma.decompress(base64.b64decode(open(W+'clim.b64').read()))))['veg'].astype(float);return map_coordinates(np.concatenate([a[:,-2:],a,a[:,:2]],1),[89.5-np.asarray(la,float),np.asarray(lo,float)%360-.5+2],order=1,mode='nearest')
def season(ahead=0.,fn=None):
    global TCL
    fn=fn or os.environ.get('SEASONF') or W+'season.npz'
    if not os.path.exists(fn):return None
    z=np.load(fn);h=float(z['hour'])+ahead;import datetime as dt;t=dt.datetime(1970,1,1)+dt.timedelta(hours=h);day=t.timetuple().tm_yday-1+t.hour/24
    q=lambda a,km:reg(sm(a.astype(float),km,89.875-np.arange(720)/4),89.875-np.arange(720)/4,(np.arange(1440)+.5)/4);km=max(14.,A/1e3*np.pi/NLAT*.3);land=S['land']>.5
    S['sst']=np.maximum(q(z['sst'],km),271.35);S['ice']=np.where(land,0,np.clip(q(z['ice'],km),0,1));ice=S['ice']>.4;sn=q(z['snow'],km)
    a=S['alb'];ok=land&(a<.5);from scipy.ndimage import gaussian_filter;bare=np.where(ok,a,0.);w=ok*1.
    for k in(1,2,4,8,20): # ground that the fixed map has under snow takes the brightness of the nearest open ground
        f=lambda x:gaussian_filter(x,k,mode=('nearest','wrap'));n=(w==0);c=f((w>0)*1.);b=f(bare*(w>0));n&=c>.01;bare=np.where(n,b/np.maximum(c,1e-6),bare);w=np.where(n,1,w)
    bare=np.clip(np.where(w>0,bare,.2),.1,.35);S['bare']=np.where(land,bare,.07);S['alb']=np.where(land,np.where(sn>2,.6,bare),np.where(ice,.6,.07));now,ref,ds=clim(day)
    north=.5+.5*np.cos(2*np.pi*(day-35)/365.25);cold=np.where(LA>0,north,1-north) # 1 in the coldest weeks of each half of the globe
    S['tdeep']=np.where(land,S['tdeep']+ds,np.where(ice,271.3-22*np.clip((np.abs(LA)-62)/28,0,1)*cold-2,S['tdeep']));m=os.environ.get('CLIMMODE','delta');TCL=now if m=='new' else TCL+(now-ref)*(1 if m=='delta' else 0);return day
DAY=season(float(os.environ.get('AHEAD',0)))

def stat(src,fn): # the ground for a run on this finer grid, from a 32-mile input file (its skin temperature) and this grid's own fields
    n=384*768;a=np.fromfile(src,'<f4',n*3,offset=4*n*(4*L+1)).reshape(3,384,768);la=gauss(384);ld0=np.load(io.BytesIO(lzma.decompress(base64.b64decode(open(W+'st255.b64').read()))))['S_land']>0
    from scipy.ndimage import gaussian_filter
    t=np.where(ld0,a[0]+.0062*a[1]/G,0.);w=ld0*1.
    for k in(1,3,9,30):f=lambda x:gaussian_filter(x,k,mode=('nearest','wrap'));c=f((w>0)*1.);g=f(t*(w>0));m=(w==0)&(c>.01);t=np.where(m,g/np.maximum(c,1e-6),t);w=np.where(m,1.,w)
    ts=np.where(S['land']>.5,across(t,la,1)-.0062*S['zs']/G,np.where(S['ice']>.4,np.minimum(across(a[0].astype(float),la,1),271.3),S['sst']))
    np.stack([ts]+[S[k] for k in 'zs sst land ice tdeep bare sd'.split()]+[S[k] for k in GROUND]).astype('<f4').tofile(fn)
def ground(fn=None): # snow, plants, roughness and soil from NOAA's daily land analysis (land.py puts it on a 32-mile grid)
    fn=fn or os.environ.get('GROUNDF') or W+'ground.npz';ld=S['land']>.5
    if 'z0' in S and S['z0'].max()<=0:S['z0']=np.exp(S['z0'])
    if not os.path.exists(fn):return
    z=np.load(fn);la=gauss(384)
    for k in('swe','veg','smo','tg1','tg2','tg3'):
        a=z[k].astype(float);S[k]=across(a,la,1) if NLAT!=384 else a
    dz=(S['zs']/G-across(z['h'].astype(float),la,1))*.0062
    for k in('tg1','tg2','tg3'):S[k]=np.where(ld,S[k]-dz,np.where(S['ice']>.4,262.,S['sst']))
    S['swe']=np.where(ld,np.clip(S['swe'],0,400),0);S['veg']=np.where(ld,np.clip(S['veg'],0,100),0);S['smo']=np.where(ld,np.clip(S['smo'],.03,1),1.)
ground()
