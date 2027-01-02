"""OLF Storm Box: a run with cells of 1.5 miles (BOXDX) for the next six hours over the one area of the lower 48 where thunderstorms are most likely, every hour, beside OLF-Rapid.
Where to look comes from OLF-Rapid's own last run (energy for storms, change of wind with height, rain it expects), from the lightning that GOES sees now and, as a second voice, from the outlook of the
Storm Prediction Center if it can be reached. None of that goes into the forecast: it starts from Rapid's state of the hour before, takes in the reports and the radar of the last hour, and Rapid is the world around it.
python3 stormbox.py pick | run | writes FILE, and after a run that says SUPER GO: super | writes FILE super (cells of half a mile, hours 2 to 4, over the strongest turning). Needs rday_[wme].json and rstate_[wme].json of OLF-RapidCore."""
import os,sys,json,base64,time,io,types,datetime as dt,numpy as np,cv2
W=os.path.dirname(os.path.abspath(__file__))+'/';H0=dt.datetime(1970,1,1);DXB=float(os.environ.get('BOXDX','2414'));NB=int(os.environ.get('NBOX','480'));HRS=int(os.environ.get('HRS','6'))
iso=lambda h:(H0+dt.timedelta(hours=float(h))).strftime('%Y-%m-%dT%H:%M:%SZ');say=lambda *a,**k:print(*a,flush=True);b64d=base64.b64decode
P1,P2=np.radians(30.),np.radians(50.);_n=np.log(np.cos(P1)/np.cos(P2))/np.log(np.tan(np.pi/4+P2/2)/np.tan(np.pi/4+P1/2));RE=6.371e6;_F=np.cos(P1)*np.tan(np.pi/4+P1/2)**_n/_n;_rho=lambda a:RE*_F/np.tan(np.pi/4+np.radians(a)/2)**_n;_r0=_rho(38.2)
def ij3(la,lo):r=_rho(np.asarray(la,float));t=_n*np.radians((np.asarray(lo,float)+97+180)%360-180);return (_r0-r*np.cos(t))/4828.+319.5,r*np.sin(t)/4828.+503.5 # degrees -> row, column on Rapid's 3-mile grid of the country
def ll3(j,i):x,y=(np.asarray(i,float)-503.5)*4828.,(np.asarray(j,float)-319.5)*4828.;r=np.hypot(x,_r0-y);t=np.arctan2(x,_r0-y);return np.degrees(2*np.arctan((RE*_F/r)**(1/_n))-np.pi/2),-97+np.degrees(t/_n)
rot3=lambda lo:_n*np.radians((np.asarray(lo,float)+97+180)%360-180)
def load(kind):
    o=[]
    for a in 'wme':
        f=W+'r%s_%s.json'%(kind,a)
        if os.path.exists(f):o.append(json.load(open(f)))
    return o
def days(): # Rapid's last run of the whole country at 6 miles, columns of air at 12 miles
    import rapid as rp
    F=load('day')
    if len(F)<3 or max(f['T'] for f in F)-min(f['T'] for f in F)>1:raise RuntimeError('OLF-Rapid is not complete: '+str([(f['area'],iso(f['T'])) for f in F]))
    X=[(f,rp.day(f)) for f in F];h0,h1=max(f['T']+f['h'][0] for f in F),min(f['T']+f['h'][1] for f in F);H=list(range(h0,h1+1));H3=[h for h in H if h%3==0]
    cut=lambda f,a,k:a[h0-f['T']-f['h'][0]:][:len(H)] if k==0 else a[[q for q in range(f['T']+f['h'][0],f['T']+f['h'][1]+1) if q%3==0].index(H3[0]):][:len(H3)]
    b=lambda n,k:rp.blend([(f['at'],cut(f,d[n],k)) for f,d in X]);D={n:b(n,0)[0] for n in('T2','RH2','U10','V10','dr')};c,w=b('columns',1);return dict(T=min(f['T'] for f in F),H=H,H3=H3,col=c,wc=w,**D)
def levels():import us;return us.AH,us.BH_
L=30;esw=lambda t:611.2*np.exp(17.67*(t-273.15)/(t-29.65));qs=lambda t,p:.622*np.minimum(esw(t),.4*p)/(p-.378*np.minimum(esw(t),.4*p))
def energy(c,A,B): # c: [5+4L,y,x] -> most unstable CAPE and its lid (J/kg), wind change ground to 6 km (m/s)
    ps=c[0];p=.5*(A[1:]+A[:-1])[:,None,None]+.5*(B[1:]+B[:-1])[:,None,None]*ps;T,u,v,q=[c[5+k*L:5+(k+1)*L] for k in range(4)];pe=A[:,None,None]+B[:,None,None]*ps;dz=287.04*T*(1+.608*q)/p*(pe[1:]-pe[:-1])/9.80665;z=np.cumsum(dz[::-1],0)[::-1]-.5*dz
    th=T*(1e5/p)**.2857*np.exp(2.5e6*q/(1004.6*T));low=ps-p<2.5e4;s=np.where(low,th,0);k0=s.argmax(0);tk=lambda a:np.take_along_axis(a,k0[None],0)[0];t,h,pp=tk(T),tk(q),tk(p);cape=np.zeros_like(ps);cin=np.zeros_like(ps)
    for k in range(L-1,3,-1):
        on=k<k0;lp=np.log(p[k]/pp);t2=t*np.exp(.2857*lp);sat=h>qs(t2,p[k])
        for _ in range(3):
            m=pp*np.exp(lp*(_+.5)/3);w=qs(t,m);g=(287.04*t/1004.6+2.5e6*w/1004.6)/(1+2.5e6**2*w/(1004.6*461.5*t*t));t=np.where(on&sat,t+g*lp/3,t)
        t=np.where(on&~sat,t2,t);qq=np.where(sat,qs(t,p[k]),h);bu=287.04*(t*(1+.608*qq)-T[k]*(1+.608*q[k]))*np.where(on,-lp,0);cape+=np.maximum(bu,0);cin+=np.where(cape<30,np.maximum(-bu,0),0);pp=np.where(on,p[k],pp)
    at=lambda a,zz:np.take_along_axis(a,np.abs(z-zz).argmin(0)[None],0)[0];return cape,cin,np.hypot(at(u,6000)-u[-1],at(v,6000)-v[-1])
def unstable(D,h0,h1,LA,LO): # how much energy for storms there is between the hours h0 and h1 at these places: 0 none, 1 enough (Rapid's own columns)
    A,B=np.array(levels());o=0
    for m,h in enumerate(D['H3']):
        if h0-2<h<h1+2:e,lid,_=energy(D['col'][m].astype(np.float64),A,B);o=np.maximum(o,np.clip(e/400,0,1)*np.clip(1.3-lid/120,0,1))
    if np.ndim(o)<2:return None
    y,x=ij3(LA,LO);return cv2.remap(cv2.blur(np.nan_to_num(o).astype(np.float32),(3,3)),((x-.5)/4+34).astype(np.float32),((y-.5)/4+20).astype(np.float32),cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE)
def lightning(now,cache,mins=35,times=False): # flashes of the last 30 minutes (or mins), GOES-East and West -> latitudes, longitudes (and minutes before now)
    import urllib.request,re,concurrent.futures as cf,netCDF4 as nc
    rd=lambda u:urllib.request.urlopen(u,timeout=40).read();la,lo,ti=[],[],[]
    for sat,west in(('noaa-goes19',0),('noaa-goes18',1)):
        K=[]
        for h in range(int(mins//60)+1,-1,-1):
            t=now-dt.timedelta(hours=h)
            for k in re.findall('<Key>([^<]*)',rd('https://%s.s3.amazonaws.com/?list-type=2&prefix=%s'%(sat,t.strftime('GLM-L2-LCFA/%Y/%j/%H/'))).decode()):
                s=k.split('_s')[1];q=dt.datetime.strptime(s[:11],'%Y%j%H%M')
                if 0<=(now-q).total_seconds()<=mins*60:K.append(('https://%s.s3.amazonaws.com/'%sat+k,(now-q).total_seconds()/60))
        K=K[::2] # every other file of 20 seconds is enough
        with cf.ThreadPoolExecutor(12) as e:B=list(e.map(lambda k:rd(k[0]),K))
        for b,(_,m) in zip(B,K):
            fn=W+'glm.nc';open(fn,'wb').write(b);d=nc.Dataset(fn);a,o,k=[np.array(d['flash_'+n][:]) for n in('lat','lon','quality_flag')];d.close();k=(k==0)&(a>22)&(a<51)&(o>-128)&(o<-65)&((o<-105) if west else (o>=-105));la+=a[k].tolist();lo+=o[k].tolist();ti+=[m]*int(k.sum())
    return (np.array(la),np.array(lo),np.array(ti)) if times else (np.array(la),np.array(lo))
def strikes(us,S,T,now,path): # maps of the lightning from the first hour of the run until now, a quarter of an hour each, for the model to start its storms by -> how many flashes
    hn=(now-H0).total_seconds()/3600-T;n=int(np.floor((hn-S)*4+.35));a,o,m=lightning(now,W+'dl',(hn-S)*60+1,True);k=np.floor((hn-m/60-S)*4).astype(int) if len(m) else np.zeros(0,int);y,x=us.ll2ij(us.LA,us.LO);M=np.zeros((max(n,1),us.NY,us.NX),np.float32)
    g=np.zeros((max(n,1),310,640),np.float32);q=(k>=0)&(k<n);np.add.at(g,(k[q],((a[q]-21)*10).astype(int),((o[q]+128.5)*10).astype(int)),2.) if q.any() else None;Y,X=((us.LA-21.05)*10).astype(np.float32),((us.LO+128.45)*10).astype(np.float32)
    for i in range(n):M[i]=cv2.remap(cv2.GaussianBlur(g[i],(0,0),.6),X,Y,cv2.INTER_LINEAR)
    open(path,'wb').write(np.array([max(n,1),S,.25],'<f4').tobytes()+M.astype('<f4').tobytes());return float((M>.15).sum()),n
SPCU='https://www.spc.noaa.gov/products/outlook/day1otlk_%s.nolyr.geojson'
def spc(url=None): # today's outlook of the Storm Prediction Center: [(weight, rings)] ; [] if it cannot be reached. Chance of tornadoes counts three times, areas with a chance of very strong ones (CIG) more. Thunder alone counts little: how bad matters more than how many
    import urllib.request
    o=[];g_=lambda k:json.loads(urllib.request.urlopen((url or SPCU)%k,timeout=30).read())['features']
    for k,m in(('cat',0),('torn',3.),('hail',1.),('wind',1.)):
        for f in g_(k):
            g=f['geometry'];l=str(f['properties'].get('LABEL'));P=g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']] if g['type']=='Polygon' else []
            if k=='cat':v=.01 if l=='TSTM' else 0
            elif l[:3]=='CIG' or l[:3]=='SIG':v=-{'1':1.5,'2':2.,'3':3.}.get(l[-1],1.5) # below zero: times this, inside
            else:
                try:v=float(l)*m
                except ValueError:v=0
            o+=[(v,k,[np.array(r) for r in p]) for p in P if v]
    return o
def pick(now,D=None): # -> where the box goes and why; None on a quiet hour. Little energy under strong winds counts too (lo_): the small surprise tornadoes of the cool season, as on Dec 10, 2026 in North Carolina
    from scipy.ndimage import gaussian_filter,median_filter
    D=D or days();A,B=np.array(levels());T=int((now-H0).total_seconds()/3600-.4);ny,nx=D['col'].shape[-2:];J,I=np.mgrid[:ny,:nx];J3,I3=(J-20)*4+.5,(I-34)*4+.5;la,lo=ll3(J3,I3);S=np.zeros((ny,nx));top=dict(cape=0,shear=0);R=np.stack([cv2.resize(x,(nx,ny),interpolation=cv2.INTER_AREA) for x in D['dr']]);n=0
    for m,h in enumerate(D['H3']):
        if h<T-1 or h>T+HRS+1:continue
        e,lid,sh=energy(D['col'][m].astype(np.float64),A,B);e=median_filter(e,3);k=[i for i,q in enumerate(D['H']) if abs(q-h)<=1 or q==h+2];r=gaussian_filter(np.max(R[k],0),1.);lo_=.3*np.clip(e/150,0,1)*np.clip((sh-16)/10,0,1)*np.clip((D['col'][m][5+4*L-1]*1e3-4)/2,0,1);en=np.maximum(np.clip((e-100)/700,0,1),lo_)*np.clip(1.3-lid/120,0,1);W_=np.clip((sh-9)/12,0,1.4);SH_=np.maximum(SH_,W_) if n else W_;s=en*(.2+.8*W_)*(.12+np.clip(r/1.5,0,1));s=np.where((D['wc']>.5),s,0);S+=s;n+=1
        x=s>.15
        if x.any():top['cape']=max(top['cape'],float(np.percentile(e[x],90)));top['shear']=max(top['shear'],float(np.percentile(sh[x],90)))
    S/=max(n,1);own=S.copy();F=0;why=['its own forecast']
    try:
        a,o=lightning(now,W+'dl');F=len(a);z=np.zeros((ny,nx));y,x=ij3(a,o);y,x=np.rint((y-.5)/4+20).astype(int),np.rint((x-.5)/4+34).astype(int);k=(y>=0)&(y<ny)&(x>=0)&(x<nx);np.add.at(z,(y[k],x[k]),1);z=gaussian_filter(np.minimum(z,6.),3)*3;S=S+.8*np.clip(z,0,1)*(.2+.8*(gaussian_filter(SH_,1) if n else 1))*(D['wc']>.5);why+=['lightning now'] if F>20 else []
    except Exception as e:say('NOTE no lightning:',repr(e)[:120])
    try:
        P=spc();Zk={};C={}
        for v,k,R_ in P:
            y,x=ij3(R_[0][:,1],R_[0][:,0]);m=np.zeros((ny,nx),np.uint8);cv2.fillPoly(m,[np.stack([(x-.5)/4+34,(y-.5)/4+20],1).round().astype(np.int32)],1);q=Zk if v>0 else C;q[k]=np.maximum(q.get(k,np.zeros((ny,nx),np.float32) if v>0 else np.ones((ny,nx),np.float32)),m*abs(v))
        z=np.max([Zk[k]*C.get(k,1) for k in Zk],0) if Zk else np.zeros((ny,nx));z=np.minimum(z*1.3,1);S=S+z*(.6+np.clip(own*4,0,.6));why+=['the SPC outlook'] if P else []
    except Exception as e:say('NOTE the outlook of the Storm Prediction Center could not be read:',repr(e)[:90])
    # land first: storms far out at sea matter less
    S=S*np.where(own_land(la,lo),1,.08);w=NB*DXB/19312.;G=gaussian_filter(S,w*.24,mode='constant');b=w/2;v=(J3>NB*DXB/9656+8)&(J3<631-NB*DXB/9656)&(I3>NB*DXB/9656+8)&(I3<999-NB*DXB/9656);G=np.where(v,G,0);k=np.unravel_index(G.argmax(),G.shape)
    jj,ii=k;y0,y1,x0,x1=int(jj-b),int(jj+b),int(ii-b),int(ii+b);inside=S[max(y0,0):y1,max(x0,0):x1];sc=float(inside.sum()*19.3**2/1000) # thousands of km2, weighted
    out=dict(T=T,la=round(float(la[k]),2),lo=round(float(lo[k]),2),score=round(sc,1),share=round(float(inside.sum()/max(S.sum(),1e-6)),2),flashes=F,cape=round(top['cape']),shear=round(top['shear'],1),why=why,go=bool(sc>=float(os.environ.get('SCOREMIN','12'))));return out,S
_ld={}
def own_land(la,lo):
    if 'z' not in _ld:z=np.load(io.BytesIO(b64d(open(W+'us3_fixed.b64').read())));_ld['z']=cv2.blur((z['land']>127).astype(np.float32),(25,25))
    y,x=ij3(la,lo);return cv2.remap(_ld['z'],x.astype(np.float32),y.astype(np.float32),cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE)>.25
# ---- the world around the box: Rapid's last run, as if it were maps of the world model ----
G=9.80665
def world(D,T): # puts a stand-in for oc.py in place -> states for us.run
    o=types.ModuleType('oc');o.G=G;o.NLAT,o.NLON=191,1800;o.LAT=56-np.arange(191)*.2;o.LON=np.arange(1800)*.2;s=np.linspace(0,1,49);o.SH=.055+.945*(s*.75+.25*s**2);o.SH[-1]=1.;o.SF=.5*(o.SH[1:]+o.SH[:-1]);o.L=48;o.S={};o.plants=lambda la,lo:0*np.asarray(la,float);sys.modules['oc']=o
    from scipy.ndimage import distance_transform_edt
    A,B=np.array(levels());i0=1150;lo,la=np.meshgrid(o.LON[i0:1500],o.LAT);y,x=ij3(la,lo);y,x=((y-.5)/4+20).astype(np.float32),((x-.5)/4+34).astype(np.float32);k=D['wc']>.6;fi=distance_transform_edt(~k,return_distances=False,return_indices=True);g=lambda a:cv2.remap(a[fi[0],fi[1]].astype(np.float32),x,y,cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE)
    z3=np.load(io.BytesIO(b64d(open(W+'us3_fixed.b64').read())))['z'].astype(np.float32);ny,nx=k.shape;yy,xx=np.mgrid[:ny,:nx].astype(np.float32);z=cv2.remap(cv2.blur(z3,(2,2)),(xx-34)*4+1,(yy-20)*4+1,cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE);full=lambda a,f=0.:(lambda b:(b.__setitem__((Ellipsis,slice(i0,1500)),a),b)[1])(np.full(a.shape[:-1]+(1800,),f,np.float32))
    zg=g(z);o.S['zs']=full(zg*G);tm=D['col'][:,1].mean(0);o.S['tdeep']=full(g(tm),285.);c,s=np.cos(rot3(lo)).astype(np.float32),np.sin(rot3(lo)).astype(np.float32);lsf=np.log(o.SF)
    class States(dict):
        def __init__(q):super().__init__({h-T:n for n,h in enumerate(D['H3'])});q.last={}
        def __getitem__(q,h):
            h=int(h)
            if h not in q.last:
                C=D['col'][dict.__getitem__(q,h)];ps=g(C[0]*np.exp(z*G/(287.04*285)))*np.exp(-zg*G/(287.04*285));lp=np.log(np.stack([g(.5*(A[k_]+A[k_+1])+.5*(B[k_]+B[k_+1])*C[0]*np.exp(z*G/(287.04*285)*0)) for k_ in range(L)]));M=[np.stack([g(np.log(np.maximum(C[5+v*L+k_],1e-8)) if v==3 else C[5+v*L+k_]) for k_ in range(L)]) for v in range(4)];R=[np.zeros((48,)+ps.shape,np.float32) for _ in range(4)];lps=lp[-1]+(np.log(ps)-lp[-1])
                for n in range(48):
                    t=lsf[n]+lps;m=np.clip((lp<t).sum(0)-1,0,L-2)[None];ta=lambda a,m:np.take_along_axis(a,m,0)[0];a,b=ta(lp,m),ta(lp,m+1);w=np.clip((t-a)/(b-a),0,1)
                    for v in range(4):R[v][n]=ta(M[v],m)*(1-w)+ta(M[v],m+1)*w
                Tt,u,v,qv=R;q.last={h:dict(T=full(Tt),u=full(u*c+v*s),v=full(-u*s+v*c),q=full(np.exp(qv)),lnps=full(np.log(ps),11.5),ts=full(g(C[1]),285.),t2=full(g(C[1]),285.))}
            return q.last[h]
    return States()
def begin(us,path): # the box's first state, from what Rapid's three strips had one run earlier -> its hour
    import rapid as rp
    F=load('state');T={}
    for f in F:
        T.setdefault(f['h'],[]).append((f,'s'))
        if 'h2' in f:T.setdefault(f['h2'],[]).append((f,'s2'))
    T={h:x for h,x in T.items() if len(x)==3}
    if not T:raise RuntimeError('the strips of Rapid are from different hours')
    h=max(T);z3=np.load(io.BytesIO(b64d(open(W+'us3_fixed.b64').read())))['z'].astype(np.float32);cy,cx=(us.NY-1)/2,(us.NX-1)/2;zb=us.fixed()['z'];RD=287.04*280
    def pts(dj,di): # Rapid's rows and columns under the points of the box, shifted by part of a cell, and how far the two maps are turned against each other
        y,x=np.meshgrid((np.arange(us.NY)-cy+dj)*us.DX,(np.arange(us.NX)-cx+di)*us.DX,indexing='ij');g=np.sign(us._n);r=np.hypot(x,us._r0-y)*g;t=np.arctan2(x*g,(us._r0-y)*g);la=np.degrees(2*np.arctan((RE*us._F/r)**(1/us._n))-np.pi/2);lo=us.LON0+np.degrees(t/us._n);j,i=ij3(la,lo);return j.astype(np.float32),i.astype(np.float32),(t-rot3(lo)).astype(np.float32)
    PM,PU,PV=pts(0,0),pts(0,-.5),pts(-.5,0);S=np.zeros((6,us.NY,us.NX),np.float32);M=np.zeros((8,L,us.NY,us.NX),np.float32);w=np.zeros((us.NY,us.NX),np.float32);wu,wv=w.copy(),w.copy();AT=dict(w=(0,376),m=(296,416),e=(632,376))
    for f,k in T[h]:
        oi,nx=AT[f['area']];oj,ny=0,640;s,m=rp.unpack(b64d(f[k]),L,z3[oj:oj+ny,oi:oi+nx]);s[0]*=np.exp(z3[oj:oj+ny,oi:oi+nx]/RD*G);q=np.ones(nx,np.float32);x=np.arange(nx)
        if oi>0:q*=np.clip((x-20)/40,0,1)
        if oi+nx<1008:q*=np.clip((nx-21-x)/40,0,1)
        q=np.tile(np.maximum(q,1e-5).astype(np.float32),(ny,1));ip=lambda a,P,dj=0.,di=0.:cv2.remap(a,P[1]-oi+di,P[0]-oj+dj,cv2.INTER_LINEAR,borderMode=cv2.BORDER_CONSTANT,borderValue=0);a=ip(q,PM);a=np.where((PM[1]>oi)&(PM[1]<oi+nx-1),a,0);au=np.where((PU[1]>oi+1)&(PU[1]<oi+nx-2),ip(q,PU),0);av=np.where((PV[1]>oi+1)&(PV[1]<oi+nx-2),ip(q,PV),0);w+=a;wu+=au;wv+=av
        for n in range(6):S[n]+=a*ip(s[n],PM)
        for l in range(L):
            for v in range(2,8):M[v,l]+=a*ip(m[v,l],PM)
            u_,v_=ip(m[0,l],PU,0,.5),ip(m[1,l],PU,.5,0);M[0,l]+=au*(u_*np.cos(PU[2])-v_*np.sin(PU[2]));u_,v_=ip(m[0,l],PV,0,.5),ip(m[1,l],PV,.5,0);M[1,l]+=av*(u_*np.sin(PV[2])+v_*np.cos(PV[2]))
    S/=np.maximum(w,1e-5);M[0]/=np.maximum(wu,1e-5);M[1]/=np.maximum(wv,1e-5);M[2:]/=np.maximum(w,1e-5);S[0]*=np.exp(-zb/RD*G);r=rp.rim(us.NY,us.NX)*(w>.5)
    with open(path,'wb') as f:
        f.write(r.astype('<f4').tobytes());f.write(S.astype('<f4').tobytes());f.write(M.astype('<f4').tobytes())
    return h
SLR=(.5,1,2,3,4,5,7,10,15,25,40);SLF=((1,)*11,(1,1,1,.94,.94,.94,.94,.86,.76,.76,.64),(1,.97,.88,.85,.85,.78,.78,.78,.76,.66,.64),(.97,.88,.8,.78,.78,.78,.78,.78,.76,.66,.64)) # mm an hour -> what is left of it: no mountains, then 600 to 1200 m, 1200 to 1800 m, above 1800 m
def slopes(r,z,dx): # the box lets too much rain and snow fall high in the mountains (31 Dec 2026, 20 boxes against radar with gauges, above 600 m: over 5 mm an hour on 2.7 to 4 times too much ground; lower down it is right or too little). Learned strength by strength on these, six tenths of it used (the whole of it took too much on 1 Jan 2027), never adds
    n=lambda km:max(int(round(km*1000/dx)),1);q=np.asarray(z,np.float32);b=lambda a:cv2.blur(a,(n(34),)*2);c=np.where(np.sqrt(np.maximum(b(q*q)-b(q)**2,0))<100,0,np.digitize(q,[600,1200,1800]));m=cv2.blur(np.asarray(r,np.float32),(n(4.8),)*2);f=np.ones_like(m)
    for k in(1,2,3):f=np.where(c==k,np.interp(m,SLR,SLF[k]),f)
    return r*f
# ---- what the page gets: pictures on a regular map of its own around the box ----
def export(us,f,raw,T,made,o,path,t0=0):
    from scipy.ndimage import map_coordinates
    la0,la1,lo0,lo1=us.LA.min(),us.LA.max(),us.LO.min(),us.LO.max();q=.0217*us.DX/2414;H=int((la1-la0)/q);Wd=int((lo1-lo0)*np.cos(np.radians(us.LAT0))/q);H,Wd=H//8*8,Wd//8*8;lon=lo0+(np.arange(Wd)+.5)*(lo1-lo0)/Wd;lat=la1-(np.arange(H)+.5)*(la1-la0)/H;LO,LA=np.meshgrid(lon,lat);J,I=[x.astype(np.float32) for x in us.ll2ij(LA,LO)];g=lambda a:cv2.remap(np.asarray(a,np.float32),I,J,cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE)
    A=np.clip((np.minimum(np.minimum(J,us.NY-1-J),np.minimum(I,us.NX-1-I))-14)/14,0,1);jpg=lambda a,k,q_:'data:image/jpeg;base64,'+base64.b64encode(cv2.imencode('.jpg',np.clip(np.rint(a if k==1 else cv2.resize(a.astype(np.float32),None,fx=1/k,fy=1/k,interpolation=cv2.INTER_AREA)),0,255).astype(np.uint8),[cv2.IMWRITE_JPEG_QUALITY,q_])[1]).decode()
    a=np.fromfile(raw,'<f4').reshape(-1,1+8*us.NX*us.NY);t=a[:,0];S=a[:,1:].reshape(-1,8,us.NY,us.NX);k=t>t0+.01;t,S=t[k],S[k];D=dict(t0=iso(T),made=made,la=o['la'],lo=o['lo'],mi=round(us.DX/1609.34,2),box=[round(float(x),4) for x in(lo0,la0,lo1,la1)],W=Wd,H=H,pick=o,t=[round(float(x),2) for x in t],A=jpg(A*255,8,90),E=[jpg(np.clip(g(s[1]),0,80)*3.1,1,60) for s in S]);HR=sorted({int(np.ceil(x-1e-3)) for x in t});D['h']=HR
    top=lambda v:[np.max(S[(t>h-1+1e-3)&(t<=h+1e-3),v],0) for h in HR]
    D['R']=[jpg((lambda r:np.where(r>.1,np.maximum(8,255*np.log(np.maximum(r,.1)/.1)/np.log(2000)),0))(g(slopes(S[(t>h-1+1e-3)&(t<=h+1e-3),0].sum(0),us.fixed()['z'],us.DX) if os.environ.get('SLOPES') else S[(t>h-1+1e-3)&(t<=h+1e-3),0].sum(0))),1,62) for h in HR];rot=[np.max(np.abs(S[(t>h-1+1e-3)&(t<=h+1e-3),3]),0) for h in HR];D['U']=[jpg(np.clip(g(x)*min(1,us.DX/2414),0,510)/2,1,66) for x in rot];D['G']=[jpg(np.clip(g(x),0,63)*4,2,72) for x in top(4)];D['I']=[jpg(np.clip(g(x),0,100)*2.5,1,66) for x in top(6)] # rotation m2/s2 (cells three times as fine show about three times as much: brought to the scale of the storm box), gusts m/s, hail mm
    D['max']=dict(echo=round(float(S[:,1].max())),rise=round(float(S[:,2].max()),1),rot=round(float(max(x.max() for x in rot))),gust=round(float(max(x[20:-20,20:-20].max() for x in top(4))),1),hail=round(float(S[:,6].max())),rain=round(float(S[:,0].sum(0).max()),1),**({'spin':round(float(np.abs(S[:,7,20:-20,20:-20]).max())/1e4,4)} if t0 else {}));s=json.dumps(D,separators=(',',':'));open(path,'w').write(s);return len(s),D['max']
def main():
    t0=time.time();now=dt.datetime.strptime(os.environ['NOW'],'%Y-%m-%dT%H:%M:%SZ') if os.environ.get('NOW') else dt.datetime.now(dt.timezone.utc).replace(tzinfo=None);os.environ['USRES']='3';made=now.strftime('%Y-%m-%dT%H:%M:%SZ');[os.remove(W+x) for x in('out/box.json','out/super.json','super.json','parent.raw') if os.path.exists(W+x)];CD=W+'dl';os.makedirs(CD,exist_ok=True);os.makedirs(W+'out',exist_ok=True)
    D=days();o=None
    try: # chosen a minute ago by "pick"
        o=json.load(open(W+'out/box_pick.json'));o=o if o['T']==int((now-H0).total_seconds()/3600-.4) and not os.environ.get('NOW') else None
        if o:o.pop('made')
    except Exception:o=None
    if o is None:o,_=pick(now,D);say('PICK',json.dumps(o))
    json.dump({'made':made,**o},open(W+'out/box_pick.json','w'))
    if os.environ.get('BOXAT'):o['la'],o['lo']=[float(x) for x in os.environ['BOXAT'].split(',')];o['go']=True
    if not o['go']:say('QUIET no storms worth a closer look this hour: score %.1f'%o['score']);return
    os.environ.update(BOXC='%.2f,%.2f'%(o['la'],o['lo']),BOXN=str(NB),BOXDX=str(DXB));sys.modules.pop('us',None);import us,metar;T=o['T'];E=world(D,T);hn=(now-H0).total_seconds()/3600
    for k in range(4):
        MT=dict(metar.fetch(int(hn)-1,T,CD+'/metar'))
        if T in MT or T%12==0 or os.environ.get('NOW') or k==3:break
        time.sleep(45)
    env=dict(NH='1',CU='1',STORM=W+'storm.raw',COLS='4',**({} if os.environ.get('NOSUP') else {'PSAVE':'%g,%g,%g,%s'%(*SUPT,SUPDT,W+'parent.raw')}));h=begin(us,W+'init.raw');S=int(h-T);say('box %d x %d cells of %.2f miles around %.1fN %.1fW, first state from Rapid at %s, start of the forecast %s, %.0f s'%(NB,NB,DXB/1609.34,o['la'],-o['lo'],iso(h),iso(T),time.time()-t0))
    if not -4<=S<=0:raise RuntimeError('the state of Rapid is from the wrong hour: %d'%S)
    if not os.environ.get('NOLIT'):
        try:c_,n_=strikes(us,S,T,now,W+'lit.raw');env['LIT']=W+'lit.raw';say('lightning until now: %d quarters of an hour, %d cells'%(n_,c_))
        except Exception as e:say('NOTE no lightning to start storms by:',repr(e)[:160])
    env['INIT']=W+'init.raw';d=float(os.environ.get('DTB','20'));f=None
    for k in range(2):
        f=us.run(E,T,[MT],hours=HRS,cache=CD,log=say,env=env,start=S,nudge=True,radar=True,dt_=d*(1 if k==0 else .6))
        if not f['stopped']:break
        say('REPAIR the run broke off at hour',f['stopped'])
    n,m=export(us,f,W+'storm.raw',T,made,o,W+'out/box.json');say('STRONGEST',json.dumps(m));go=False
    if os.path.exists(W+'parent.raw') and not f['stopped']:
        try:
            j,i,q,x,wk=turning(W+'storm.raw',NB,z=us.fixed()['z'],en=unstable(D,T+SUPT[0],T+SUPT[1],us.LA,us.LO));go=q>=SUPMIN;say('%s %sturning storms between hour %d and %d: amount %.1f (needs %g), strongest %.0f'%('SUPER GO' if go else 'NO SUPER BOX','weakly ' if wk else '',*SUPT,q,SUPMIN,x));json.dump(dict(T=T,nb=NB,made=made,boxc=os.environ['BOXC'],dx=DXB,j=j,i=i,sum=q,peak=x,weak=wk,o=o),open(W+'super.json','w'))
        except Exception as e:say('NOTE no place for the super box:',repr(e)[:200])
    [os.remove(W+x) for x in('init.raw','storm.raw','lit.raw')+(() if go else ('parent.raw',)) if os.path.exists(W+x)];say('READY TO SAVE %.0f s'%(time.time()-t0),iso(T),'to +%d h, %d KB'%(HRS,n//1024),'stopped at %s'%f['stopped'] if f['stopped'] else '')
# ---- the super storm box: cells of half a mile for two hours over the strongest turning that the storm box shows ----
SUPT=(2,4);SUPDT=.25;SUPN=int(os.environ.get('SUPN','480'));SUPMIN=float(os.environ.get('SUPMIN','15'))
def turning(raw,nb,t0=SUPT[0],t1=SUPT[1],z=None,en=None): # -> row, column of the strongest turning of that span, how much of it there is, its peak (m2/s2), and whether it is only weak turning: small, low storms under strong winds, which can bring surprise tornadoes too
    from scipy.ndimage import gaussian_filter,uniform_filter,maximum_filter
    a=np.memmap(raw,'<f4','r').reshape(-1,1+8*nb*nb);top=np.zeros((2,nb,nb),np.float32)
    for x in a:
        if t0<x[0]<=t1+.01:
            f=x[1:].reshape(8,nb,nb);u=np.abs(f[3])
            for m,k in((0,(f[1]>=40)&(f[2]>=8)),(1,(f[1]>=35)&(f[2]>=1.5))):r=np.where(k,u,0);r[:16]=r[-16:]=0;r[:,:16]=r[:,-16:]=0;top[m]=np.maximum(top[m],r)
    if en is not None:top[1]*=np.clip(en,0,1) # wind that swirls over mountains is no storm: the weak kind counts only where the air has energy for storms. (Until 1 Jan 2027 it counted little over all rough ground, which hid the storms of the Californian coast: 36 instead of 55 % of the turning that the radar saw there fell into the super box)
    elif z is not None:
        import cv2;q=np.asarray(z,np.float32);b=lambda a:cv2.blur(a,(21,21));top[1]*=1-np.clip((np.sqrt(np.maximum(b(q*q)-b(q)**2,0))-60)/90,0,1)
    n=SUPN//3;h=n//2+6
    for m,(lo,top_) in enumerate(((75,250),(5,30))):
        S=np.clip(maximum_filter(top[m],3)-lo,0,top_)/(75 if m==0 else 7.5);w=uniform_filter(S,n-24,mode='constant');w+=1e-3*gaussian_filter(S,15,mode='constant');w[:h]=w[-h:]=-1;w[:,:h]=w[:,-h:]=-1;j,i=np.unravel_index(w.argmax(),w.shape);c=np.s_[j-n//2:j+n//2,i-n//2:i+n//2];q,x=float(S[c].sum()),float(top[m][c].max())
        if q>=SUPMIN:break
    return int(j),int(i),q,x,m==1
def nest(par,nb,j0,i0,zp,path): # the states of the storm box, cut out for the super box
    n=SUPN//3+9;a=slice(j0-4,j0-4+n),slice(i0-4,i0-4+n);b=nb*nb*4;full,few=4+(6+10*L)*b,4+(1+4*L)*b;m=1+(os.path.getsize(par)-full)//few;tt=[]
    with open(par,'rb') as f,open(path,'wb') as o:
        for k in range(m):f.seek(0 if k==0 else full+(k-1)*few);tt.append(np.fromfile(f,'<f4',1)[0])
        o.write(np.array([m,n,n],'<f4').tobytes());o.write(np.array(tt,'<f4').tobytes());o.write(np.asarray(zp)[a].astype('<f4').tobytes());f.seek(0)
        for k in range(m):
            f.seek(4,1)
            for _ in range(6+10*L if k==0 else 1+4*L):o.write(np.fromfile(f,'<f4',nb*nb).reshape(nb,nb)[a].tobytes())
    return tt
def sup(): # after "run": reads what that one left behind
    t0=time.time();K=json.load(open(W+'super.json'));o=K['o'];T=K['T'];nb=K['nb'];made=K['made'];j,i=K['j'],K['i'];j0,i0=j-SUPN//6,i-SUPN//6;os.environ['USRES']='3';CD=W+'dl'
    os.environ.update(BOXC=K['boxc'],BOXN=str(nb),BOXDX=str(K['dx']));import us;zp=us.fixed()['z'];la,lo=float(us.LA[j,i]),float(us.LO[j,i]);tt=nest(W+'parent.raw',nb,j0,i0,zp,W+'nest.raw');os.remove(W+'parent.raw')
    os.environ.update(BOXN=str(SUPN),BOXDX=str(K['dx']/3),BOXSUB='%d,%d,%d'%(j0,i0,nb));sys.modules.pop('us');import us;assert abs(us.LA[SUPN//2+1,SUPN//2+1]-la)<.01 and abs(us.LO[SUPN//2+1,SUPN//2+1]-lo)<.01
    say('super box %d x %d cells of %.2f miles around %.1fN %.1fW, %s to %s'%(SUPN,SUPN,us.DX/1609.34,la,-lo,iso(T+tt[0]),iso(T+tt[-1])));E=world(days(),T) if not K.get('test') else K['test'];d=float(os.environ.get('DTS','6.6666667'))
    env=dict(NH='1',CU='0',GV='1',STORM=W+'super.raw',STOEV='300',LLV='1',COLS='4',NEST=W+'nest.raw');f=us.run(E,T,{},hours=SUPT[1],cache=CD,log=say,env=env,start=SUPT[0],nudge=False,radar=False,dt_=d)
    n,m=export(us,f,W+'super.raw',T,made,dict(o,la=round(la,2),lo=round(lo,2),turn=round(K['peak']),weak=K.get('weak',False),amount=round(K['sum'],1)),W+'out/super.json',t0=SUPT[0]);say('STRONGEST',json.dumps(m));[os.remove(W+x) for x in('nest.raw','super.raw','super.json') if os.path.exists(W+x)];say('READY TO SAVE THE SUPER BOX %.0f s'%(time.time()-t0),iso(T+SUPT[0]),'to',iso(T+SUPT[1]),'%d KB'%(n//1024),'stopped at %s'%f['stopped'] if f['stopped'] else '')
def writes(fn,sup=False): # fn: saved answer of db_list on the page's collection "us". Prints the files arguments for db_write_files: the pieces first, the record that names them last. On a quiet hour only that record. sup: the same for the super box
    U={}
    if fn!='none' and os.path.exists(fn):
        for l in open(fn):
            try:d=json.loads(l)
            except Exception:continue
            if 'id' in d:U[d['id']]=d
    src,mt,pr=('super','smeta','x_') if sup else ('box','bmeta','b_');p=json.load(open(W+'out/box_pick.json'));old=(U.get(mt) or {}).get('data') or {};o=lambda n:{'op':'set','path':'us/'+n,'file_path':W+'out/%s.json'%n,**({'ifVersion':U[n]['version']} if n in U else {})};M={'made':p['made'],'t0':iso(p['T']),'go':False,'slot':old.get('slot','b'),'pick':p,'done':dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}
    if os.path.exists(W+'out/%s.json'%src):
        t=open(W+'out/%s.json'%src).read();sl='b' if old.get('slot')=='a' else 'a';P=[t[i:i+228000] for i in range(0,len(t),228000)];X=[]
        for i,q in enumerate(P):n=pr+sl+str(i);json.dump({'made':p['made'],'i':i,'s':q},open(W+'out/'+n+'.json','w'));X.append(o(n))
        for i in range(0,len(X),4):print('CALL',i//4+1,json.dumps(X[i:i+4]))
        j=json.loads(t);M.update(go=True,slot=sl,parts=len(P),max=j['max'])
        if sup:M['pick']=j['pick']
    json.dump(M,open(W+'out/%s.json'%mt,'w'));print('LAST CALL',json.dumps([o(mt)]))
    if not sup and not M['go']:
        try: # a quiet hour: its choice goes into the library too, to see later whether it was right
            import github,stormcheck;github.library(more={'storms/picks':stormcheck.picked(W)},tries=4)
        except Exception as e:print('NOTE the choice of this hour was not kept:',repr(e)[:160])
if __name__=='__main__':
    sys.path.insert(0,W)
    if sys.argv[1]=='pick':
        now=dt.datetime.strptime(os.environ['NOW'],'%Y-%m-%dT%H:%M:%SZ') if os.environ.get('NOW') else dt.datetime.now(dt.timezone.utc).replace(tzinfo=None);os.environ['USRES']='3';os.makedirs(W+'out',exist_ok=True);[os.remove(W+'out/'+x) for x in('box.json',) if os.path.exists(W+'out/'+x)];o,S=pick(now);json.dump({'made':now.strftime('%Y-%m-%dT%H:%M:%SZ'),**o},open(W+'out/box_pick.json','w'));say('PICK',json.dumps(o));say('GO storms worth a closer look around %.1fN %.1fW'%(o['la'],-o['lo']) if o['go'] else 'QUIET nothing to run this hour: score %.1f'%o['score'])
    elif sys.argv[1]=='run':
        try:import prog;t_,n_,w_=prog.alive('box');prog.start('box',t_,n_);n_ and os.environ.update(NOW=w_)
        except Exception as e:print('NOTE no progress:',repr(e)[:160],flush=True)
        main()
    elif sys.argv[1]=='writes':
        try:import github;print=github.tee
        except Exception as e:print('NOTE no github.py:',repr(e)[:80])
        writes(sys.argv[2],len(sys.argv)>3)
    elif sys.argv[1]=='super':
        try:import prog;t_,n_,w_=prog.alive('sup');prog.start('sup',t_,n_)
        except Exception as e:print('NOTE no progress:',repr(e)[:160],flush=True)
        sup()
