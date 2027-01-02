"""Opus Core US: the 12-mile weather model of the United States that runs inside the global Opus Core model. Compiles us.c when needed.
run(states,t0,surface_reports,hours=48,balloons=None) -> dict of hourly fields; export(fields,path) writes the file for the page.
Needs oc.py (the global model's grid) importable, us.c, us_fixed.b64, metar.py in the same folder."""
import numpy as np,os,subprocess,json,base64,io,datetime as dt,urllib.request,cv2
from scipy.ndimage import map_coordinates,gaussian_filter
W=os.path.dirname(os.path.abspath(__file__))+'/';USR=os.environ.get('USRES','6');NX,NY,L=(640,400,30) if USR=='6' else (320,200,30);DX=9656. if USR=='6' else 19312.;OI,OJ=0,0;LON0,LAT0,P1,P2=-97.,38.2,np.radians(30.),np.radians(50.);RE=6.371e6;H0=dt.datetime(1970,1,1);M9=-9999.
BOXC=os.environ.get('BOXC') # 'lat,lon': the same model in a box around a storm anywhere in the world
BOXF=os.environ.get('BOXF') # a file with the ground of the box, if it has one of its own
if BOXC:LAT0,LON0=[float(v) for v in BOXC.split(',')];NX,NY=[int(v) for v in (os.environ.get('BOXN','216')+'x'+os.environ.get('BOXN','216')).split('x')[:2]];_c=max(abs(LAT0),14.)*(1 if LAT0>=0 else -1);P1,P2=np.radians(_c-8),np.radians(_c+8);USR='6'
BOXDX=float(os.environ.get('BOXDX',0)) # the storm box over the lower 48: its own size of cells, in metres; the ground comes from the 3-mile map
if BOXC and BOXDX:DX=BOXDX;P1,P2=np.radians(LAT0-6),np.radians(LAT0+6)
BOX=[-128,22,-64,52];BW,BH=320,180 # the page's map: 0.2 by 0.167 degree
N3=(1008,640);AREAS={'all':(0,0,1008,640),'w':(0,0,376,640),'m':(296,0,416,640),'e':(632,0,376,640),'test':(700,220,192,160)} # OLF-Rapid: the lower 48 at 3 miles, in three strips that overlap by 80 cells, one machine each. x0, y0, width, height on the common 3-mile grid
AREA=os.environ.get('AREA','all');AREAS.update(json.loads(os.environ.get('AREAS3','{}'))) # AREAS3: other strips, for trials
if USR=='3' and not BOXC:DX=4828.;OI,OJ,NX,NY=AREAS[AREA] if AREA in AREAS else [int(v) for v in AREA.split(',')]
C0J,C0I=((NY-1)/2,(NX-1)/2) if USR!='3' or BOXC else ((N3[1]-1)/2-OJ,(N3[0]-1)/2-OI) # where the middle of the map projection lies on this grid
if os.environ.get('BOXSUB'):_j,_i,_p=[float(v) for v in os.environ['BOXSUB'].split(',')];C0J,C0I=3*((_p-1)/2-_j)+1,3*((_p-1)/2-_i)+1 # a box inside the storm box, on the same map: row and column where it begins there, and how many cells that one has
NAMES='T2 RH2 U10 V10 SLP rain snow T850 Z500 pbl cloud Tskin lwdown swe smoke aod'.split()
_n=np.log(np.cos(P1)/np.cos(P2))/np.log(np.tan(np.pi/4+P2/2)/np.tan(np.pi/4+P1/2));_F=np.cos(P1)*np.tan(np.pi/4+P1/2)**_n/_n;_rho=lambda la:RE*_F/np.tan(np.pi/4+np.radians(la)/2)**_n;_r0=_rho(LAT0)
def ll2ij(la,lo): # degrees -> row, column on the regional grid
    r=_rho(np.asarray(la,float));t=_n*np.radians((np.asarray(lo,float)-LON0+180)%360-180);return (_r0-r*np.cos(t))/DX+C0J,r*np.sin(t)/DX+C0I
def _grid():
    y,x=np.meshgrid((np.arange(NY)-C0J)*DX,(np.arange(NX)-C0I)*DX,indexing='ij');_g=np.sign(_n);r=np.hypot(x,_r0-y)*_g;t=np.arctan2(x*_g,(_r0-y)*_g);la=np.degrees(2*np.arctan((RE*_F/r)**(1/_n))-np.pi/2);return la,LON0+np.degrees(t/_n),_n*r/(RE*np.cos(np.radians(la))),t
LA,LO,MM,ROT=_grid()
def levels(): # layer edges: p = A + B * ground pressure. 18 m deep at the ground, nine layers in the lowest kilometre, pressure layers above 250 mb
    d=np.array([4.5,6,7.5,9.5,12,14.5,17,20,23,26.5,30,33,36,38.5,40.5,42,43,43.5,44,44,43.5,43,42.5,41.5,40,38.5,36.5,34,31,28]);d=d*950/d.sum();p=1000-np.r_[0,np.cumsum(d)][::-1][::-1];p=p[::-1];p[0]=50;p[-1]=1000;e=(p-50)/950;c=.2
    c1,c2,c3,c4=2*c**2/(1-c)**3,-c*(4+c+c*c)/(1-c)**3,2*(1+c+c*c)/(1-c)**3,-(1+c)/(1-c)**3;B=np.where(e<=c,0,c1+c2*e+c3*e**2+c4*e**3);return (p-B*1000)*100,B
AH,BH_=levels()
def boxfixed(): # ground, roughness and plants under a storm box, from NOAA's 8-mile surface file
    import sflux
    for b in range(5,47,6):
        t=dt.datetime.utcnow()-dt.timedelta(hours=b)
        if os.environ.get('BOXT'):t=dt.datetime.strptime(os.environ['BOXT'],'%Y%m%d%H')
        try:o=sflux.get(t.replace(hour=t.hour//6*6),['HGT:surface','LAND:surface','SFCR:surface','VEG:surface']);break
        except Exception:continue
    g=np.degrees(np.arcsin(np.polynomial.legendre.leggauss(1536)[0]))[::-1];J=np.interp(-LA,-g,np.arange(1536));I=(LO%360)/360*3072;f=lambda a:map_coordinates(np.concatenate([a,a[:,:4]],1).astype(float),[J,I],order=1);l=(o['LAND:surface']>.5)*1.
    return {'z':np.maximum(f(np.maximum(o['HGT:surface'],0)*l),0),'land':f(l),'z0':np.exp(f(np.log(np.clip(o['SFCR:surface'],1e-5,2.)))),'veg':f(np.where(o['VEG:surface']<101,o['VEG:surface'],0)),'sd':f(l)*0}
def binary():
    if USR=='3' and not BOXC:
        fn=W+'us3r_%dx%d'%(NX,NY)
        if not os.path.exists(fn) or os.path.getmtime(fn)<os.path.getmtime(W+'us.c'):subprocess.run(['gcc','-w','-O3',*(['-march=native','-mprefer-vector-width=512'] if os.uname().machine=='x86_64' else ['-mcpu=native','-fsigned-char']),'-ffast-math','-fno-strict-aliasing','-fopenmp','-DNX=%d'%NX,'-DNY=%d'%NY,'-DL=%d'%L,W+'us.c','-o',fn,'-lm'],check=True)
        return fn
    if not os.path.exists(W+'us'+USR+('b%dx%d'%(NX,NY) if BOXC else '')) or os.path.getmtime(W+'us'+USR+('b%dx%d'%(NX,NY) if BOXC else ''))<os.path.getmtime(W+'us.c'):subprocess.run(['gcc','-w','-O3',*(['-march=native','-mprefer-vector-width=512'] if os.uname().machine=='x86_64' else ['-mcpu=native','-fsigned-char']),'-ffast-math','-fno-strict-aliasing','-fopenmp','-DNX=%d'%NX,'-DNY=%d'%NY,'-DL=%d'%L,W+'us.c','-o',W+'us'+USR+('b%dx%d'%(NX,NY) if BOXC else ''),'-lm'],check=True)
    return W+'us'+USR+('b%dx%d'%(NX,NY) if BOXC else '')
def ij3(la,lo): # degrees -> row, column on the 3-mile grid of the whole country
    p1,p2=np.radians(30.),np.radians(50.);n=np.log(np.cos(p1)/np.cos(p2))/np.log(np.tan(np.pi/4+p2/2)/np.tan(np.pi/4+p1/2));F=np.cos(p1)*np.tan(np.pi/4+p1/2)**n/n;rho=lambda a:RE*F/np.tan(np.pi/4+np.radians(a)/2)**n;r=rho(np.asarray(la,float));t=n*np.radians((np.asarray(lo,float)+97+180)%360-180);return (rho(38.2)-r*np.cos(t))/4828.+(N3[1]-1)/2,r*np.sin(t)/4828.+(N3[0]-1)/2
def fixed3(): # ground, roughness and plants of the storm box
    z=np.load(io.BytesIO(base64.b64decode(open(W+'us3_fixed.b64').read())));y,x=ij3(LA,LO);g=lambda a:map_coordinates(a.astype(float),[y,x],order=1,mode='nearest');f=lambda k,a,b:g(z[k])/255*(b-a)+a;return {'z':g(z['z']),'land':(f('land',0,1)>.5)*1.,'z0':np.exp(f('lz0',-10,2)),'veg':f('veg',0,100),'sd':g(z['sd'])}
def fixed():
    if BOXC and BOXDX:return fixed3()
    if BOXC and not BOXF:return boxfixed()
    z=np.load(io.BytesIO(base64.b64decode(open(W+BOXF if BOXC else W+{'6':'us6_fixed.b64','3':'us3_fixed.b64'}.get(USR,'us_fixed.b64')).read())));z={k:z[k] for k in z}
    if USR=='3':z={k:v[OJ:OJ+NY,OI:OI+NX] for k,v in z.items()}
    f=lambda k,a,b:z[k].astype(float)/255*(b-a)+a;return {'z':z['z'].astype(float),'land':f('land',0,1),'z0':np.exp(f('lz0',-10,2)),'veg':f('veg',0,100),'sd':z['sd'].astype(float)}
def surface(t0,cache=None): # sea and lake temperature, ice and snow cover: daily products of observations, carried in the newest GFS files. Any of the last cycles will do.
    import eccodes as E
    for back in range(6,54,6):
        t=H0+dt.timedelta(hours=(int(t0)//6)*6-back+6)
        if t>H0+dt.timedelta(hours=float(t0)-3.5) :continue
        c=cache and '%s/sfc%s_%s.npz'%(cache,'w' if BOXC else '',t.strftime('%Y%m%d%H'))
        if c and os.path.exists(c):return dict(np.load(c))
        try:
            b='https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.%s/%02d/atmos/gfs.t%02dz.pgrb2.0p25.f000'%(t.strftime('%Y%m%d'),t.hour,t.hour);rd=lambda u,r=None:urllib.request.urlopen(urllib.request.Request(u,headers={'Range':'bytes='+r} if r else {}),timeout=60).read();I=[l.split(':') for l in rd(b+'.idx').decode().split('\n') if l];o={}
            for k,n in(('ts','TMP'),('ice','ICEC'),('swe','WEASD'),('land','LAND')):
                i=next(i for i,q in enumerate(I) if q[3]==n and q[4]=='surface');h=E.codes_new_from_message(rd(b,'%s-%d'%(I[i][1],int(I[i+1][1])-1)));a=E.codes_get_values(h).reshape(721,1440).astype(np.float32);E.codes_release(h);o[k]=np.where(np.abs(a)>1e6,0,a)[(0 if BOXC else 60):(721 if BOXC else 400)] # 75 to -10 north
            try: # how wet the ground is: share of the room between dry and full, the upper 4 inches count most
                w=[]
                for lv in('0-0.1 m below ground','0.1-0.4 m below ground'):i=next(i for i,q in enumerate(I) if q[3]=='SOILW' and q[4]==lv);h=E.codes_new_from_message(rd(b,'%s-%d'%(I[i][1],int(I[i+1][1])-1)));a=E.codes_get_values(h).reshape(721,1440).astype(np.float32);E.codes_release(h);w.append(np.where((np.abs(a)>1)|(a<=0),np.nan,a)[(0 if BOXC else 60):(721 if BOXC else 400)])
                o['sw']=np.clip((.6*w[0]+.4*w[1]-.04)/.38,.03,1)
            except Exception:pass
            if c:os.makedirs(cache,exist_ok=True);np.savez_compressed(c,**o)
            return o
        except Exception as e:err=e
    raise RuntimeError('no surface fields: %s'%err)
def _onto(s): # quarter-degree surface fields -> regional grid; water temperature is taken from water cells only
    ij=[((90 if BOXC else 75)-LA)*4,(LO%360)*4];wat=(s['land']<.5)*1.;t=np.where(wat>0,s['ts'],0.)
    for k in(1.2,3,9,40):
        a,b=gaussian_filter(t*wat,k,mode='nearest'),gaussian_filter(wat,k,mode='nearest');n=wat<.5;f=np.where(b>.02,a/np.maximum(b,1e-6),0);m=n&(b>.02);t=np.where(m,f,t);wat=np.where(m,1.,wat)
    q=lambda a:map_coordinates(a.astype(float),ij,order=1);x={}
    if 'sw' in s:ok=np.isfinite(s['sw'])*(s['land']>.5);b=gaussian_filter(ok.astype(float),1.2);v=gaussian_filter(np.where(ok>0,np.nan_to_num(s['sw']),0.),1.2)/np.maximum(b,1e-3);x={'sw':np.clip(q(np.where(b>.02,v,.5)),.03,1)}
    return {**x,'sst':np.maximum(q(t),271.35),'ice':q(s['ice']),'swe':q(np.where((s['land']<.5)|(s['swe']>5000),0,s['swe']))} # over water the file holds 9999 for no snow value
def _table(v,h): # one table of reports -> rows for us.c: hour, x, y, height, T, Td, u, v (along the grid), ground pressure, sea-level pressure
    v=np.asarray(v,float)
    if v.shape[1]==8: # the kit's own table (int16): lat, lon, pressure, temperature, dew point, height, kind, minutes. No wind. Only its ships and buoys are used: land comes from metar.py
        v=v[(v[:,7]<=40)&(v[:,6]==0)];n=lambda c,s:np.where(v[:,c]>-9000,v[:,c]/s,np.nan);sea=v[:,6]==0;a=np.stack([v[:,0]/100,v[:,1]/100,np.where(sea&~(v[:,5]>5),0,n(5,1)),n(3,10),n(4,10)]+[np.full(len(v),np.nan)]*2+[n(2,10),np.full(len(v),np.nan)],1)
    else:a=v[:,:9]
    y,x=ll2ij(a[:,0],a[:,1]);k=(x>4)&(x<NX-5)&(y>4)&(y<NY-5);a,x,y=a[k],x[k],y[k];r=map_coordinates(ROT,[y,x],order=1);u,w=a[:,5]*np.cos(r)-a[:,6]*np.sin(r),a[:,5]*np.sin(r)+a[:,6]*np.cos(r)
    z=a[:,2];P=a[:,8]*100;ps=np.where(np.isfinite(P)&np.isfinite(z),101325*((P/101325)**.190263-2.25577e-5*z)**(1/.190263),np.nan) # altimeter setting -> pressure at the station
    return np.stack([np.full(len(x),float(h)),x,y,z,a[:,3]+273.15,a[:,4]+273.15,u,w,ps,np.where(np.isfinite(ps),np.nan,a[:,7]*100)],1)
def air_at(C,z,y,x,h,wind=False): # the model's own air (deg C, or its wind in m/s) at height h (m) over places (row, column): C = columns of one hour, z = height of the ground
    from numpy import interp
    cs=z.shape[0]//C.shape[1];n=np.zeros(len(h));s=n.copy();J,I=(y-.5)/cs,(x-.5)/cs;j0,i0=np.floor(J).astype(int),np.floor(I).astype(int);A_,B_=AH[:,None],BH_[:,None]
    for dj in(0,1):
        for di in(0,1):
            j,i=np.clip(j0+dj,0,C.shape[1]-1),np.clip(i0+di,0,C.shape[2]-1);w=(1-abs(J-j).clip(0,1))*(1-abs(I-i).clip(0,1))+1e-3;ps=C[0,j,i];ph=A_+B_*ps;p=.5*(ph[1:]+ph[:-1]);T=C[5:5+L,j,i];X=T-273.15 if not wind else np.hypot(C[5+L:5+2*L,j,i],C[5+2*L:5+3*L,j,i]);zg=.25*(z[cs*j,cs*i]+z[cs*j+1,cs*i]+z[cs*j,cs*i+1]+z[cs*j+1,cs*i+1]);zz=np.zeros_like(T);b,q=zg,ps
            for k in range(L-1,-1,-1):zz[k]=b+287.05*T[k]/9.81*np.log(q/p[k]);b,q=zz[k],p[k]
            t=np.array([interp(h[m],zz[::-1,m],X[::-1,m]) for m in range(len(h))]);g=w*(h>zg+80);s+=g*t;n+=g
    return np.where(n>0,s/np.maximum(n,1e-9),np.nan)
def on_peaks(T2,C,z,zm,y,x,h,wind=False): # the 2 m temperature (deg C) at stations of height h where the ground of the model is at zm: a fixed step with height, but on ridges and peaks mostly the model's own air up there (as upT in us.c)
    t=T2+(0 if wind else (zm-h)*.0065);a=(.8 if wind else .75)*np.clip((h-zm-120)/120,0,1);k=a>0 # wind: up there about .8 of the free wind reaches the instrument
    if k.any():u=air_at(C,z,y[k],x[k],h[k],wind)*(.85 if wind else 1);t=t.copy();t[k]=np.where(np.isfinite(u),(1-a[k])*t[k]+a[k]*np.nan_to_num(u),t[k])
    return t
def run(states,t0,surface_reports,hours=48,balloons=None,warm=6,sfc=None,cache=None,dt_={'6':60,'3':float(os.environ.get('DT3',30))}.get(USR,120),env=None,keep=False,log=print,nudge=True,radar=True,start=None,fill=False): # start: hour of the first step, if not that of the first map. fill: no run, only the columns of the global maps on this grid
    """states: {hour from t0: state as oc.load() gives it}, 3-hourly or hourly, covering 0..hours; earlier ones (-6, -3: the global analyses) let the run start earlier and take in reports hour by hour.
    t0: hours since 1970. surface_reports: {hour since 1970: table} from metar.fetch and/or obs.surface tables, or a list of such dicts. balloons: {hour: list} as obs.balloons gives.
    -> dict: hours, T2 (C), RH2, U10, V10 (m/s, east and north), SLP (mb), rain, snow (mm since the start), T850 (C), Z500 ... each [hour,row,column] on the regional grid (LA, LO), 'stopped' = hour at which it broke off, or None"""
    import oc;exe=binary();F=fixed();F['veg']=np.where(F['land']>.5,np.clip(F['veg']+oc.plants(LA,LO),0,100),F['veg']);s=_onto(surface(t0,cache) if sfc is None else sfc);H=np.array(sorted(h for h in states if (-warm if start is None else start-3)<h+(start is None)*1e-6<=hours+3));hs=int(H[0]) if start is None else int(start);assert H[0]<=hs and H[-1]>=hours,('states must cover the forecast',H)
    # window of the global grid: rows from south to north are not needed, only that cubic lines through 4 points have room
    j=np.interp(-LA,-oc.LAT,np.arange(oc.NLAT));i=(LO%360)/360*oc.NLON;a,b=int(j.min())-3,int(j.max())+5;c,d=int(i.min())-3,int(i.max())+5;ii=np.arange(c,d)%oc.NLON;w=lambda f:np.ascontiguousarray(np.asarray(f)[...,a:b,:][...,ii]).astype('<f4').tobytes()
    R=[]
    if nudge:
        for D in(surface_reports if isinstance(surface_reports,(list,tuple)) else [surface_reports]):R+=[_table(v,h-t0) for h,v in(D or {}).items() if hs<=h-t0<=0 and len(v)]
    ob=np.concatenate(R) if R else np.zeros((0,10));q=ob[:,3].copy();ob=np.where(np.isfinite(ob),ob,M9);bl=[]
    for h,v in(balloons or {}).items():
        if nudge and hs<=h-t0<=0:
            for x in v:
                y,z=ll2ij(x[1],x[2])
                if 3<z<NX-4 and 3<y<NY-4:
                    Q=np.array([[np.nan if e is None else e for e in l] for l in x[4]],float);r=map_coordinates(ROT,[[y],[z]],order=1)[0];Q[3],Q[4]=Q[3]*np.cos(r)-Q[4]*np.sin(r),Q[3]*np.sin(r)+Q[4]*np.cos(r);bl.append(np.r_[h-t0,z,y,np.where(np.isfinite(Q),Q,M9).ravel()])
    bl=np.array(bl).reshape(-1,68);S=oc.S;at=lambda f:map_coordinates(np.concatenate([f,f[:,:4]],1),[j,i],order=1)
    # warmth of the top soil: the mean air temperature of the last day at the stations if known, else of the global model
    lap=lambda h:at(states[h]['t2'])+.0065*(at(S['zs'])/oc.G-F['z']);tm=np.mean([lap(h) for h in(H if start is not None else [h for h in H if 0<=h<24 and h%3==0])],0);X=[]
    for D in(surface_reports if isinstance(surface_reports,(list,tuple)) else [surface_reports]):
        for h,v in(D or {}).items():
            if -24<h-t0<=0 and len(v):o=_table(v,0);k=np.isfinite(o[:,4])&np.isfinite(o[:,3]);X.append(np.c_[np.full(k.sum(),(h-t0)%24),o[k][:,1:5]])
    if len(X)>=6 and hs<=0:
        X=np.concatenate(X);jj,kk=np.rint(X[:,2]).astype(int),np.rint(X[:,1]).astype(int);dv=X[:,4]+.0065*(X[:,3]-F['z'][jj,kk])-tm[jj,kk];n=np.zeros((NY,NX));e=n.copy();np.add.at(n,(jj,kk),1);np.add.at(e,(jj,kk),dv);tm=tm+gaussian_filter(e,4)/(gaussian_filter(n,4)+.05)
    td=at(S['tdeep'])+.0065*(at(S['zs'])/oc.G-F['z']);forest=np.clip(F['z0']/.5,0,1);frac=np.clip(s['swe']/20,0,1);alb=np.where(F['land']>.5,.2-.05*F['veg']/100-.03*forest,.07);alb=alb*(1-frac)+frac*(.68-.36*forest);alb=np.where((F['land']<=.5),np.where(s['ice']>.5,.6,.07),alb)
    g=states[min(H,key=abs)];x=np.linspace(.45,1,40);ps=np.exp(at(g['lnps']));Ph=(oc.SF[:,None]*ps[::9,::9].ravel()[None]/1e5)**.2857;th=np.stack([at(t)[::9,::9].ravel() for t in g['T']])/Ph;m=(Ph>.45);cf=np.polyfit(Ph[m],th[m],3)[::-1] # mean warmth of the air, which the pressure force is measured against
    tt=H0+dt.timedelta(hours=float(t0));hd=[NX,NY,L,oc.L,d-c,b-a,len(H),hs,hours,tt.hour+tt.minute/60,tt.timetuple().tm_yday-1+tt.hour/24,dt_,DX,len(ob),len(bl),.5]
    CK=W+'ck_%s_%dx%d_%s_%d_%d_%d'%(USR,NX,NY,(BOXC or AREA).replace(',','_'),int(t0),hs,hours) if os.environ.get('CKON') and not fill and hours>0 and not any(k in (env or {}) for k in('STORM','NEST','PSAVE')) else None # the run keeps its state about every minute, and goes on from there when the machine was restarted
    tag='%s/us_%d_%d'%(W[:-1] if CK else os.environ.get('TMPDIR','/tmp'),os.getpid(),int(t0));f4=lambda a:np.asarray(a).astype('<f4').tobytes();sw=np.where(F['land']>.5,s['swe'],0)
    with open(tag+'.in','wb') as f:
        for z in(hd,cf,AH,BH_,oc.SH,H):f.write(f4(z))
        f.write(w(S['zs']/oc.G))
        for z in(MM,1.45842e-4*np.sin(np.radians(LA)),F['z'],F['land'],F['z0'],F['veg'],F['sd'],ROT,LA,LO,s['sst'],s['ice'],sw,td,tm,alb,j-a,i-c):f.write(f4(z))
        f.write(f4(ob));f.write(f4(bl))
        for h in H:
            for k in('u','v','T','q','lnps','ts','t2'):f.write(w(states[h][k]))
    env=dict(env or {})
    if os.environ.get('CURD'):
        try:
            import ocean;ce,cn=ocean.onto(LA,LO,os.environ['CURD']);cc,cs=np.cos(ROT),np.sin(ROT);sea_=F['land']<=.5;np.stack([(ce*cc-cn*cs)*sea_,(ce*cs+cn*cc)*sea_]).astype('<f4').tofile(tag+'.cur');env['CURU']=tag+'.cur'
        except Exception as e:log('NOTE currents not used: '+repr(e)[:160])
    if radar and hs<0 and (BOXDX or not BOXC) and not os.environ.get('NORADAR'):
        try:
            import radar as rr;q=rr.fetch(t0,(NY,NX),ll2ij,(cache or '/tmp')+'/st4',log,grid=(LA,LO),pics=rr.pictures([W+'in/obs*',W+'obs_now*']))
            done=False
            if USR in('3','6') and q is not None and not os.environ.get('NOECHO'): # radar pictures too (echoes that never reach the ground, dry slots, where storms are moving)
                try:
                    import echo;echo.KM=DX/1000;ut=lambda h:dt.datetime(1970,1,1)+dt.timedelta(hours=float(h));nw=os.environ.get('NOW');nw=dt.datetime.strptime(nw,'%Y-%m-%dT%H:%M:%SZ') if nw else dt.datetime.now(dt.timezone.utc).replace(tzinfo=None);nh=min(-int(np.floor(hs)),len(q))
                    ec=echo.slots(ut(t0),nh,nw if hours>0 and not os.environ.get('NOTAIL') else None,(LA,LO),(NY,NX),(cache or '/tmp')+'/echo',{k-len(q)+1:q[k] for k in range(len(q))},log,not os.environ.get('NOTRACK'))
                    if ec:echo.file(ec,tag+'.rad');env['RADAR']=tag+'.rad';env.pop('RADTAIL',None);done=True
                except Exception as e:log('NOTE radar pictures not used: '+repr(e)[:160])
            if q is not None and not done:tl=rr.after(t0,dt.datetime.strptime(os.environ['NOW'],'%Y-%m-%dT%H:%M:%SZ') if os.environ.get('NOW') else dt.datetime.now(dt.timezone.utc).replace(tzinfo=None),(LA,LO),(NY,NX),(cache or '/tmp')+'/st4',log) if hours>0 and not os.environ.get('NOTAIL') and not os.environ.get('NOWLIVE') else None;rr.file(q,tag+'.rad',tl);env['RADAR']=tag+'.rad';env['RADTAIL']=str(tl[0] if tl else 0)
        except Exception as e:log('NOTE radar rain not used: '+repr(e)[:160])
    if 'sw' in s:np.asarray(s['sw']).astype('<f4').tofile(tag+'.soil');env['SOILW']=tag+'.soil'
    if fill:env['FILL']='1'
    out=None;KO=None
    if CK and os.environ.get('GOON_AFTER') and os.path.exists(CK+'.bin') and os.path.exists(CK+'.json'): # everything is ready as it was before the restart: the same files, the same settings
        try:
            KO=json.load(open(CK+'.json'));assert all(os.path.exists(KO['tag']+e) for e in('.in','.out','.all')) and not any(v.startswith(KO['tag']) and not os.path.exists(v) for v in KO['env'].values())
            [os.remove(tag+e) for e in('.in','.rad','.cur','.soil') if os.path.exists(tag+e) and tag!=KO['tag']];tag,env,dt_=KO['tag'],{**KO['env'],'CKGO':'1'},KO['dt']
        except Exception as e:log('NOTE the kept state is not used:',repr(e)[:160]);KO=None
    steps=[dt_,dt_*.6]
    while steps: # a run that breaks off is tried once more with shorter steps
        step=steps.pop(0)
        if os.path.exists(tag+'.all') and not KO:os.remove(tag+'.all')
        if CK:
            env={**env,'CKPT':CK+'.bin'}
            if not KO:json.dump({'tag':tag,'env':env,'dt':step},open(CK+'.json','w'));os.path.exists(CK+'.bin') and os.remove(CK+'.bin')
        if step!=dt_:log('regional run broke off, once more with shorter steps');f=open(tag+'.in','r+b');f.seek(44);f.write(f4([step]));f.close()
        # what the world run has learned about the ground and calm nights counts as a factor on this model's own values
        r=subprocess.run([exe,tag+'.in',tag+'.out']+[tag+'.all'],capture_output=True,text=True,env={**{k:('%.5g'%(float(v)*{'SKIN':8/12.999,'TAIL':4/8.4018}[k]) if k in('SKIN','TAIL') and os.environ.get('USRES','6')!='3' else v) for k,v in os.environ.items() if k not in('LAM','TCV')},'OMP_NUM_THREADS':os.environ.get('OMP_NUM_THREADS','2'),'OMP_WAIT_POLICY':'passive',**(env or {})});log(r.stdout.strip()[-6000:]+r.stderr[-500:]);a=np.fromfile(tag+'.out','<f4').reshape(-1,1+len(NAMES)*NX*NY);n=len(a)
        if out is None or n>len(out):out=a
        if KO:
            env.pop('CKGO',None);KO=None
            if r.returncode==7:log('NOTE the kept state could not be read, this run starts anew');out=None;steps.insert(0,step);continue
        if r.returncode==0:break
        if r.returncode in(1,2,4,7):raise RuntimeError('regional model: code %d %s'%(r.returncode,r.stderr[-300:]))
    [os.remove(tag+e) for e in('.rad','.cur','.soil') if os.path.exists(tag+e)];CK and [os.remove(CK+e) for e in('.bin','.json') if os.path.exists(CK+e)]
    cs=int(env.get('COLS',2))
    if fill:
        if r.returncode:raise RuntimeError('columns of the global maps: code %d'%r.returncode)
        a=np.fromfile(tag+'.all','<f4').reshape(-1,5+4*L,NY//cs,NX//cs);[os.remove(tag+e) for e in('.in','.out','.all')];return a
    if hours==0: # only the hours before the start: its picture of the weather now, for the global model
        if r.returncode:raise RuntimeError('regional model: code %d'%r.returncode)
        a=np.fromfile(tag+'.all','<f4').reshape(-1,NY,NX);[os.remove(tag+e) for e in('.in','.out','.all')];c,e=np.cos(ROT),np.sin(ROT);u,v=a[1+L:1+2*L],a[1+2*L:1+3*L];return {'ps':a[0],'T':a[1:1+L],'u':u*c+v*e,'v':-u*e+v*c,'q':a[1+3*L:],'z':F['z']}
    if not(keep or os.environ.get('KEEP')):[os.remove(tag+e) for e in('.in','.out')]
    if out is None or len(out)<min(hours-max(hs,0)+1,2):raise RuntimeError('regional model broke off at once')
    col=None
    try:col=np.fromfile(tag+'.all','<f4').reshape(-1,5+4*L,NY//cs,NX//cs).copy();os.remove(tag+'.all')
    except Exception as x:log('no columns for soundings',repr(x)[:100])
    ok=r.returncode==0;A=out[:,1:].reshape(-1,len(NAMES),NY,NX);o={k:A[:,q].copy() for q,k in enumerate(NAMES)};c,e=np.cos(ROT),np.sin(ROT);o['U10'],o['V10']=o['U10']*c+o['V10']*e,-o['U10']*e+o['V10']*c
    for k in('T2','T850','Tskin'):o[k]-=273.15
    w=np.clip((gaussian_filter(F['z'],3)-350)/700,0,1);o['SLP']=o['SLP']*(1-w)+w*np.stack([gaussian_filter(x,3) for x in o['SLP']]) # over the mountains only the broad pattern of sea-level pressure means anything
    n=len(A) if ok else max(len(A)-3,1);o={k:v[:n] for k,v in o.items()};o.update(columns=(col if ok or start is not None else col[:(n-1)//3+1]) if col is not None else None,hours=np.rint(out[:n,0]).astype(int),stopped=None if ok else int(round(out[-1,0])),t0=float(t0),z=F['z'],land=F['land'],outer={int(h):slim(states[h]) for h in H if h>=0} if hasattr(oc,'slp') else {});return o # the last hours before a break are left out
def slim(s): # what the page's maps need of a global state outside the regional grid: a few flat maps instead of all layers, a tenth of the memory
    import oc
    if 'slp' in s:return s
    f=lambda a:np.asarray(a,np.float32);return {**{k:f(s[k]) for k in('t2','u10','v10','rain') if k in s},'slp':f(oc.slp(s)),'t850':f(oc.onp(s['T'],s['lnps'],850,True)),'rh':f(np.clip(s['q'][oc.L-1]/oc.qsat(s['t2'],np.exp(s['lnps'])),.03,1))}
def into(an,m,share=.35,log=print,flat=False): # flat: only what changes, on the columns inside the box -> (which columns, {name: change}); takes a tenth of the memory
    """puts part of what the fine model sees now (m: run(...,hours=0)) into the global state an: temperature, wind and moisture inside its box, less toward the edges and none above about 200 mb. Ground pressure stays the global one. -> new state"""
    import oc
    y,x=ll2ij(oc.LA,oc.LO);e=np.minimum(np.minimum(x,NX-1-x),np.minimum(y,NY-1-y));k=e>4;edge=np.clip((e[k]-6)/22,0,1);edge=edge*edge*(3-2*edge);cell=np.pi/oc.NLAT*oc.A/DX;f=lambda a:map_coordinates(gaussian_filter(a,cell*.42,mode='nearest'),[y[k],x[k]],order=1);edge=edge*np.clip(f(m['w'].astype(float))*1.6-.6,0,1) if 'w' in m else edge # cells averaged to the size of a global one
    P=(.5*(AH[1:]+AH[:-1]+0)[:,None,None]+.5*(BH_[1:]+BH_[:-1])[:,None,None]*m['ps']).astype(np.float32);ps,z=f(m['ps']),f(m['z']);lp=np.stack([f(a) for a in np.log(P)]);M={n:np.stack([f(a) for a in m[n]]) for n in('T','u','v')};M['rh']=np.stack([f(a) for a in m['q']/oc.qsat(m['T'],P)])
    G={n:an[n][:,k] for n in('T','u','v')};gp=an['lnps'][k];gl=np.log(oc.SF)[:,None]+gp;G['rh']=an['q'][:,k]/oc.qsat(G['T'],np.exp(gl));zg=oc.S['zs'][k]/oc.G;sg=oc.SF;c=lambda a,at:oc.column(a[:,:,None],lp[:,:,None],at[:,:,None])[:,:,0]
    near=np.clip((sg-.75)/.2,0,1)[:,None];on=gl;ground=np.log(sg)[:,None]+np.log(ps);D={}
    for n in M: # close to the ground at the same height above it, higher up at the same pressure
        a=c(M[n],ground)+(.0065*(z-zg) if n=='T' else 0);D[n]=near*a+(1-near)*c(M[n],np.minimum(on,ground))-G[n]
    top=np.clip((np.exp(gl)/100-200)/150,0,1);w=share*edge*top;lim={'T':4,'u':10,'v':10,'rh':.5};o=None if flat else {n:v.copy() for n,v in an.items()};s=np.cos(np.radians(oc.LA[k]))*edge;txt=[]
    for n in D:
        d=D[n];d=d-(d*s).sum(1,keepdims=True)/s.sum();txt.append('%s %.2f'%(n,np.sqrt((d[sg>.3]**2*s).sum()/s.sum()/(sg>.3).sum())));D[n]=np.clip(d,-lim[n],lim[n])*w # a difference of the box as a whole says more about the two models than about the weather
    if flat:t_=G['T']+D['T']*.6;log('fine model against the global one:',', '.join(txt));return k,{'u':D['u'],'v':D['v'],'T':D['T']*.6,'q':np.clip(G['rh']+D['rh'],.005,np.maximum(G['rh'],1.0))*oc.qsat(t_,np.exp(gl))-an['q'][:,k]}
    o['T'][:,k]+=D['T']*.6;o['u'][:,k]+=D['u'];o['v'][:,k]+=D['v'];o['q'][:,k]=np.clip(G['rh']+D['rh'],.005,np.maximum(G['rh'],1.0))*oc.qsat(o['T'][:,k],np.exp(gl));log('fine model against the global one:',', '.join(txt));return o
def _page(): # one kind of field on the page's regular map; near and beyond the edge of the regional grid the global model takes over
    import oc
    la=BOX[3]-(np.arange(BH)+.5)*(BOX[3]-BOX[1])/BH;lo=BOX[0]+(np.arange(BW)+.5)*(BOX[2]-BOX[0])/BW;lo,la=np.meshgrid(lo,la);y,x=ll2ij(la,lo);e=np.minimum(np.minimum(x,NX-1-x),np.minimum(y,NY-1-y));w=np.clip((e-3)/8,0,1);j=np.interp(-la,-oc.LAT,np.arange(oc.NLAT));i=(lo%360)/360*oc.NLON
    g=lambda a:map_coordinates(np.concatenate([a,a[:,:4]],1),[j,i],order=1);r=lambda a:map_coordinates(a,[np.clip(y,0,NY-1),np.clip(x,0,NX-1)],order=1);zg=g(oc.S['zs'])/oc.G;return w,g,r,zg
def soundings(f,out,run,an,made):
    """one file for every three hours (out/snd<n>.json) with the air column above every second point, and out/sndmeta.json with what the page needs to read them. Layers are laid out as tiles of one picture for each quantity."""
    import oc,math
    for x in __import__('glob').glob(out+'snd*.json'):os.remove(x)
    c=f.get('columns')
    if c is None or len(c)<3:return 0
    ny,nx=NY//2,NX//2;P2_=lambda a,b:(lambda v:np.pad(v,((0,(-v.shape[0])%8),(0,(-v.shape[1])%8)),'edge'))(a);co,si=np.cos(ROT[::2,::2]),np.sin(ROT[::2,::2]);tot=0
    def tiles(v,q,s=1,rng=None): # v: [layer,row,column] -> picture six tiles wide, and the range of each tile
        v=v[:,::s,::s];w,z=[],[]
        for a in v:lo,hi=(float(a.min()),float(a.max())) if rng is None else rng;hi=max(hi,lo+.5);z.append([round(lo,2),round(hi,2)]);w.append(P2_(np.clip((a-lo)/(hi-lo)*255,0,255),0))
        while len(w)%6:w.append(w[-1]*0+128)
        im=np.concatenate([np.concatenate(w[i:i+6],1) for i in range(0,len(w),6)]);return {'d':'data:image/webp;base64,'+base64.b64encode(cv2.imencode('.webp',np.rint(im).astype(np.uint8),[cv2.IMWRITE_WEBP_QUALITY,q])[1]).decode(),'r':z if rng is None else rng,'w':w[0].shape[1],'h':w[0].shape[0],'n':len(v),'s':s}
    for n,a in enumerate(c):
        ps=a[0];p=.5*(AH[1:]+AH[:-1])[:,None,None]+.5*(BH_[1:]+BH_[:-1])[:,None,None]*ps;T,u,v,q=a[5:5+L],a[5+L:5+2*L],a[5+2*L:5+3*L],a[5+3*L:];rh=np.clip(q/oc.qsat(T,p),.01,1.05);r2=np.clip(a[2]/oc.qsat(a[1],ps),.01,1.05);U=np.concatenate([(a[3]*co+a[4]*si)[None],u*co+v*si]);V=np.concatenate([(-a[3]*si+a[4]*co)[None],-u*si+v*co])
        for d,s1,s2 in((0,1,2),(10,1,3),(20,1,3),(26,1,4),(12,2,4),(26,2,4)): # finer or coarser pictures, so that a document always fits
            j={'made':made,'h':3*n,'P':tiles(ps[None]/100,101),'T':tiles(np.concatenate([a[1][None],T])-273.15,88-d,s1),'H':tiles(np.sqrt(np.concatenate([r2[None],rh]))*100,82-d,s1,[0,103]),'U':tiles(U,86-d,s2),'V':tiles(V,86-d,s2)};s=json.dumps(j,separators=(',',':')) # moisture as the root of the relative humidity: finer steps where it is dry
            if len(s)<250000:break
        tot+=len(s);open(out+'snd%d.json'%n,'w').write(s)
    ph=lambda x:round(float(x),6);json.dump({'id':made[:16].translate(str.maketrans('','','-:T')),'made':made,'run':run,'an':an,'hours':len(c),'step':3,'nx':nx,'ny':ny,'grid':{'dx':DX*2,'lon0':LON0,'n':float(_n),'F':float(_F),'r0':float(_r0),'re':RE,'cx':C0I/2,'cy':C0J/2},'a':[ph(x) for x in .5*(AH[1:]+AH[:-1])/100],'b':[ph(x) for x in .5*(BH_[1:]+BH_[:-1])],'z':tiles(np.maximum(f['z'][::2,::2],0)[None],92)},open(out+'sndmeta.json','w'));return tot
def export(f,path,run=None,an=None,made=None,q=dict(T=84,R=80,P=88,U=80,H=66,W=74)):
    """writes the page file; run and an: names of the run and of its analysis time (default: the start), as ISO texts"""
    import oc
    w,g,r,zg=_page();iso=lambda h:(H0+dt.timedelta(hours=float(h))).strftime('%Y-%m-%dT%H:%M:%SZ');J=lambda a,k:'data:image/jpeg;base64,'+base64.b64encode(cv2.imencode('.jpg',np.clip(np.rint(a),0,255).astype(np.uint8),[cv2.IMWRITE_JPEG_QUALITY,q[k]])[1]).decode();lin=lambda x,a,b:(x-a)/(b-a)*255
    z=w*r(f['z'])+(1-w)*zg;H=list(f['hours']);O=f['outer'];oh=np.array(sorted(O));n=int(max(48,H[-1]));D={'run':run or iso(f['t0']),'an':an or iso(f['t0']),'made':made or dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),'box':BOX,'w':BW,'h':BH,'step':1,'dx_km':round(DX/1000,1)};D.update({k:[None]*(n+1) for k in'TRPUHW'})
    if f.get('stopped') is not None:D['stopped']=f['stopped']
    def out(k,h): # global field at any hour, between two of its maps
        a=oh[oh<=h].max();b=oh[oh>=h].min();v=lambda s:{'T':lambda:g(s['t2'])-273.15+(zg-z)*.0065,'P':lambda:g(s['slp']),'U':lambda:g(s['t850'])-273.15,'H':lambda:g(s['rh'])*100,'W':lambda:np.hypot(g(s['u10']),g(s['v10'])),'R':lambda:g(s['rain'])}[k]();x=v(O[a]);return x if a==b else x+(v(O[b])-x)*(h-a)/(b-a)
    for m,h in enumerate(H):
        A=lambda k,v:w*v+(1-w)*out(k,h) if (w<1).any() else v
        D['T'][h]=J(lin(A('T',r(f['T2'][m])),-60,48),'T')
        if m and h-H[m-1] in(1,3):b=int(h-H[m-1]);v=np.maximum(r(np.maximum(f['rain'][m]-f['rain'][m-1],0)),0)/b;v=np.maximum(w*v+(1-w)*(out('R',h)-out('R',h-b))/b,0);D['R'][h]=J(np.where(v>.036,np.maximum(8,255*np.log(np.maximum(v,.036)/.036)/np.log(300)),0),'R')
        if h%3==0:D['P'][h]=J(lin(A('P',r(f['SLP'][m])),935,1065),'P');D['U'][h]=J(lin(A('U',r(f['T850'][m])),-50,38),'U');D['H'][h]=J(A('H',r(f['RH2'][m]))*2.55,'H');D['W'][h]=J(A('W',np.hypot(r(f['U10'][m]),r(f['V10'][m])))*5.1,'W')
    if f['smoke'].max()>5 and not BOXC: # smoke near the ground, every 3 hours
        D['K']=[None]*(n+1)
        for m,h in enumerate(H):
            if h%3==0:v=r(f['smoke'][m])*w;D['K'][h]=J(np.where(v>1.15,36*np.log(np.maximum(v,1.15)),0),'H')
    if f.get('columns') is not None and not BOXC: # thunderstorm danger and fog, every 3 hours
        try:
            import hazards;S,Fg,_=hazards.haz(f,AH,BH_);later_=f.get('later') or {};up=lambda a:np.repeat(np.repeat(a,2,0),2,1)[:NY,:NX];D['S']=[None]*(n+1);D['F']=[None]*(n+1)
            for i in range(len(S)):
                h=3*i
                if h<=n:D['S'][h]=J(cv2.GaussianBlur((w*r(up(S[i]))).astype(np.float32),(0,0),.8)*80,'H');D['F'][h]=J(w*r(up(Fg[i]))*250,'H')
            for h,(s_,g_) in later_.items():D['S'][h]=J(cv2.GaussianBlur((w*r(up(s_))).astype(np.float32),(0,0),.8)*80,'H');D['F'][h]=J(w*r(up(g_))*250,'H')
        except Exception as e:print('NOTE hazards',repr(e)[:200])
    D['elev']='data:image/jpeg;base64,'+base64.b64encode(cv2.imencode('.jpg',np.clip(np.rint(z/4000*255),0,255).astype(np.uint8),[cv2.IMWRITE_JPEG_QUALITY,90])[1]).decode()
    s=json.dumps(D,separators=(',',':'));open(path,'w').write(s);return len(s)
