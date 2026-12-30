"""Opus Core: how observations correct the model's state. One solution for the whole globe in which heights, temperature and wind
belong together: a pressure report also corrects the wind around it, and a measured wind also corrects the pressure pattern.
(Statistical interpolation as used by weather centers, with all reports in one system; the solver is sol.c.)"""
from oc import *
import da,ctypes,time
RE=6371.;LV=np.array(json.loads(os.environ.get('LVS','[1000,925,850,700,500,400,300,250,200,150,100,70,50,30,20,10]')),float);LP=np.log(LV);NL=len(LV);OLD=np.log([1000,850,700,500,400,300,200,100.])
ENV=lambda k,d:float(os.environ.get(k,d));ip=lambda v:np.interp(-LP,-OLD,v)
SZ0=ip([24,22,22,28,34,40,40,36.]);SZ0=np.where(LV<100,np.interp(-LP,-np.log([100,70,50,30,20,10.]),[36,55,80,110,150,230.]),SZ0)          # first guess of the background error of height, m; scaled by what the day's reports show
L1,L2,W1=ENV('L1',320),ENV('L2',750),ENV('W1',.55) # km, share of the short one
LF,ROT=ENV('LF',380),ENV('ROT',.8)                 # wind that does not follow the pressure pattern: size, rotating share
KZ,KW,KU,KB=ENV('KZ',1.15),ENV('KW',1),ENV('KU',1.5),ENV('KB',.8)
KO={1:ENV('E1',1.25),2:ENV('E2',1),3:ENV('E3',1),4:ENV('E4',1),5:ENV('E5',1),6:ENV('E6',1),7:ENV('E7',1)} # factors on the wind errors of winds.py by kind
GATE=ENV('GATE',4.)
TURN=ENV('TURN',18) # degrees: friction turns the wind at the surface toward low pressure
C10=ENV('C10',.8) # change of the 10 m wind for a change of the wind at 1000 hPa
def vc(d1=ENV('D1',1.15),d2=ENV('D2',.45),w=ENV('DW',.72)):q=(LP[:,None]-LP[None])**2;return w*np.exp(-q/2/d1**2)+(1-w)*np.exp(-q/2/d2**2)
CU=np.exp(-(LP[:,None]-LP[None])**2/2/ENV('DU',.22)**2)
def alpha(la):f=1.458e-4*np.sin(np.radians(la));return 9.80665*f/(f*f+(4.5e-5)**2)/1e3 # per km
def sl(la):return KB*(.28+.72*(1-np.exp(-(np.asarray(la)/27.)**2)))
def su(la):return KU*(1.6+2.6*np.exp(-(np.asarray(la)/16.)**2))
def base(la,lo):
    a,o=np.radians(la),np.radians(lo);c,s=np.cos(a),np.sin(a);return RE*np.stack([c*np.cos(o),c*np.sin(o),s]),np.stack([-np.sin(o),np.cos(o),0*o]),np.stack([-s*np.cos(o),-s*np.sin(o),c])
def lib():
    if not hasattr(lib,'x'):
        if not os.path.exists(W+'sol.so') or os.path.getmtime(W+'sol.so')<os.path.getmtime(W+'sol.c'):subprocess.run(['gcc','-w','-O3',*(['-march=native'] if os.uname().machine=='x86_64' else ['-mcpu=native','-fsigned-char']),'-ffast-math','-fopenmp','-shared','-fPIC',W+'sol.c','-o',W+'sol.so','-lm'],check=True)
        lib.x=ctypes.CDLL(W+'sol.so')
    return lib.x
class Pts(ctypes.Structure):_fields_=[('n',ctypes.c_int),('nl',ctypes.c_int)]+[(k,ctypes.c_void_p) for k in('x','D','T','S','h','q','u','V')]
class Par(ctypes.Structure):_fields_=[('ns',ctypes.c_int),('L',ctypes.c_float*4),('w',ctypes.c_float*4),('Lf',ctypes.c_float),('rot',ctypes.c_float),('cut',ctypes.c_float)]
f4=lambda a:np.ascontiguousarray(a,np.float32);ad=lambda a:a.ctypes.data_as(ctypes.c_void_p);PAR=Par(2,(L1,L2),(W1,1-W1),LF,ROT,ENV('CUT',2500))
class Obs: # kind 0: height (or a mix of levels), 1: east wind, 2: north wind; g: how many errors off a report may be before it counts less (0: no limit); t: angle between the wind and the balanced wind, for winds near the surface
    def __init__(s):s.r=[]
    def add(s,la,lo,kind,V,d,e,g=0,t=0.):n=len(la);s.r.append((np.asarray(la,float),np.asarray(lo,float),np.full(n,kind),np.broadcast_to(V,(n,NL)).astype(np.float32),np.asarray(d,float),np.broadcast_to(e,n).astype(float),np.full(n,float(g)),np.broadcast_to(t,n).astype(float)))
    def done(s):
        a=[np.concatenate([x[i] for x in s.r]) for i in range(8)];n=int(round(np.pi*RE/650));j=np.clip(((a[0]+90)/180*n).astype(int),0,n-1);m=np.maximum(np.round(2*n*np.cos(np.radians((j+.5)*180/n-90))),3);k=j*1000+((a[1]%360)/360*m).astype(int) # patches of the globe
        o=np.argsort(k,kind='stable');s.la,s.lo,s.k,s.V,s.d,s.e,s.g,s.t=[x[o] for x in a];s.st=f4(0);u,c=np.unique(k[o],return_counts=True);s.st=np.concatenate([[0],np.cumsum(c)]).astype(np.int32);return s
def points(o,f): # f: size of the height error on the grid relative to normal
    X,E,N=base(o.la,o.lo);a=alpha(o.la);u,v=(o.k==1)*1.,(o.k==2)*1.;c,z=np.cos(o.t)*a,np.sin(o.t)*a;keep=[f4(x) for x in(X,-N*(c*u+z*v)+E*(c*v-z*u),-N*u+E*v,E*u+N*v,(o.k==0)*1.,sl(o.la)*f(o.la,o.lo),su(o.la),o.V.T)];p=Pts(len(o.d),NL,*[x.ctypes.data for x in keep]);p.keep=keep;return p
def solve(o,p,C,CF,rounds=2):
    w=np.zeros(len(o.d),np.float32);hx=np.zeros_like(w);r=f4(o.e**2);d=f4(o.d);g=f4(o.g);it=lib().solve(ctypes.byref(p),ctypes.byref(PAR),ad(C),ad(CF),len(o.st)-1,ad(o.st),ad(r),ad(d),ad(w),ad(hx),200,ctypes.c_float(ENV('TOL',.004)),rounds,ad(g));assert it>=0 and np.isfinite(w).all(),('solver',it);return w,hx,it
def fields(o,p,w,C,CF,f,step=2*MF): # corrections on the grid: height on LV, and the free part of the wind
    j,i=np.arange(0,NLAT,step),np.arange(0,NLON,step);la,lo=[x.ravel() for x in np.meshgrid(LAT[j],LON[i],indexing='ij')];X,E,N=[f4(x) for x in base(la,lo)];n=len(la);O=[np.zeros((NL,n),np.float32) for _ in range(3)];q,u=f4(sl(la)*f(la,lo)),f4(su(la));lib().apply(ctypes.byref(p),ctypes.byref(PAR),ad(C),ad(CF),len(o.st)-1,ad(o.st),ad(w),n,ad(X),ad(E),ad(N),ad(q),ad(u),*[ad(x) for x in O])
    def big(F):
        F=F.reshape(NL,len(j),len(i));b=np.concatenate([F,F[...,:1]],-1);J,I=np.meshgrid(np.minimum(np.arange(NLAT)/step,len(j)-1),np.arange(NLON)/step,indexing='ij');return np.stack([map_coordinates(x,[J,I],order=3,mode='nearest') for x in b])
    return [big(x) for x in O]
def bwind(Z): # wind that belongs to a height correction
    a=alpha(LA)*1e3;dl=2*np.pi/NLON;ex=(np.roll(Z,-1,-1)-np.roll(Z,1,-1))/(2*dl*A*np.maximum(CO,.06));ny=np.gradient(Z,np.radians(LAT),axis=-2)/A;return -a*ny,a*ex
def detail(st,balloons,tab,msg): # what the layers above cannot show: sharp temperature steps and humidity at balloons, warmth and moisture near the ground
    import dec
    at=da.at;p=SF[:,None,None]*np.exp(st['lnps'])/100;x=np.log(p);hr=[]
    if balloons and len(balloons)>=8:
        la,lo=[np.array([b[i] for b in balloons],float) for i in(1,2)];Q=np.array([b[4] for b in balloons],float);pb=at(np.exp(st['lnps'])/100,la,lo);lv=[925,850,700,500,400,300,250,200,150,100];FT=[];have=[]
        for l in lv:
            i=int(np.flatnonzero(dec.LV==l)[0]);d=Q[:,1,i]-at(onp(st['T'],st['lnps'],l,l>800),la,lo);ok=np.isfinite(d)&(np.abs(d)<12)&(pb>l+8)
            if ok.sum()<8:continue
            f,_=da.gridfit(la[ok],lo[ok],d[ok],np.ones(ok.sum()),((450,.7),(260,.6)));FT.append(f);have.append(l)
        X=np.stack(FT[::-1]);lq=np.log(have[::-1]);i=np.clip(np.searchsorted(lq,x),1,len(lq)-1);h=np.clip((x-lq[i-1])/(lq[i]-lq[i-1]),0,1);st['T']+=(np.take_along_axis(X,i-1,0)*(1-h)+np.take_along_axis(X,i,0)*h)*np.clip((p-60)/60,0,1)*.8
        for l in(925,850,700,500,400):
            i=int(np.flatnonzero(dec.LV==l)[0]);T=Q[:,1,i];rh=qsat(T-Q[:,2,i],l*100.)/qsat(T,l*100.);m=onp(st['q'],st['lnps'],l)/qsat(onp(st['T'],st['lnps'],l),l*100.);d=np.clip(rh,.02,1)-at(m,la,lo);ok=np.isfinite(d)&(pb>l+5)
            if ok.sum()<8:continue
            hr.append('%d: %.1f(%+.1f)'%(l,100*np.sqrt(np.mean(d[ok]**2)),100*d[ok].mean()))
            f,_=da.gridfit(la[ok],lo[ok],d[ok],np.ones(ok.sum()),((450,.6),(250,.5)));wv=np.exp(-((x-np.log(l))/(.09 if l>900 else .15))**2);st['q']=np.clip(st['q']+wv*f*qsat(st['T'],p*100),1e-7,None)
    if hr:msg.append('balloon humidity misses %% %s'%' '.join(hr))
    if tab is not None:
        la,lo=tab[:,0]/100.,tab[:,1]/100.;el=np.where(tab[:,5]>-9000,tab[:,5],9999).astype(float);sea=tab[:,6]==0;late=np.exp(-(tab[:,7]/80.)**2);zs=S['zs']/9.80665;t2=st['t2'] if 't2' in st else st['T'][L-1]+.6;m=(tab[:,3]>-9000)&(el<2500);T=tab[m,3]/10.+273.15;a,o=la[m],lo[m];h=np.where(sea[m],0,el[m]);d=T-(at(t2,a,o)+np.where(sea[m],0,(at(zs,a,o)-h)*.0062));w=late[m]*np.where(sea[m],.6,np.exp(-((at(zs,a,o)-h)/500.)**2));tp=((600,.5),(300,.35),(170,.4));ok=da.buddies(a,o,d,w,5.5,tp);f,fit=da.gridfit(a[ok],o[ok],np.clip(d[ok],-15,15),w[ok],tp);msg.append('2 m temperature %d, miss %.1f'%(ok.sum(),np.sqrt((d[ok]**2).mean())))
        KT=ENV('KT',.7)
        for k,x in enumerate(ramp([.76,.835,.90,.9525,.9875],[0,.05,.2,.5,.8])):st['T'][k]+=f*x*KT
        st['ts']=np.where(S['land']>.5,st['ts']+f*.9,st['ts']);st['t2']=t2+f;m=(tab[:,4]>-9000)&(el<1200);a,o=la[m],lo[m];q=qsat(tab[m,4]/10.+273.15,at(np.exp(st['lnps']),a,o))*np.where(sea[m],ENV('SEAQ',.945),1);d=q-at(st['q'][L-1],a,o);ok=np.abs(d)<.007;f,_=da.gridfit(a[ok],o[ok],d[ok],late[m][ok],((450,.5),(250,.4)))
        for k,(x,y) in enumerate(zip(ramp([.835,.90,.9525,.9875],[0,.3,.6,.8]),ramp([.835,.90,.9525,.9875],[0,ENV('SQ1',.1),ENV('SQ2',.3),.6]))):st['q'][k]=st['q'][k]+f*np.where(S['land']>.5,x,y)
    st['q']=np.clip(st['q'],1e-7,qsat(st['T'],p*100))
def analyse(st,t,balloons,tab,sat=True,wide=1.,moist=True,winds=None,snd=None,bias=None,hum=None):
    """balloons: [[id,lat,lon,ps,[z,T,dep,u,v] on 13 levels]], tab: surface table, winds: table of winds.py (lat, lon, hPa, u, v, error, kind)"""
    import dec
    bg=st;st={k:v.copy() for k,v in st.items()};msg=[];o=Obs();at=da.at;ps=np.exp(bg['lnps'])/100;ph=phi(bg);Zb=np.stack([zp(bg,p,ph) for p in LV]);Ub=np.stack([onp(bg['u'],bg['lnps'],p) for p in LV]);Vb=np.stack([onp(bg['v'],bg['lnps'],p) for p in LV]);I=np.eye(NL,dtype=np.float32)
    ix=[int(np.flatnonzero(dec.LV==p)[0]) if p in dec.LV else -1 for p in LV];ez=ip([6,6,8,11,14,18,24,32.])*KZ;ew=ip([3,2.7,2.6,2.8,3.1,3.6,3.6,3.2])*KW;inn=np.full(NL,np.nan)
    if balloons and len(balloons)>=8:
        la,lo=[np.array([b[i] for b in balloons],float) for i in(1,2)];Q=np.array([b[4] for b in balloons],float)[:,:,ix];Q[:,:,[i for i,k in enumerate(ix) if k<0]]=np.nan;pb=at(ps,la,lo)
        for l in range(NL):
            under=(pb<LV[l]+8);z=Q[:,0,l]-at(Zb[l],la,lo);z[under]=np.nan;ok=np.isfinite(z)&(np.abs(z)<(8*SZ0[l]+90)*wide)
            if LV[l]>900:ok&=False # the surface reports cover this level
            if ok.sum()>=8:
                md=np.median(z[ok]);sp=1.48*np.median(np.abs(z[ok]-md));ok&=np.abs(z-md)<4.5*max(sp,12);inn[l]=np.sqrt(np.mean(z[ok]**2));o.add(la[ok],lo[ok],0,I[l],z[ok],ez[l])
            u,v=Q[:,3,l]-at(Ub[l],la,lo),Q[:,4,l]-at(Vb[l],la,lo);u[under]=np.nan;ok=np.isfinite(u)&np.isfinite(v)&(np.hypot(u,v)<48)
            if ok.sum()>=8:o.add(la[ok],lo[ok],1,I[l],u[ok],ew[l]);o.add(la[ok],lo[ok],2,I[l],v[ok],ew[l])
        msg.append('balloons %d, height misses 500: %.0f 300: %.0f m'%(len(la),inn[list(LV).index(500)],inn[list(LV).index(300)]))
    if tab is not None:
        la,lo=tab[:,0]/100.,tab[:,1]/100.;el=np.where(tab[:,5]>-9000,tab[:,5],9999).astype(float);sea=tab[:,6]==0;m=(tab[:,2]>-9000)&(sea|(el<800));P=tab[m,2]/10.;a_,o_=la[m],lo[m];late=1+(tab[m,7]/70.)**2;d=P-at(slp(bg),a_,o_);w=np.where(sea[m],.8,np.interp(el[m],[0,300,800],[1,1,.35]))/late;ok=da.buddies(a_,o_,d,w,4.5,((1000,.4),(550,.3),(300,.3)))
        y,x=[v/MF for v in da.ij(a_[ok],o_[ok])];k=(np.rint(y/1.5).astype(int))*1000+np.rint(x/1.5/np.maximum(1,1/np.maximum(np.cos(np.radians(a_[ok])),.1))*1.).astype(int);u,inv=np.unique(k,return_inverse=True);W=np.bincount(inv,w[ok]);av=lambda q:np.bincount(inv,w[ok]*q)/W;x3=base(a_[ok],o_[ok])[0].T;c=np.stack([av(x3[:,i]) for i in range(3)],1);c/=np.linalg.norm(c,axis=1)[:,None];la1,lo1=np.degrees(np.arcsin(c[:,2])),np.degrees(np.arctan2(c[:,1],c[:,0]));T0_=at(bg['T'][L-1],la1,lo1);d1=av(d[ok])*(R*T0_/(9.80665*1010.));inn[0]=np.sqrt(np.mean(d1**2));o.add(la1,lo1,0,I[0],d1,np.sqrt((7.*8.2/10)**2+(9.**2)/np.minimum(W,4)));msg.append('SLP %d of %d in %d boxes, miss %.1f mb'%(ok.sum(),len(P),len(u),np.sqrt(np.mean(d[ok]**2))))
    if winds is not None and len(winds): # measured winds: where the level lies between two of ours, a mix of both
        w=np.asarray(winds,float);la,lo,p,k=w[:,0],w[:,1],w[:,2],w[:,6].astype(int);low=np.isin(k,(3,6));pb=at(ps,la,lo);ok=low|(p<pb-12);w,la,lo,p,k,low,pb=[x[ok] for x in(w,la,lo,p,k,low,pb)];x=np.log(p)
        lx=np.log(SF)[:,None]+np.log(pb);i=np.clip((lx<x).sum(0),1,L-1);n_=np.arange(len(x));h=np.clip((x-lx[i-1,n_])/(lx[i,n_]-lx[i-1,n_]),0,1);v=lambda F:(lambda q:q[i-1,n_]*(1-h)+q[i,n_]*h)(np.stack([at(a,la,lo) for a in F]));mu,mv=v(bg['u']),v(bg['v'])
        if 'u10' in bg:mu,mv=np.where(low,at(bg['u10'],la,lo),mu),np.where(low,at(bg['v10'],la,lo),mv)
        du,dv=w[:,3]-mu,w[:,4]-mv;y=np.clip(x,LP[-1],LP[0]);i=np.clip(np.searchsorted(-LP,-y),1,NL-1);h=(y-LP[i-1])/(LP[i]-LP[i-1]);V=np.zeros((len(x),NL),np.float32);V[n_,i-1]=1-h;V[n_,i]=h;V[low]=I[0]*C10;e=w[:,5]*np.array([KO.get(a,1) for a in range(8)])[k]
        ok=np.hypot(du,dv)<np.where(k==4,10,GATE*np.sqrt(e**2+np.interp(p,[200,850],[7.,4.5])**2)*1.414)*wide # radar profiles: many are wrong, and there the map is already good
        tn=np.where(low,np.radians(TURN)*np.clip(la/15,-1,1),0)[ok];[o.add(la[ok],lo[ok],c,V[ok],d[ok],e[ok],2.5,tn) for c,d in((1,du),(2,dv))];s2=lambda m:np.sqrt((du[m]**2+dv[m]**2).mean()/2) if m.any() else 0
        import winds as wn;msg.append('winds %d of %d, miss '%(ok.sum(),len(ok))+' '.join('%s %.1f'%(a,s2(ok&(k==b))) for a,b in wn.KIND.items() if (k==b).any()))
    if sat: # satellite temperatures as the thickness of the layers they see
        ob=da.swath(t)
        ii_=lambda p:list(LV).index(p)
        for lev,(i,j) in((850,(ii_(1000),ii_(700))),(700,(ii_(850),ii_(500))),(500,(ii_(700),ii_(400)))):
            if('T',lev) not in ob:continue
            v,ok=ob[('T',lev)];ok=ok&(ps>LV[i]+10);d=np.where(ok,np.clip(v-onp(bg['T'],bg['lnps'],lev),-14,14),0);J,I_=np.meshgrid(np.arange(1,NLAT-1,3*MF),np.arange(1,NLON,3*MF),indexing='ij');n=cv2.blur(ok*1.,(3*MF,3*MF));s_=cv2.blur(d,(3*MF,3*MF))/np.maximum(n,.01);jj,ii=J.ravel(),I_.ravel();thin=(ii//MF%np.maximum(1,np.round(1/np.maximum(CO[jj,0],.05)/1.))<3);g=(n[jj,ii]>.5)&thin&(np.abs(s_[jj,ii])<12)
            if g.sum()<10:continue
            dz=s_[jj,ii][g]*R/9.80665*np.log(LV[i]/LV[j]);o.add(LA[jj,ii][g],LO[jj,ii][g],0,I[j]-I[i],dz,1.5*R/9.80665*np.log(LV[i]/LV[j]));msg.append('sat T%d %d'%(lev,g.sum()))
    if snd:
        import polar;msg.append('soundings '+polar.add(o,bg,__import__('oc'),at,LV,t,snd,bias if bias is not None else {},wide))
    if not o.r:return st,'nothing to use'
    o.done();sz=SZ0.copy()
    f=[np.sqrt(max(inn[l]**2-ez[l]**2,(.35*SZ0[l])**2))/SZ0[l] for l in range(1,NL) if np.isfinite(inn[l])];fs=np.sqrt(max(inn[0]**2-8**2,(.3*SZ0[0])**2))/SZ0[0] if np.isfinite(inn[0]) else 1.;fu=float(np.median(f)) if f else fs;r=np.interp(LP,[np.log(300),np.log(1000)],[fu,fs]);sz=SZ0*np.clip(r,.35,6);suf=float(np.clip(fu**.5,.7,1.6))
    C=f4(vc()*sz[:,None]*sz[None]);CF=f4(CU*suf*suf);f=lambda la,lo:np.ones(len(la));p=points(o,f);t1=time.process_time();w,hx,it=solve(o,p,C,CF);dZ,dUu,dVu=fields(o,p,w,C,CF,f);ub,vb=bwind(dZ);dU,dV=ub+dUu,vb+dVu;msg.append('%d rounds, %.0f cpu s'%(it,time.process_time()-t1))
    # to the model's levels: height change -> surface pressure and temperature, wind as it is
    lpk=np.log(SF)[:,None,None]+bg['lnps'][None]-np.log(100.);x=LP[::-1];Y=dZ[::-1]
    def onk(F):
        i=np.clip(np.searchsorted(x,lpk),1,NL-1);h=np.clip((lpk-x[i-1])/(x[i]-x[i-1]),0,1);return np.take_along_axis(F,i-1,0)*(1-h)+np.take_along_axis(F,i,0)*h
    top=np.clip((np.exp(lpk)-3)/9,0,1) # corrections reach up to 10 hPa and fade out above
    from scipy.interpolate import CubicSpline
    cs=CubicSpline(x,Y,axis=0,bc_type='natural');tl=(x[1:]+x[:-1])/2;dTm=-np.diff(Y,axis=0)/np.diff(x)[:,None,None]*9.80665/R;i=np.clip(np.searchsorted(tl,lpk),1,NL-2);h=np.clip((lpk-tl[i-1])/(tl[i]-tl[i-1]),0,1);dT=np.take_along_axis(dTm,i-1,0)*(1-h)+np.take_along_axis(dTm,i,0)*h
    lps=bg['lnps']-np.log(100.);i=np.clip(np.searchsorted(x,lps),1,NL-1);h=np.clip((lps-x[i-1])/(x[i]-x[i-1]),0,1.);zs_=np.take_along_axis(Y,i[None]-1,0)[0]*(1-h)+np.take_along_axis(Y,i[None],0)[0]*h
    st['lnps']=bg['lnps']+zs_*9.80665/(R*bg['T'][L-1]);st['T']=bg['T']+dT*top;st['u']=bg['u']+onk(dU[::-1])*top*np.where(lpk>np.log(930),.85,1);st['v']=bg['v']+onk(dV[::-1])*top*np.where(lpk>np.log(930),.85,1)
    if ENV('FLOOR',1):lo_=st['T']<181;st['T']=np.where(lo_,181-(181-st['T'])*.35,st['T']);lo_.any() and msg.append('coldest air held back at %d points'%lo_.sum()) # colder than this is hardly ever seen on Earth
    p_=np.exp(st['lnps'])/100;ex=(p_*CO).sum()/CO.sum()-da.MASS;st['lnps']=np.log((p_-np.clip(ex,-3,3))*100)
    if hum:
        try:import moist as mo;msg.append(mo.add(st,t,hum,__import__('oc'),at,da.gridfit))
        except Exception as e:msg.append('NOTE moisture satellites not used: '+repr(e)[:160])
    if moist:detail(st,balloons,tab,msg)
    msg.append('n %d, spread x%.2f x%.2f, air mass %+.2f'%(len(o.d),fs,fu,ex));return st,'; '.join(msg)
