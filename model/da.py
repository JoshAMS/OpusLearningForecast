# Opus Core: the analysis. Observations pull the model's own state toward the real weather.
from oc import *
ELEV={} # filled by step.py: (lat, lon) -> field height in metres, only for QNH reports from higher fields
def at(a,la,lo):a=np.concatenate([a,a[:,:1]],1);return map_coordinates(a,[np.interp(-np.asarray(la,float),-LAT,np.arange(NLAT)),(np.asarray(lo,float)%360)/360*NLON],order=1,mode='nearest')
def fixqnh(st,P): # QNH at a high field -> station pressure -> sea-level pressure with the model's own column temperature
    zs=S['zs']/G;Tz=level(st['T'],.90)*(1/.90)**(R*.0065/G);o=[]
    for q in P:
        z=ELEV.get((q[0],q[1]))
        if z:ps=q[2]*(1-.0065*z/288.15)**5.2559;T=at(Tz,[q[0]],[q[1]])[0]+.0065*(at(zs,[q[0]],[q[1]])[0]-z);q=(q[0],q[1],ps*(1+.0065*z/T)**5.2559)+tuple(q[3:])
        o.append(q)
    return o
# mean surface pressure the whole air mass must have: 985.5 mb over the true ground (Trenberth and Smith 2005), moved to the model's smoother ground
def massref(): # 985.5 mb goes with a mean surface height of 237.2 m; this ground is a little lower, so it carries a little more air
    return 985.5+(237.2-(S['zs']/G*CO).sum()/CO.sum())*.035 # was .1, which gave 986.03 mb: 0.35 mb more air than there is, seen as too high pressure all over the globe (the weight of the air does not depend on how smooth the ground is drawn)
MASS=massref()
def weight(P,km=900):
    P=np.asarray(P,float);v=lambda la,lo:np.stack([np.cos(np.radians(la))*np.cos(np.radians(lo)),np.cos(np.radians(la))*np.sin(np.radians(lo)),np.sin(np.radians(la))],-1);D2=2*(1-v(LA,LO).reshape(-1,3)@v(P[:,0],P[:,1]).T)*6371**2;w=np.exp(-D2/km**2).sum(1).reshape(LA.shape);return w/(w+.25)
la5=89.75-np.arange(360)*.5;lo5=-179.75+np.arange(720)*.5;SAT={}# (kind, level, hours of 00Z on that date since 1970, 'D' or 'N') -> 360x720 field
def swath(t): # satellite readings taken within 1.5 hours of time t (hours since 1970), averaged onto the model grid
    out={}
    for (kind,p,day,dn),f in SAT.items():
        ut=((13.5 if dn=='D' else 1.5)-lo5/15)%24+day;m=np.abs(ut-t)<=1.5
        if not m.any():continue
        a=np.where(m[None],f,np.nan);w=np.isfinite(a).astype(np.float32);b=cv2.blur(np.nan_to_num(a),(3,3));c=cv2.blur(w,(3,3));A_=half(b);C_=half(c);ok=C_>.5;v,o=(np.where(ok,A_/np.maximum(C_,.01),0),ok)
        if (kind,p) in out:v0,o0=out[(kind,p)];v=np.where(o0,v0,v);o=o|o0
        out[(kind,p)]=(v,o)
    return out
def spread(d,ok,km,eps=.06):n=sm(np.where(ok,d,0),km);w=sm(ok*1.,km);return n/(w+eps)
def pointfield(P,d,passes=((1300,.6),(900,.25),(450,.2),(250,.15)),la=None,lo=None): # successive corrections from scattered reports, on this grid (worked out on every second point if it is fine) or at the points la, lo
    P=np.asarray(P)
    if la is None:la,lo=LA[::MF,::MF],LO[::MF,::MF]
    CO,LO_,LA_=np.cos(np.radians(la)),lo,la;x=np.stack([np.cos(np.radians(P[:,0]))*np.cos(np.radians(P[:,1])),np.cos(np.radians(P[:,0]))*np.sin(np.radians(P[:,1])),np.sin(np.radians(P[:,0]))],1);X=np.stack([CO*np.cos(np.radians(LO_)),CO*np.sin(np.radians(LO_)),np.sin(np.radians(LA_))],-1);inc=np.zeros_like(la);r=d.copy();w0=P[:,2]
    d2=2*(1-x@x.T)*6371**2;X=X.reshape(-1,3);inc=np.zeros(len(X));R_=[]
    for km,e in passes:w_=np.exp(-d2/km**2)*w0;R_.append(r);r=r-(w_@r)/(w_.sum(1)+e)
    for i in range(0,len(X),4096): # a part of the map at a time: the whole table of distances would need 2 GB
        D2=2*(1-X[i:i+4096]@x.T)*6371**2
        for (km,e),r in zip(passes,R_):W_=np.exp(-D2/km**2)*w0;inc[i:i+4096]+=(W_@r)/(W_.sum(1)+e)
    inc=inc.reshape(la.shape)
    return finer(inc) if MF>1 and inc.shape==(NLAT//MF,NLON//MF) else inc
def finer(F): # every MF-th point -> the whole grid
    b=np.concatenate([F,F[:,:1]],1);J,I=np.meshgrid(np.minimum(np.arange(NLAT)/MF,F.shape[0]-1),np.arange(NLON)/MF,indexing='ij');return map_coordinates(b,[J,I],order=3,mode='nearest')
CELL=(np.pi*A/1e3/NLAT)*(2*np.pi*A/1e3/NLON*CO) # km2
def ij(la,lo):return np.interp(-np.asarray(la,float),-LAT,np.arange(NLAT)),(np.asarray(lo,float)%360)/360*NLON
def gridfit(la,lo,d,w,passes): # the same successive corrections for thousands of reports: reports are gathered on the grid first, so crowded regions do not count more than others
    y,x=ij(la,lo);j=np.clip(np.rint(y).astype(int),0,NLAT-1);i=np.rint(x).astype(int)%NLON;k=j*NLON+i;kb=(j//MF)*NLON+i//MF;W0=np.bincount(kb,w,NLAT*NLON)[kb];c=np.minimum(W0,1.4)/np.maximum(W0,1e-9);inc=np.zeros(LA.shape);r=d.copy();n=np.bincount(k,w*c,NLAT*NLON).reshape(LA.shape);fit=lambda f:map_coordinates(np.concatenate([f,f[:,:1]],1),[y,x],order=1,mode='nearest')
    for km,e in passes:
        q=np.pi*km**2/CELL;S_=np.bincount(k,w*r*c,NLAT*NLON).reshape(LA.shape);inc+=sm(S_,km/2**.5)*q/(sm(n,km/2**.5)*q+e);r=d-fit(inc)
    return inc,fit
def buddies(la,lo,d,w,lim,passes): # drop reports that disagree with everything around them
    ok=(w>0)&(np.abs(d)<45)
    for m in(2.2,1.3,1.):
        f,fit=gridfit(la[ok],lo[ok],np.clip(d[ok],-25,25),w[ok],passes);v=fit(f) if 0 else map_coordinates(np.concatenate([f,f[:,:1]],1),ij(la,lo),order=1,mode='nearest');ok=(w>0)&(np.abs(d-v)<lim*m+.3*np.abs(v)*(m>1))
    return ok
def surface(st,tab,msg): # sea-level pressure, 2 m temperature and dew point from land stations, ships and buoys
    la,lo=tab[:,0]/100.,tab[:,1]/100.;el=np.where(tab[:,5]>-9000,tab[:,5],9999).astype(float);sea=tab[:,6]==0;late=np.exp(-(tab[:,7]/80.)**2)
    m=tab[:,2]>-9000;P=tab[m,2]/10.;a,o=la[m],lo[m];w=late[m]*np.where(sea[m],.8,np.interp(el[m],[0,300,600,900,1000],[1,1,.6,.25,0]));d=P-at(slp(st),a,o);ps=((1000,.4),(550,.3),(300,.3));ok=buddies(a,o,d,w,4.5,ps)
    f,fit=gridfit(a[ok],o[ok],d[ok],w[ok],((1300,.6),(800,.3),(450,.25),(260,.25),(170,.4)));msg.append('SLP n%d of %d, rms before %.1f after %.1f'%(ok.sum(),len(P),np.sqrt((d[ok]**2).mean()),np.sqrt(((d[ok]-fit(f))**2).mean())))
    wo=np.clip(sm(np.bincount((np.clip(np.rint(ij(a[ok],o[ok])[0]).astype(int),0,NLAT-1)*NLON+np.rint(ij(a[ok],o[ok])[1]).astype(int)%NLON),minlength=NLAT*NLON).reshape(LA.shape)>0,500)*12,0,1)
    st['lnps']=np.log(np.exp(st['lnps'])+f*np.exp(st['lnps'])/slp(st));ps_=np.exp(st['lnps'])/100;ex=((ps_*CO).sum()/CO.sum()-MASS);wu=1-.9*wo;st['lnps']=np.log((ps_-np.clip(ex*wu*CO.sum()/(wu*CO).sum(),-3,3))*100);msg.append('air mass off by %.2f mb'%ex)
    zs=S['zs']/G;t2=st['t2'] if 't2' in st else st['T'][L-1]+.6;m=(tab[:,3]>-9000)&(el<2500);T=tab[m,3]/10.+273.15;a,o=la[m],lo[m];h=np.where(sea[m],0,el[m]);d=T-(at(t2,a,o)+np.where(sea[m],0,(at(zs,a,o)-h)*.0062));w=late[m]*np.where(sea[m],.6,np.exp(-((at(zs,a,o)-h)/500.)**2));tp=((600,.5),(300,.35),(170,.4));ok=buddies(a,o,d,w,5.5,tp)
    f,fit=gridfit(a[ok],o[ok],np.clip(d[ok],-15,15),w[ok],tp);msg.append('T2m n%d rms %.1f>%.1f'%(ok.sum(),np.sqrt((d[ok]**2).mean()),np.sqrt(((d[ok]-fit(f))**2).mean())))
    for k,x in enumerate(ramp([.76,.835,.90,.9525,.9875],[0,.08,.3,.6,.85])):st['T'][k]+=f*x
    st['ts']=np.where(S['land']>.5,st['ts']+f*.9,st['ts'])
    m=(tab[:,4]>-9000)&(el<1200);a,o=la[m],lo[m];q=qsw(tab[m,4]/10.+273.15,at(np.exp(st['lnps']),a,o));d=q-at(st['q'][L-1],a,o);w=late[m];ok=np.abs(d)<.007
    f,fit=gridfit(a[ok],o[ok],d[ok],w[ok],((450,.5),(250,.4)));pp=SF[:,None,None]*np.exp(st['lnps'])
    for k,x in enumerate(ramp([.835,.90,.9525,.9875],[0,.3,.6,.8])):st['q'][k]=np.clip(st['q'][k]+f*x,1e-7,qsat(st['T'][k],pp[k]))
    msg.append('dew n%d'%ok.sum())
def analyse(st,t,slp_obs=None,t_obs=None,gain=.75,balloons=None,surf=None):
    st={k:v.copy() for k,v in st.items()};ph0=phi(st);lp0=st['lnps'].copy();T_bg=st['T'].copy();p=SF[:,None,None]*np.exp(st['lnps'])/100;msg=[]
    ob=swath(t);inc={};
    for lev in(500,700,850):
        if('T',lev) in ob:
            v,ok=ob[('T',lev)];ok=ok&(np.exp(st['lnps'])/100>lev+15);d=v-onp(st['T'],st['lnps'],lev);d=np.clip(d,-14,14);w1=spread(d,ok,650,.12)*.6 if os.environ.get('WIDE','1')=='1' else 0;inc[lev]=(w1+spread(d-w1,ok,260))*gain;msg.append('T%d n%d rms %.1f'%(lev,ok.sum(),np.sqrt((d[ok]**2).mean()) if ok.any() else 0))
    if inc:
        i5=inc.get(500,0);i7=inc.get(700,i5);i8=inc.get(850,i7)
        x=np.log(p);n5,n7,n8=np.log(500),np.log(700),np.log(850)
        dT=np.where(x>n8,i8*np.clip(1-.35*(x-n8)/np.log(1000/850),.5,1),np.where(x>n7,i7+(i8-i7)*(x-n7)/(n8-n7),np.where(x>n5,i5+(i7-i5)*(x-n5)/(n7-n5),i5*np.interp(np.exp(x),[60,110,170,230,300,500],[0,-.3,-.6,-.2,.65,1]))));st['T']+=dT
    for lev in(500,700,850):
        if('H',lev) in ob:
            v,ok=ob[('H',lev)];q=onp(st['q'],st['lnps'],lev);Tq=onp(st['T'],st['lnps'],lev);d=np.clip(v/100,.03,1)-q/qsat(Tq,lev*100.);r=spread(d,ok,200)*.7;wv=np.exp(-((np.log(p)-np.log(lev))/.2)**2);st['q']=np.clip(st['q']+wv*r*qsat(st['T'],p*100),1e-7,None);msg.append('RH%d'%lev)
    st['q']=np.minimum(st['q'],qsat(st['T'],p*100)*1.0)
    if balloons:
        lv=[925,850,700,500,400,300,250,200,150,100];FI=[]
        for lev in lv:
            m=onp(st['T'],st['lnps'],lev,lev>800);B=[(a,b,s[lev][1]) for a,b,s,_ in balloons if lev in s and s[lev][1] is not None]
            if len(B)<8:FI.append(None);continue
            B=np.array(B);d=B[:,2]-at(m,B[:,0],B[:,1]);d=np.clip(d,-18,18);PP=np.stack([B[:,0],B[:,1],np.ones(len(B))],1);ok=np.ones(len(B),bool)
            for _ in range(2):f=pointfield(PP[ok],d[ok]);ok=np.abs(d-at(f,B[:,0],B[:,1]))<6
            f=pointfield(PP[ok],d[ok],((800,.4),(400,.3),(250,.25)));FI.append(f);msg.append('balloon T%d n%d rms %.1f>%.1f'%(lev,ok.sum(),np.sqrt((d[ok]**2).mean()),np.sqrt(((d-at(f,B[:,0],B[:,1]))[ok]**2).mean())))
        have=[i for i,f in enumerate(FI) if f is not None];X=np.stack([FI[i] for i in have][::-1]);lq=np.log([lv[i] for i in have][::-1]);x=np.log(p);i=np.clip(np.searchsorted(lq,x),1,len(lq)-1);w=np.clip((x-lq[i-1])/(lq[i]-lq[i-1]),0,1);st['T']+=(np.take_along_axis(X,i-1,0)*(1-w)+np.take_along_axis(X,i,0)*w)*np.clip((np.exp(x)-30)/50,0,1)
        for lev in(850,700,500):
            m=onp(st['q'],st['lnps'],lev);Tq=onp(st['T'],st['lnps'],lev);B=[(a,b,qsw(np.array(s[lev][1]-s[lev][2]),lev*100.)/qsat(np.array(s[lev][1]),lev*100.)) for a,b,s,_ in balloons if lev in s and s[lev][1] is not None and s[lev][2] is not None]
            if len(B)<8:continue
            B=np.array(B,float);rm=m/qsat(Tq,lev*100.);d=np.clip(B[:,2],.03,1)-at(rm,B[:,0],B[:,1]);f=pointfield(np.stack([B[:,0],B[:,1],np.ones(len(B))],1),d,((500,.5),(300,.4)));wv=np.exp(-((np.log(p)-np.log(lev))/.2)**2);st['q']=np.clip(st['q']+wv*f*qsat(st['T'],p*100),1e-7,None)
        st['q']=np.minimum(st['q'],qsat(st['T'],p*100))
    if surf is not None:surface(st,surf,msg)
    if slp_obs is not None:
        slp_obs=fixqnh(st,slp_obs);P=np.array(slp_obs,float);m=slp(st);j=np.interp(-P[:,0],-LAT,np.arange(NLAT));mv=map_coordinates(np.concatenate([m,m[:,:1]],1),[j,(P[:,1]%360)/360*NLON],order=1);d=P[:,2]-mv;lim=45;ok=np.abs(d)<lim
        # buddy check: a report that disagrees strongly with its neighbours is dropped
        PP=np.stack([P[:,0],P[:,1],P[:,3]],1)
        for _ in range(2):
            f=pointfield(PP[ok],d[ok]);fv=map_coordinates(np.concatenate([f,f[:,:1]],1),[j,(P[:,1]%360)/360*NLON],order=1);ok=np.abs(d-fv)<7+.35*np.abs(fv)
        f=pointfield(PP[ok],d[ok]);wo=weight(PP[ok]);msg.append('SLP n%d of %d, rms before %.1f after %.1f'%(ok.sum(),len(P),np.sqrt((d[ok]**2).mean()),np.sqrt(((d-fv)[ok]**2).mean())));st['lnps']=np.log(np.exp(st['lnps'])+f*100*np.exp(st['lnps'])/100/slp(st))
        # the reports must not add or remove air for the whole globe: the balance is made up where there are none
        ps_=np.exp(st['lnps'])/100;ex=((ps_*CO).sum()/CO.sum()-MASS);wu=1-.9*wo;st['lnps']=np.log((ps_-np.clip(ex*wu*CO.sum()/(wu*CO).sum(),-3,3))*100);msg.append('air mass off by %.2f mb'%ex)
    if t_obs is not None:
        P=np.array(t_obs,float);j=np.interp(-P[:,0],-LAT,np.arange(NLAT));mm=st['t2'] if 't2' in st else st['T'][L-1]+.6;mv=map_coordinates(np.concatenate([mm,mm[:,:1]],1),[j,(P[:,1]%360)/360*NLON],order=1);d=np.clip(P[:,2]+273.15-mv,-15,15);f=pointfield(np.stack([P[:,0],P[:,1],np.ones(len(P))],1),d,((500,.4),(250,.3)));msg.append('T2m n%d rms %.1f'%(len(P),np.sqrt((d**2).mean())));
        for k in range(L-4,L):st['T'][k]+=f*[.1,.35,.65,.85][k-L+4]
        st['ts']=np.where(S['land']>.5,st['ts']+f*.9,st['ts'])
    # winds follow the change in height (balance), on model levels
    dph=phi(st)-ph0;dl=st['lnps']-lp0
    if slp_obs is not None and os.environ.get('CURV','0')=='1': # curved flow: air turning round a low is slower than the straight balance, round a high faster; only the change made here counts
        def tot(ph,T,l):
            s1=sm(l,120);w=[geo(sm(ph[k],120)) for k in range(L)];q=geo(s1);return np.stack([w[k][0]+R*sm(T[k],120)*q[0] for k in range(L)]),np.stack([w[k][1]+R*sm(T[k],120)*q[1] for k in range(L)])
        g1=tot(phi(st),st['T'],st['lnps']);g0=tot(ph0,T_bg,lp0);c1=curved(*g1);c0=curved(*g0);ex=[np.clip((c1[i]-g1[i])-(c0[i]-g0[i]),-12,12)*np.clip(CO/.2,0,1) for i in(0,1)];st['u']+=ex[0];st['v']+=ex[1];msg.append('curved-flow change rms %.1f m/s'%np.sqrt((ex[0]**2+ex[1]**2).mean()))
    for k in range(L):
        # change at constant pressure: height change on the level plus the shift of the level itself
        a,b=geo(sm(dph[k]+R*st['T'][k]*dl,120));fr=1-.35*np.clip((SF[k]-.85)/.13,0,1);c_=np.clip(CO/.2,0,1);st['u'][k]+=np.clip(a,-45,45)*fr*c_;st['v'][k]+=np.clip(b,-45,45)*fr*c_
    if balloons: # measured winds
        for comp,n in((3,'u'),(4,'v')):
            lv=[925,850,700,500,400,300,250,200,150,100];FI=[];hv=[]
            for lev in lv:
                m=onp(st[n],st['lnps'],lev);B=[(a,b,s[lev][comp]) for a,b,s,_ in balloons if lev in s and s[lev][comp] is not None]
                if len(B)<8:continue
                B=np.array(B);d=B[:,2]-at(m,B[:,0],B[:,1]);ok=np.abs(d)<35;f=pointfield(np.stack([B[:,0],B[:,1],np.ones(len(B))],1)[ok],d[ok],((500,.6),(300,.5)));FI.append(f);hv.append(lev)
                if lev in(850,300):msg.append('balloon %s%d rms %.1f>%.1f'%(n,lev,np.sqrt((d[ok]**2).mean()),np.sqrt(((d-at(f,B[:,0],B[:,1]))[ok]**2).mean())))
            p2=np.log(SF[:,None,None]*np.exp(st['lnps'])/100);X=np.stack(FI[::-1]);lq=np.log(hv[::-1]);i=np.clip(np.searchsorted(lq,p2),1,len(lq)-1);w=np.clip((p2-lq[i-1])/(lq[i]-lq[i-1]),0,1);st[n]=st[n]+(np.take_along_axis(X,i-1,0)*(1-w)+np.take_along_axis(X,i,0)*w)*np.where(p2>np.log(950),.6,1)
    return st,'; '.join(msg)
