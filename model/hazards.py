"""Thunderstorm danger and fog from the fine US model. haz(f): f as us.run gives it -> S [time,row,column] 0 none, 1 thunder, 2 strong storms possible, 3 severe storms possible; F 0..1 how likely fog is. Every 3 hours, on every second cell.
Simple rules from storm science: warm moist air that rises on its own (CAPE), a lid that holds it down (CIN), wind that changes with height (shear, helicity), and rain in the model to show that storms do form."""
import numpy as np
def haz(f,A,B,first=0): # first: the hour of the first columns
    HH=[int(h) for h in f['hours']] if 'hours' in f else list(range(len(f['rain'])));at_=lambda h:min(int(np.searchsorted(HH,max(h,0))),len(HH)-1) # days 3 to 5 have a map every 3 hours only
    c=f['columns'];L=(c.shape[1]-5)//4;Rd,cp,Lv,g=287.04,1004.6,2.5e6,9.80665;S=[];F=[];CP=[]
    es=lambda T:611.2*np.exp(17.67*(T-273.15)/(T-29.65));qs=lambda T,p:.622*es(T)/np.maximum(p-.378*es(T),1.)
    for n,a in enumerate(c):
        ps=a[0];pe=A[:,None,None]+B[:,None,None]*ps;p=.5*(pe[1:]+pe[:-1]);T,u,v,q=a[5:5+L],a[5+L:5+2*L],a[5+2*L:5+3*L],a[5+3*L:];Tv=T*(1+.608*q);dz=Rd*Tv/g*np.log(pe[1:]/pe[:-1]);z=np.cumsum(dz[::-1],0)[::-1]-dz/2
        # the parcel: mean of the lowest 100 mb, or the most unstable layer of the lowest 300 mb if that is warmer (storms above a cold surface)
        te=T*(1e5/p)**.2857*np.exp(Lv*q/(cp*T));low=(ps-p)<1e4;w=low*(pe[1:]-pe[:-1]);W=w.sum(0);th=(T*(1e5/p)**.2857*w).sum(0)/W;qp=(q*w).sum(0)/W;m=np.where((ps-p)<3e4,te,0);k=m.argmax(0);J,I=np.indices(ps.shape);best=[]
        for t0,q0,p0 in((th*(ps/1e5)**.2857,qp,ps),(T[k,J,I],q[k,J,I],p[k,J,I])):
            t=t0.copy();cape=np.zeros_like(ps);cin=np.zeros_like(ps);neg=np.zeros_like(ps);pp=p0.copy();sat=np.zeros(ps.shape,bool)
            for l in range(L-1,2,-1):
                go=p[l]<pp-1;lp=np.where(go,np.log(np.minimum(p[l]/pp,1)),0)
                for _ in range(2):
                    dry=t*np.exp(.2857*lp/2);pm=pp*np.exp(lp/2);qq=qs(t,pp);sat=sat|(q0>qs(dry,pm));wet=t+(Rd*t/cp+Lv*qq/cp)/(1+Lv*Lv*qq/(cp*461.5*t*t))*lp/2;t=np.where(sat,wet,dry);pp=np.where(go,pm,pp)
                qv=np.where(sat,qs(t,pp),q0);b=g*(t*(1+.608*qv)/Tv[l]-1)*dz[l]*go;neg+=np.where(b<0,-b,0);new=(b>0)&sat;cin=np.where(new&(cape==0),neg,cin);cape+=np.where(new&(p[l]>1.5e4),b,0)
            best.append((cape,cin))
        cape,cin=best[0];mu,mc=best[1];up=mu>1.3*cape;cape=np.where(up,mu,cape);cin=np.where(up,mc,cin)
        at=lambda x,h:np.take_along_axis(x,np.abs(z-h).argmin(0)[None],0)[0];u6,v6,u0,v0=at(u,6000),at(v,6000),u[-1],v[-1];sh=np.hypot(u6-u0,v6-v0);lo=z<6000;mw=lambda x:(x*lo*dz).sum(0)/(lo*dz).sum(0);um,vm=mw(u),mw(v);s=np.maximum(sh,1);cx,cy=um+7.5*(v6-v0)/s,vm-7.5*(u6-u0)/s;y=z<3000;srh=np.where(y[1:]&y[:-1],(u[:-1]-cx)*(v[1:]-cy)-(u[1:]-cx)*(v[:-1]-cy),0).sum(0)
        r=f['rain'];h_=3*n+first;h=at_(h_);r3=(r[at_(h_+3)]-r[at_(h_-3)])[::2,::2][:ps.shape[0],:ps.shape[1]];tm=T[np.abs(p-5e4).argmin(0),J,I]
        wetc=(r3>1)&(cin<120);t1=wetc&(cape>150)&(tm<264);t2=wetc&(((cape>600)&(sh>15))|((cape>250)&(sh>24)&(srh>150))|(cape>2200));t3=wetc&(((cape>1200)&(sh>20))|((cape>700)&(sh>23)&(srh>200)));S.append(np.maximum(np.maximum(t1*1.,t2*2.),t3*3.))
        k1=f['RH2'][h][::2,::2][:ps.shape[0],:ps.shape[1]];w10=np.hypot(f['U10'][h],f['V10'][h])[::2,::2][:ps.shape[0],:ps.shape[1]];rr=((r[h]-r[max(h-1,0)])/max(HH[h]-HH[max(h-1,0)],1))[::2,::2][:ps.shape[0],:ps.shape[1]] if h else r3*0
        F.append(np.clip((k1-93)/6,0,1)*np.clip((5-w10)/3,0,1)*np.clip(1.4-rr*2,0,1));CP.append(cape)
    return np.array(S),np.array(F),np.array(CP)
