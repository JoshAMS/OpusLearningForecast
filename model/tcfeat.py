import numpy as np
LA=np.linspace(90,-90,181)[:,None]*np.ones(360);LO=np.ones(181)[:,None]*np.arange(360.)
def win(la,lo,F,R=900): # a box of the 1-degree grid around the storm
    n=int(R/111.2)+1;m=int(min(R/(111.2*max(np.cos(np.radians(la)),.3)),60))+1;j=np.arange(max(int(round(90-la))-n,0),min(int(round(90-la))+n+1,181));i=(np.arange(-m,m+1)+int(round(lo)))%360;y=(LA[np.ix_(j,i)]-la)*111.2;x=((LO[np.ix_(j,i)]-lo+180)%360-180)*111.2*np.cos(np.radians(la));return np.hypot(x,y),x,y,F[:,j][:,:,i].astype(float)
def around(la,lo,F,LD): # F: u200 v200 u850 v850 rh700 rh500 sst t200; LD: signed distance to land in km on a half-degree grid (negative inland)
    r,x,y,W=win(la,lo,F);m=(r>200)&(r<800);a=lambda k,q=m:np.nanmean(W[k][q]);du,dv=a(0)-a(2),a(1)-a(3);c=(r<200);n=(r<300)
    d=lambda q,p:LD[int(np.clip(round((90-q)*2),0,360)),int(round((p%360)*2))%720]
    er=np.where(r>0,1/np.maximum(r,1),0);e=(r>300)&(r<900);div=np.nanmean((W[0]*x*er+W[1]*y*er)[e]) # outflow aloft
    sea=[(np.nanmax(np.where(c,W[6],-9e9)))];return dict(sh=float(np.hypot(du,dv)),sd=float(np.hypot(a(0,n)-a(2,n),a(1,n)-a(3,n))),rh=float(a(4)*.5+a(5)*.5),rhc=float(np.nanmean(W[5][n])),sst=float(sea[0]-273.15),t2=float(a(7)-273.15),div=float(div),d=float(d(la,lo)))
mpi=lambda sst:np.clip(28.2+55.8*np.exp(.1813*(np.minimum(sst,31)-30)),20,95)
N_=['v','pot','rat','trend','trend_pot','shear','shear_v','shear_core','rh','rhc','sst','t200','div','lat','spd','shear_pot','rh_pot','pot2','v2']
def row(v,dv,e0,e1,la,spd): # what is known at the start of a 12-hour step, surroundings averaged over it
    m=lambda k:(e0[k]+e1[k])/2;sst=m('sst');P=mpi(sst);pot=P-v;sh=m('sh');rh=m('rh')
    return [v/30,pot/30,v/P,dv/10,dv*np.clip(pot,-20,60)/300,sh/10,sh*v/300,m('sd')/10,(rh-60)/15,(m('rhc')-60)/20,(sst-27)/2,(m('t2')+53)/2,m('div')/5,(abs(la)-20)/10,spd/8,sh*pot/300,(rh-60)*pot/450,pot*pot/900,v*v/900]
