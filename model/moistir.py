"""How bright the infrared water vapour channels look over a column of air (from moist.py, for vapor.py)."""
import numpy as np
IR={'ahi':((40.,.515,1.458),(7.47,.54,1.303),(3.85,.428,1.965)),'abi':((32.9,.495,1.355),(7.0,.508,1.226),(2.78,.403,1.639))} # infrared vapour channels: transmission exp(-(k u)^a), u the path of vapour weighted with pressure^b. Fitted once to one hour of NOAA's analysis
def gradir(P,T,q,sec,c,co):
    k,a,b=co;dp=P[1:]-P[:-1];qm=(q[1:]+q[:-1])/2;pm=(P[1:]+P[:-1])/2;u=qm*dp*100/9.80665*(pm/1000)**b*sec;U=np.concatenate([np.zeros((1,)+P.shape[1:]),np.cumsum(u,0)]);z=(k*U)**a;x=np.exp(-z);nu=(1615.,1439.,1363.)[c]*1.4388;B=lambda t:1/(np.exp(nu/t)-1);Tm=(T[1:]+T[:-1])/2;Bm=B(Tm);Bs=B(T[-1]);r=(Bm*(x[:-1]-x[1:])).sum(0)+x[-1]*Bs;tb=nu/np.log(1+1/r)
    dx=-a*z[1:]/np.maximum(U[1:],1e-9)*x[1:];step=np.concatenate([Bm[1:],Bs[None]])-Bm;S=np.cumsum((step*dx)[::-1],0)[::-1];dB=B(tb)*(1+B(tb))*nu/tb**2;return tb,x[-1],u*S/dB # a change of layer l moves every x below it
