"""Dry slots and moist tongues aloft for OLF-Rapid, from the weather satellites GOES-19 and GOES-18 (NOAA's public files, every 5 minutes, about 2 miles):
 three water vapour channels (6.2, 6.9, 7.3 um: how moist the air is from about 200 down to 700 mb) and the infrared window (10.3 um: how high the cloud tops are).
 correct(file,...) changes the kept state that Rapid goes on from: the moisture above the clouds, and cloud that the model has above the highest cloud the satellite sees."""
import numpy as np,os,re,urllib.request,datetime as dt,moistir as mi
from scipy.ndimage import map_coordinates,gaussian_filter,uniform_filter
U='https://noaa-goes%d.s3.amazonaws.com/';H0=dt.datetime(1970,1,1)
BIAS=(0.,0.,0.);ERR=(1.5,1.5,1.8)
def find(sat,ch,t,tol=11): # newest file whose picture was begun not later than t
    k=[]
    for h in(t,t-dt.timedelta(hours=1)):
        b=urllib.request.urlopen(U%sat+'?list-type=2&prefix=ABI-L2-CMIPC/%d/%03d/%02d/OR_ABI-L2-CMIPC-M6C%02d'%(h.year,h.timetuple().tm_yday,h.hour,ch),timeout=40).read().decode();k+=re.findall(r'<Key>([^<]+_s(\d{13})\d_e[^<]+)</Key>',b)
        g=[(dt.datetime.strptime(s,'%Y%j%H%M%S'),n) for n,s in k];g=[x for x in g if 0<=(t-x[0]).total_seconds()<=tol*60]
        if g:return max(g)
    raise LookupError('no GOES-%d picture'%sat)
def scan(la,lo,lon0,h=42164160.,a=6378137.,b=6356752.31414): # place -> angles of the satellite's camera, and the zenith angle
    la,lo=np.radians(la),np.radians(lo);l0=np.radians(lon0);e2=1-(b/a)**2;pc=np.arctan((b/a)**2*np.tan(la));rc=b/np.sqrt(1-e2*np.cos(pc)**2);sx=h-rc*np.cos(pc)*np.cos(lo-l0);sy=-rc*np.cos(pc)*np.sin(lo-l0);sz=rc*np.sin(pc);r=np.sqrt(sx**2+sy**2+sz**2)
    c=np.cos(la)*np.cos(lo-l0);ga=np.arccos(np.clip(c,-1,1));return np.arcsin(-sy/r),np.arctan(sz/sx),np.degrees(np.arctan2(np.sin(ga),np.cos(ga)-a/h))
def picture(sat,t,la,lo,cache): # brightness temperatures of channels 8, 9, 10, 13 as means over about 6 miles, the spread of the window, the zenith angle
    import netCDF4 as N
    os.makedirs(cache,exist_ok=True);O=[];sd=None
    for ch in(8,9,10,13):
        t_,n=find(sat,ch,t);f=cache+'/'+n.split('/')[-1]
        if not os.path.exists(f):b=urllib.request.urlopen(U%sat+n,timeout=60).read();open(f,'wb').write(b)
        d=N.Dataset(f);v=np.ma.filled(d['CMI'][:].astype(np.float32),np.nan);x,y=np.asarray(d['x'][:]),np.asarray(d['y'][:]);l0=float(d['goes_imager_projection'].longitude_of_projection_origin);d.close()
        sx,sy,za=scan(la,lo,l0);q=[(sy-y[0])/(y[1]-y[0]),(sx-x[0])/(x[1]-x[0])];bad=~np.isfinite(v);v=np.where(bad,0,v);w=uniform_filter(1.-bad,5);m=uniform_filter(v,5);s=lambda a:map_coordinates(a,q,order=1,cval=0);W=s(w);O.append(np.where(W>.95,s(m)/np.maximum(W,.1),np.nan))
        if ch==13:m2=uniform_filter(v.astype(np.float64)**2,9);m1=uniform_filter(v.astype(np.float64),9);sd=s(np.sqrt(np.maximum(m2-m1**2,0)))
    return np.stack(O),sd,za,t_
def correct(path,us,t,cache,log=print,share=1.,step=3,test=False):
    NY,NX,L=us.NY,us.NX,us.L;a=np.fromfile(path,'<f4').reshape(-1,NY,NX);n0=7;S=a[1:7];M=lambda v:a[n0+v*L:n0+(v+1)*L];A,B=us.AH,us.BH_;ps=S[0];p=.5*(A[1:]+A[:-1])[:,None,None]+.5*(B[1:]+B[:-1])[:,None,None]*ps;j,i=np.arange(step//2,NY,step),np.arange(step//2,NX,step);c=lambda x:x[...,j[:,None],i[None]]
    la,lo=c(us.LA),c(us.LO);P=c(p)/100;T=c(M(2))*(P/1000)**.2857;q=np.maximum(c(M(3)),1e-7);east=lo>-105;R=np.full((4,)+la.shape,np.nan);sd=np.full(la.shape,99.);za=np.full(la.shape,90.);tt=None
    for sat,k in((19,east),(18,~east)):
        if k.sum()<200:continue
        try:r,s,z,tt=picture(sat,t,la,lo,cache)
        except Exception as e:log('GOES-%d not used: %s'%(sat,repr(e)[:120]));continue
        R[:,k]=r[:,k];sd[k]=s[k];za[k]=z[k]
    if tt is None:return False
    w=R[3];low=T[-1];pt=np.where(w>low-9,P[-1],np.nan) # the window sees the ground: no cloud
    kc=np.full(la.shape,L-1);cl=np.isfinite(w)&(w<=low-9);up=np.zeros(la.shape,bool)
    for k in range(L-1,-1,-1):x=cl&~up&(T[k]<=w);kc[x]=k;up|=x
    pc=np.take_along_axis(P,kc[None],0)[0] # height of the highest cloud, as if it were thick
    ok=np.isfinite(R).all(0)&(za<68)&(sd<4)&(~cl|up)&(pc>420);Tc=np.where(np.arange(L)[:,None,None]>kc[None],w[None],T) if True else T;Tc=np.where(cl[None],Tc,T)
    g=np.where(ok);P_,T_,q_=[x[:,g[0],g[1]] for x in(P,Tc,q)];sec=1/np.cos(np.radians(za[g]));H=[];d=[];msg=[]
    if len(g[0])<100:log('satellite vapour: hardly any clear view');return False
    for k in range(3):
        v,tr,J=mi.gradir(P_,T_,q_,sec,k,mi.IR['abi'][k]);x=R[k][g]-v-BIAS[k];u=(tr<.25)&(np.abs(x)<14);H.append(np.where(u,J,0)/ERR[k]);d.append(np.where(u,np.clip(x,-9,9),0)/ERR[k]);msg.append('%.1f um off %.2f K (%+.2f)'%((6.2,6.9,7.3)[k],np.sqrt(np.mean(x[u]**2)),np.mean(x[u])))
    if test:return dict(ok=ok,cl=cl,pc=pc,d=msg,n=len(g[0]))
    pm=(P_[1:]+P_[:-1])/2;X=np.log(pm);sg=np.interp(pm,[100,200,300,700,850,1000],[.25,.45,.55,.5,.25,.1]);H=np.stack(H,0).transpose(2,0,1);d=np.stack(d,1) # place, channel, layer
    C=np.exp(-(X[:,None]-X[None])**2/2/.25**2)*sg[:,None]*sg[None];K=np.einsum('lmn,nkm->nlk',C,H);G=np.einsum('nkl,nlj->nkj',H,K)+np.eye(3)*1.+.3;z=np.einsum('nlk,nk->nl',K,np.linalg.solve(G,d[:,:,None])[:,:,0]);z=np.clip(z,-1.2,1.)
    F=np.zeros((L,)+la.shape);F[:-1,g[0],g[1]]+=z.T*.5;F[1:,g[0],g[1]]+=z.T*.5;F[0]*=2;F[-1]*=2;under=np.arange(L)[:,None,None]>=kc[None]-1;F=np.where(cl[None]&under,0,F);W=gaussian_filter(ok*1.,1.2);D=np.stack([gaussian_filter(f*ok,1.2)/(W+.12) for f in F])
    J,I=np.mgrid[:NY,:NX];y,x=(J-step//2)/step,(I-step//2)/step;o=lambda f:map_coordinates(f,[y,x],order=1,mode='nearest');Tf=M(2)*(p/1e5)**.2857;es=611.2*np.exp(np.where(Tf>258,17.67*(Tf-273.15)/(Tf-29.65),22.46*(Tf-273.15)/(Tf-.55)));qs=.622*es/np.maximum(p-.378*es,1);Q=M(3)
    clr=o(ok*1.)>.9;top=o(np.where(ok,pc,1000.));n=0
    for k in range(L):
        f=np.clip(o(D[k])*share,-.9,.9);new=np.minimum(Q[k]*np.exp(f),np.maximum(Q[k],qs[k]));h=clr&(p[k]/100<top-70)&(p[k]<8e4) # nothing up there: the model's cloud goes
        n+=int((h&(M(4)[k]+M(6)[k]>1e-5)).sum());M(4)[k][h]*=.25;M(6)[k][h]*=.25;Q[k]=np.where(h,np.minimum(new,.97*qs[k]),new)
    a.astype('<f4').tofile(path);log('satellite vapour of %s: %d places seen (%d %% above cloud), %s; cloud too high taken away at %.1f %% of the places; moisture aloft changed by %.0f %% (typical)'%(tt.strftime('%H:%M'),len(g[0]),100*cl[ok].mean(),', '.join(msg),100*n/L/max(clr.sum(),1),100*np.sqrt(np.mean(np.clip(D[8:16],-1,1)**2))));return True
