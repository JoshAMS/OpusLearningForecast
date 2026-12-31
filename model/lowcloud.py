"""Low cloud and fog for the start of OLF-Rapid, from the weather satellites GOES-19 and GOES-18 (NOAA's public files, every 5 minutes): where they see cloud (cloud mask, 1.2 miles) and how high its top is (cloud top pressure, 6 miles).
 correct(file,...) changes the kept state that Rapid goes on from. Where the satellite sees low cloud and the model has none, the layer under the lid of warm air is filled with cloud, down to the ground where the air there is wet (fog).
 Where it sees clear sky, the model's low cloud goes. Under higher cloud nothing is known and nothing is changed. NOAA's hourly models start in the same way (Benjamin et al. 2016, 2021)."""
import numpy as np,os,re,urllib.request,datetime as dt
from scipy.ndimage import map_coordinates,uniform_filter,gaussian_filter
from vapor import scan
U='https://noaa-goes%d.s3.amazonaws.com/';H0=dt.datetime(1970,1,1)
def newest(sat,what,t,tol=22):
    k=[]
    for h in(t,t-dt.timedelta(hours=1)):
        b=urllib.request.urlopen(U%sat+'?list-type=2&prefix=ABI-L2-%s/%d/%03d/%02d/'%(what,h.year,h.timetuple().tm_yday,h.hour),timeout=40).read().decode();k+=re.findall(r'<Key>([^<]+_s(\d{13})\d_e[^<]+)</Key>',b)
        g=[(dt.datetime.strptime(s,'%Y%j%H%M%S'),n) for n,s in k];g=[x for x in g if 0<=(t-x[0]).total_seconds()<=tol*60]
        if g:return max(g)
    raise LookupError('no %s of GOES-%d'%(what,sat))
def seen(sat,t,la,lo,cache): # -> share of cloudy points within 6 miles, pressure of the cloud top (mb, nan: none), zenith angle
    import netCDF4 as N
    os.makedirs(cache,exist_ok=True);R=[]
    for what,var in(('ACMC','BCM'),('CTPC','PRES')):
        t_,n=newest(sat,what,t);f=cache+'/'+n.split('/')[-1]
        if not os.path.exists(f):b=urllib.request.urlopen(U%sat+n,timeout=90).read();open(f,'wb').write(b)
        d=N.Dataset(f);v=np.ma.filled(d[var][:].astype(np.float32),np.nan);x,y=np.asarray(d['x'][:]),np.asarray(d['y'][:]);l0=float(d['goes_imager_projection'].longitude_of_projection_origin);d.close()
        sx,sy,za=scan(la,lo,l0);q=[(sy-y[0])/(y[1]-y[0]),(sx-x[0])/(x[1]-x[0])]
        if what=='ACMC':
            bad=~np.isfinite(v);w=uniform_filter(1.-bad,5);m=uniform_filter(np.where(bad,0,v),5);W=map_coordinates(w,q,order=1,cval=0);R.append(np.where(W>.9,map_coordinates(m,q,order=1,cval=0)/np.maximum(W,.1),np.nan))
        else:R.append(map_coordinates(v,q,order=0,cval=np.nan))
    return R[0],R[1],za,t_
LIVE=True # since 30 Dec 2026: upper Midwest and Minnesota 12-20 % smaller temperature misses at 5-9 hours, five other places the same as before
P_=dict(top=2200.,thick=300.,qc=1.5e-4,wet=.93,cool=float(os.environ.get('LCCOOL','.7'))) # cool: share of the step to saturation that is made by cooling, the rest by more vapour
def correct(path,us,t,cache,log=print):
    NY,NX,L=us.NY,us.NX,us.L;a=np.fromfile(path,'<f4').reshape(-1,NY,NX);n0=7;M=lambda v:a[n0+v*L:n0+(v+1)*L];A,B=us.AH,us.BH_;ps=a[1];K=L-18 # only the lowest 18 layers
    ph=A[:,None,None]+B[:,None,None]*ps;p=.5*(ph[1:]+ph[:-1]);T=M(2)*(p/1e5)**.2857;qv,qc=M(3),M(4);es=611.2*np.exp(17.67*(T-273.15)/(T-29.65));qs=.622*es/np.maximum(p-.378*es,1);RH=qv/qs
    dz=287.04*T*(1+.608*qv)/9.80665*np.log(np.maximum(ph[1:],1)/np.maximum(ph[:-1],1));zb=np.concatenate([np.cumsum(dz[::-1],0)[::-1][1:],np.zeros((1,NY,NX))]);z=zb+dz/2
    cf=np.full((NY,NX),np.nan);pt=cf.copy();za=np.full((NY,NX),90.);tt=None;east=us.LO>-105
    for sat,k in((19,east),(18,~east)):
        if k.sum()<500:continue
        try:c,q,s,tt=seen(sat,t,us.LA,us.LO,cache)
        except Exception as e:log('low cloud: GOES-%d not used: %s'%(sat,repr(e)[:120]));continue
        cf[k]=c[k];pt[k]=q[k];za[k]=s[k]
    if tt is None:return False
    ok=np.isfinite(cf)&(za<72);psm=ps/100;low=ok&(cf>.75)&np.isfinite(pt)&(pt>np.interp(0,[0],[0])+psm*np.exp(-P_['top']*1.25/8000));clear=ok&(cf<.1)
    # which layer is the top: near the satellite's pressure, under the strongest lid, in moist air
    th=M(2)*(1+.608*qv);lid=np.zeros((L,NY,NX));lid[1:]=np.clip(th[:-1]-th[1:],0,6);J=np.full((L,NY,NX),1e9)
    for k in range(K,L):J[k]=((p[k]/100-pt)/60)**2+(4*(1-np.minimum(RH[k],1)))**2-.7*lid[k]+np.where((z[k]>P_['top'])|(z[k]<60),99,0)
    J=np.where(np.isfinite(J),J,1e9);kt=J.argmin(0);ztop=np.take_along_axis(zb+dz,kt[None],0)[0];have=(qc[K:]>5e-5)&(z[K:]<P_['top']+600);has=have.any(0)
    fog=RH[-1]>P_['wet'];base=np.where(fog,-1,np.maximum(ztop-P_['thick'],0));n1=n2=0;add=low&~has;gone=clear&has
    for k in range(K,L):
        w=add&(k>=kt)&(zb[k]+dz[k]*.5>=base);g=np.maximum(qs[k]-qv[k],0);q2=qv[k]+(1-P_['cool'])*g;sl=qs[k]*17.67*243.5/np.maximum(T[k]-29.65,1)**2;dT=np.minimum(P_['cool']*g/sl,3.) # at most 3 degrees, what is then missing comes as vapour
        q2=np.maximum(q2,qs[k]-sl*dT);M(2)[k][w]-=(dT*(p[k]/1e5)**-.2857)[w];qv[k][w]=np.maximum(q2,0)[w];qc[k][w]=np.maximum(qc[k][w],P_['qc'])
        w=gone&(z[k]<P_['top']+600)&(z[k]>40);qc[k][w]=0;qv[k][w]=np.minimum(qv[k][w],.92*qs[k][w])
    a.astype('<f4').tofile(path);s=lambda x:'%.0f %%'%(100*x.mean())
    log('low cloud seen by satellite at %s: low cloud at %s of the places, clear at %s; the model had it at %s of the low ones and at %s of the clear ones; put in at %s, taken away at %s; tops %.0f m'%(tt.strftime('%H:%M'),s(low),s(clear),s(has[low]) if low.any() else '-',s(has[clear]) if clear.any() else '-',s(add),s(gone),np.median(ztop[add]) if add.any() else 0));return True
