"""What the weather satellites see of cloud goes straight to the radiation of OLF-Rapid (GOES-19 and GOES-18, NOAA's public files, about 25 MB a run): share of cloud, height of its top and how thick it is, for the hours before the start as seen,
for the hours after it half left where it is and half moved with the wind of the last world run at the height of the cloud (6 starts of 31 Dec and 1 Jan: as good as each alone or better). us.c (CLD=file) lets it count fully at the start and less and less
with the hours. How thick matters: with every cloud taken as thick, Indiana and Michigan by day got better and Pennsylvania with its thin cloud worse."""
import os,numpy as np,datetime as dt,urllib.request
from scipy.ndimage import map_coordinates,gaussian_filter,uniform_filter
H0=dt.datetime(1970,1,1);LA=np.arange(24.05,50,.1);LO=np.arange(-125.95,-66,.1);LEV=(850.,700.,500.,300.);T7=7.
def winds(E,H): # {hour: [u,v][4 heights, LA, LO] m/s} from the kept states of the world run
    import oc;ks=sorted(E);R={};lon=(LO%360)/360*oc.NLON;lat=np.interp(-LA,-np.asarray(oc.LAT),np.arange(oc.NLAT));yy,xx=np.meshgrid(lat,lon,indexing='ij')
    def one(h):
        if h in R:return R[h]
        S=E[h];ps=np.exp(map_coordinates(np.asarray(S['lnps'],np.float32),[yy,xx],order=1,mode='nearest'));ps=ps/100 if np.nanmedian(ps)>2000 else ps;a,b=int(yy.min())-1,int(yy.max())+3;c,d=int(xx.min())-1,int(xx.max())+3
        K_=[np.interp(p/ps,oc.SF,np.arange(oc.L)) for p in LEV];R[h]=np.stack([np.stack([map_coordinates(np.asarray(S[n][:,a:b,c:d],np.float32),[k,yy-a,xx-c],order=1,mode='nearest') for k in K_]) for n in 'uv']);return R[h]
    out={}
    for h in H:
        a=max([k for k in ks if k<=h] or [ks[0]]);b=min([k for k in ks if k>=h] or [ks[-1]]);out[h]=one(a) if a==b else one(a)+(one(b)-one(a))*(h-a)/(b-a)
    return out
def move(X,W,n): # X: share, top in mb (nan: none), thickness, heat share, seen at hour 0 -> {hour: the same}
    c,p=X[:2];lo,la=np.meshgrid(LO,LA);J,I=np.mgrid[0:len(LA),0:len(LO)].astype(np.float32);ok=np.isfinite(c);pf=np.where(ok&np.isfinite(p)&(c>.1),p,np.nan);k=np.isfinite(pf).astype(np.float32);fill=gaussian_filter(np.nan_to_num(pf)*k,6)/np.maximum(gaussian_filter(k,6),1e-3);pf=np.where(np.isfinite(pf),pf,np.where(fill>100,fill,700.));top=np.where(k>0,pf,np.nan);R={0:[c,top,X[2],X[3]]}
    lev=np.array(LEV[::-1]);h_=np.clip(gaussian_filter(pf,3),300,850);z=len(LEV)-1-np.interp(h_,lev,np.arange(len(LEV)))
    for h in range(1,n+1): # backward from every place, one hour at a time
        x,y=I.copy(),J.copy()
        for g in range(h,0,-1):
            w=.5*(W[g]+W[g-1]);zz=map_coordinates(z,[y,x],order=1,mode='nearest');u,v=[map_coordinates(w[q],[zz,y,x],order=1,mode='nearest') for q in(0,1)];x=x-u*3600/(111200*.1*np.cos(np.radians(la)));y=y-v*3600/(111200*.1)
        R[h]=[map_coordinates(a,[y,x],order=o,cval=np.nan) for a,o in((c,1),(top,0),(X[2],1),(X[3],1))]
    return R
def thick(sat,t,la,lo,cache): # optical depth -> mean over 6 miles of t/(t+7) (sunlight) and of 1-exp(-t/2) (heat rays), clear points count as nothing
    import netCDF4 as N,lowcloud as lc
    from vapor import scan
    t_,n=lc.newest(sat,'CODC',t);f=cache+'/'+n.split('/')[-1]
    if not os.path.exists(f):b=urllib.request.urlopen(lc.U%sat+n,timeout=90).read();open(f,'wb').write(b)
    d=N.Dataset(f);v=np.nan_to_num(np.ma.filled(d['COD'][:].astype(np.float32),0.));x,y=np.asarray(d['x'][:]),np.asarray(d['y'][:]);l0=float(d['goes_imager_projection'].longitude_of_projection_origin);d.close();sx,sy,za=scan(la,lo,l0);q=[(sy-y[0])/(y[1]-y[0]),(sx-x[0])/(x[1]-x[0])]
    return [map_coordinates(uniform_filter(a,5),q,order=1,cval=np.nan) for a in(v/(v+T7),1-np.exp(-v/2))]
def seen(t,cache): # both satellites on the grid of this file -> share, top, thickness, heat share
    import lowcloud as lc
    os.makedirs(cache,exist_ok=True);lo,la=np.meshgrid(LO,LA);X=np.full((4,)+la.shape,np.nan,np.float32)
    for sat,k in((19,lo>-105),(18,lo<=-105)):
        a,b,za,_=lc.seen(sat,t,la,lo,cache);e,f=thick(sat,t,la,lo,cache)
        for x,y in zip(X,(a,b,e,f)):x[k]=y[k]
    return list(X)
def sun(h):lo,la=np.meshgrid(LO,LA);t=H0+dt.timedelta(hours=float(h));d=-.409*np.cos(2*np.pi*(t.timetuple().tm_yday+10)/365.25);a=np.radians(la);return np.sin(a)*np.sin(d)+np.cos(a)*np.cos(d)*np.cos(np.radians((h%24)*15+lo-180))
def write(path,E,T,us,cache,log=print,back=2,ahead=9,stay=.5):
    keep=os.environ.get('SATDIR');S={}
    for h in range(-back,1):
        try:
            f='%s/x%d.npy'%(keep,T+h)
            if keep and os.path.exists(f):X=list(np.load(f).astype(np.float32))
            else:
                X=seen(H0+dt.timedelta(hours=int(T+h)),cache)
                if keep:np.save(f,np.stack(X).astype(np.float16))
            X[2]=np.where(sun(T+h)<.1,np.where(X[2]>.3,np.minimum(X[2]*1.6,.65),X[2]),X[2]);S[h]=X # at night thicknesses over 5 are not told apart: taken as about 12
        except Exception as e:log('sky of the satellites: hour %+d not there: %s'%(h,repr(e)[:90]))
    if not S or max(S)<-1:return False
    h0=max(S);W=winds(E,range(h0,ahead+1));W={h-h0:w for h,w in W.items()};R=move(S[h0],W,ahead-h0);Z=R[0];q=[(us.LA-LA[0])/.1,(us.LO-LO[0])/.1];HH=sorted(set(S)|{h+h0 for h in R});O=[[],[],[],[]]
    for h in HH:
        if h<=h0:X=S[h]
        else:
            Y=R[h-h0];two=lambda a,b:(lambda a_,b_:stay*b_+(1-stay)*a_)(np.where(np.isfinite(a),a,b),np.where(np.isfinite(b),b,a));X=[two(Y[0],Z[0]),np.where(np.isfinite(Y[1])&(np.nan_to_num(Y[0])>=np.nan_to_num(Z[0])),Y[1],np.where(np.isfinite(Z[1])&(np.nan_to_num(Z[0])>.1),Z[1],Y[1])),two(Y[2],Z[2]),two(Y[3],Z[3])]
        x=[map_coordinates(a,q,order=o,cval=np.nan) for a,o in zip(X,(1,0,1,1))];bad=~np.isfinite(x[0])|~np.isfinite(x[2])|~np.isfinite(x[3]);f=np.clip(x[2],0,.93);O[0].append(np.where(bad,-1,x[0]));O[1].append(np.nan_to_num(x[1]));O[2].append(np.nan_to_num(T7*f/(1-f)));O[3].append(np.clip(np.nan_to_num(x[3]),0,1))
    with open(path,'wb') as f:
        f.write(np.array([len(HH)]+HH,'<f4').tobytes());[f.write(np.stack(o).astype('<f4').tobytes()) for o in O]
    i=HH.index(h0);log('sky of the satellites for the radiation: hours %d to %d; at the start cloud at %.0f %% of the places, half of them thicker than %.1f, tops %.0f mb'%(HH[0],HH[-1],100*np.maximum(O[0][i],0).mean(),np.median(O[2][i][O[0][i]>.5]) if (O[0][i]>.5).any() else 0,np.median(O[1][i][O[1][i]>0]) if (O[1][i]>0).any() else 0));return True
