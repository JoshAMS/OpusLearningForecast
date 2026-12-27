"""Ocean currents at the surface: NOAA's daily map of the ocean as it is (RTOFS, the state of last midnight, built from satellites, floats and buoys). Read once a day.
fetch(cache,out) writes out/cur_<rows>.bin for each grid of the world model; onto(LA,LO,out) gives them at any points (east, north; m/s)"""
import numpy as np,os,urllib.request,datetime as dt
B='https://nomads.ncep.noaa.gov/pub/data/nccf/com/rtofs/prod/rtofs.%s/rtofs_glo_2ds_n024_prog.nc'
def quarter(fn): # -> [2,720,1440] means over quarter-degree boxes, nan on land; first row at the north
    import netCDF4
    with netCDF4.Dataset(fn) as h:
        h.set_auto_maskandscale(False)
        la,lo=h['Latitude'][:],h['Longitude'][:];j=np.clip(((90-la)*4).astype(int),0,719);i=((lo%360)*4).astype(int)%1440;o=[]
        for n in('u_velocity','v_velocity'):v=h[n][0,0];k=(np.abs(v)<8)&(np.abs(la)<90);x=j[k]*1440+i[k];c=np.bincount(x,minlength=720*1440);o.append(np.where(c>0,np.bincount(x,v[k],minlength=720*1440)/np.maximum(c,1),np.nan).reshape(720,1440))
    return np.stack(o).astype(np.float32)
def fetch(cache,out,rows=(128,384,768),log=print,now=None):
    import oc;os.makedirs(cache,exist_ok=True);now=now or dt.datetime.now(dt.timezone.utc);q=None
    for b in range(4):
        d=(now-dt.timedelta(days=b)).strftime('%Y%m%d');f='%s/cur_%s.npy'%(cache,d)
        try:
            if not os.path.exists(f):
                t=f+'.nc'
                with urllib.request.urlopen(B%d,timeout=120) as r,open(t,'wb') as w:
                    while 1:
                        x=r.read(1<<22)
                        if not x:break
                        w.write(x)
                a=quarter(t);os.remove(t);assert .55<np.isfinite(a[0]).mean()<.75 and .5<np.nanmax(np.abs(a))<6 and .03<np.sqrt(np.nanmean(a**2))<.5;np.save(f,a)
            q=np.load(f);break
        except Exception as e:log('currents of',d,'not read:',repr(e)[:100])
    if q is None:return None
    w=np.isfinite(q[0]);z=np.nan_to_num(q)
    for n in rows:
        la=oc.gauss(n);km=max(12.,20015/n*.35);s=lambda a:oc.reg(oc.sm(a.astype(float),km,89.875-np.arange(720)/4),89.875-np.arange(720)/4,(np.arange(1440)+.5)/4) if n==oc.NLAT else None
        if n==oc.NLAT:r=np.stack([s(a) for a in z])
        else:
            from scipy.ndimage import map_coordinates,gaussian_filter
            g=20015/n/2/27.8;J,I=np.meshgrid((89.875-la)*4,np.arange(2*n)/(2*n)*1440-.5,indexing='ij');r=np.stack([map_coordinates(gaussian_filter(a,max(g*.7,.3),mode=('nearest','wrap')),[J,I],order=1,mode='grid-wrap') for a in z])
        r.astype('<f4').tofile('%s/cur_%d.bin'%(out,n))
    np.save(out+'/currents.npy',z);sp=np.hypot(*z);log('ocean currents of %s: mean %.2f, strongest %.1f m/s'%(d,sp[w].mean(),sp.max()));return d
def onto(LA,LO,out):
    from scipy.ndimage import map_coordinates
    z=np.load(out+'/currents.npy');return [map_coordinates(np.concatenate([a[:,-2:],a,a[:,:2]],1),[(89.875-LA)*4,(np.asarray(LO)%360)*4-.5+2],order=1,mode='nearest') for a in z]
