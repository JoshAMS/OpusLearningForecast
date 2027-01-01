"""The quick score of OLF-Rapid: is it headed the right way? For every hour that has been measured, how far off the forecasts made 1, 3 and 6 hours before were in temperature and dew point at the
stations, and how NOAA's HRRR of the same starts did at the same stations. The page sets the last 12 hours against the same hours of the day before. HRRR is only the yardstick for the weather
of the day (an easy day is easy for both); nothing of it goes into the model.
store: {hour: [n, sum of OLF's misses in T, in Td, n with HRRR, OLF's T, Td there, HRRR's T, Td]}"""
import base64,time,numpy as np
LEADS=(1,3,6);KEEP=64
B='https://nomads.ncep.noaa.gov/pub/data/nccf/com/hrrr/prod/hrrr.%s/conus/hrrr.t%02dz.wrfsfcf%02d.grib2';hz=[None]
def rival(t0,l,la,lo,el): # HRRR's T and Td (C) at stations of the height el, l hours after t0
    import urllib.request,datetime as dt,eccodes as E
    from scipy.ndimage import map_coordinates
    t=dt.datetime(1970,1,1)+dt.timedelta(hours=float(t0));b=B%(t.strftime('%Y%m%d'),t.hour,l)
    g=lambda r=None:urllib.request.urlopen(urllib.request.Request(b if r else b+'.idx',headers={'Range':'bytes='+r} if r else {}),timeout=25).read()
    ix=g().decode().strip().split('\n')
    def f(key):
        i=next(i for i,x in enumerate(ix) if key in x);m=E.codes_new_from_message(g('%s-%s'%(ix[i].split(':')[1],int(ix[i+1].split(':')[1])-1 if i+1<len(ix) else '')));v=E.codes_get_values(m).reshape(1059,1799);E.codes_release(m);return v
    if hz[0] is None:hz[0]=f(':HGT:surface:')
    d=np.pi/180;n=np.sin(38.5*d);F=np.cos(38.5*d)*np.tan(np.pi/4+38.5*d/2)**n/n;rho=lambda a:6371.229*F/np.tan(np.pi/4+a*d/2)**n;xy=lambda a,o:(rho(a)*np.sin(n*(o+97.5)*d),-rho(a)*np.cos(n*(o+97.5)*d));x0,y0=xy(21.138123,-122.719528);x,y=xy(np.asarray(la,float),(np.asarray(lo,float)+180)%360-180)
    at=lambda v:map_coordinates(v,[(y-y0)/3,(x-x0)/3],order=1,cval=np.nan);dz=np.nan_to_num(at(hz[0])-el);return at(f(':TMP:2 m above'))-273.15+.0065*dz,at(f(':DPT:2 m above'))-273.15+.0065*.3*dz
def add(S,get,MT,T,log=lambda *a:None,budget=75,back=20): # get(start hour, lead) -> la, lo, T, Td of the forecast at its stations, or None
    t0=time.time();new=0
    for h in range(int(T),int(T)-back,-1):
        if h not in MT or str(h) in S:continue
        if time.time()-t0>budget:break
        q={(int(round(r[0]*100)),int(round(r[1]*100))):(r[3],r[4],r[2]) for r in MT[h]};a=np.zeros(8);k=0
        for l in LEADS:
            x=get(h-l,l)
            if x is None:continue
            la,lo=x[:2];o=np.array([q.get((int(round(u*100)),int(round(v*100))),(np.nan,)*3) for u,v in zip(la,lo)],float).T;e=np.abs(np.stack(x[2:])-o[:2]);ok=np.isfinite(e).all(0)&(e<15).all(0);k+=1;a[:3]+=ok.sum(),e[0][ok].sum(),e[1][ok].sum()
            try:
                r=np.abs(np.stack(rival(h-l,l,la,lo,np.nan_to_num(o[2])))-o[:2]);g=ok&np.isfinite(r).all(0)&(r<15).all(0);a[3:]+=g.sum(),e[0][g].sum(),e[1][g].sum(),r[0][g].sum(),r[1][g].sum()
            except Exception as E_:log('NOTE HRRR for the quick score, %d hours before %d: %s'%(l,h%24,repr(E_)[:80]))
        if k==len(LEADS) or h<T-2 and k:S[str(h)]=[round(float(v),1) for v in a];new+=1
    for h in [h for h in S if int(h)<T-KEEP]:S.pop(h)
    z=[v for h,v in S.items() if int(h)>T-12 and v[3]>0];s=np.sum(z,0) if z else None
    return 'QUICK SCORE %d hours new, %d kept'%(new,len(S))+('' if s is None else '; last 12 hours, forecasts 1 to 6 hours ahead, typical miss in C against HRRR: T %.2f/%.2f, Td %.2f/%.2f'%(s[4]/s[3],s[6]/s[3],s[5]/s[3],s[7]/s[3]))
def page(S,R,T): # for the page: [hour, the eight sums, the four sums of the rain (OLF, HRRR: what does not match, what there is)]
    return [[h]+[round(v) for v in S.get(str(h),[0]*8)]+[round(float(v),2) for v in R.get(str(h),[0]*4)] for h in range(int(T)-50,int(T)+1) if str(h) in S or str(h) in R]
