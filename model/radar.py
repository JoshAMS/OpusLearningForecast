"""Radar and gauge rain of the last hours over the United States: the Weather Service's MRMS maps (all radars and rain gauges, half a mile), then NOAA's slower hourly map (Stage IV, 2.5 miles), on the grid of the US model.
fetch(t0,LA,LO,ll2ij,cache) -> [hour,row,column] mm fallen in each of the 6 hours up to t0, -1 where no radar looks; file(R,path) writes it for us.c"""
import numpy as np,os,urllib.request,datetime as dt
from scipy.ndimage import gaussian_filter,distance_transform_edt
U='https://nomads.ncep.noaa.gov/pub/data/nccf/com/pcpanl/prod/pcpanl.%s/st4_conus.%s.01h.grb2';H0=dt.datetime(1970,1,1);_g=None
def one(b,shape,ll2ij):
    global _g
    import eccodes as E
    h=E.codes_new_from_message(b);E.codes_set(h,'missingValue',-1.);v=E.codes_get_values(h)
    if _g is None:j,i=ll2ij(E.codes_get_array(h,'latitudes'),E.codes_get_array(h,'longitudes'));_g=np.rint(j).astype(int),np.rint(i).astype(int)
    E.codes_release(h);j,i=_g;k=(j>=0)&(j<shape[0])&(i>=0)&(i<shape[1])&(v>=0);x=j[k]*shape[1]+i[k];n=np.bincount(x,minlength=shape[0]*shape[1]).reshape(shape);s=np.bincount(x,v[k],minlength=shape[0]*shape[1]).reshape(shape)
    ok=n>0;near=distance_transform_edt(~ok,return_distances=True,return_indices=True);see=near[0]<1.6;a=(s/np.maximum(n,1))[tuple(near[1])];w=gaussian_filter(see*1.,.8);a=gaussian_filter(np.where(see,a,0),.8)/np.maximum(w,.2);inside=distance_transform_edt(see)>3;return np.where(inside,a,-1).astype(np.float32)
def pictures(files): # the radar pictures that the page keeps every hour (live-weather task): {hours since 1970: mm an hour, 150 x 300, north first}
    import json,base64,glob
    P={}
    for f in [g for p in files for g in glob.glob(p)]:
        for l in open(f):
            try:
                d=json.loads(l);d=d.get('data',d);q=d.get('radar') or {}
                if not(q.get('w')==300 and q.get('h')==150 and q.get('box')==BX):continue
                b=np.frombuffer(base64.b64decode(q['d']),np.uint8);v=np.stack([b>>4,b&15],1).ravel().reshape(150,300).astype(np.float32);P[(dt.datetime.strptime(q['t'][:19],'%Y-%m-%dT%H:%M:%S')-H0).total_seconds()/3600]=np.where(v>0,.05*np.exp((v-1)/14*np.log(400)),0)
            except Exception:continue
    return P
BX=[-128,22,-68,52]
def recent(P,h,shape,grid,mask): # the hour up to h from the pictures nearest to its two ends, where the national map also looks. None if there is none
    from scipy.ndimage import map_coordinates
    k=[min((x for x in P if abs(x-e)<.4),key=lambda x:abs(x-e),default=None) for e in(h-1,h)]
    if k[1] is None:return None
    a=np.mean([P[x] for x in k if x is not None],0);la,lo=grid;r=map_coordinates(a,[(52-la)*5-.5,(lo+128)*5-.5],order=1,mode='constant',cval=0);return np.where(mask&(la>23)&(la<51)&(lo>-127)&(lo<-69),r,-1).astype(np.float32)
M='https://mrms.ncep.noaa.gov/2D/%s/MRMS_%s_00.00_%s.grib2.gz'
def mfile(prod,t,cache): # one MRMS map: 3500 x 7000 points of a hundredth of a degree, first row at 55 north, first column at 130 west; below 0: nothing known
    import gzip,eccodes as E
    n=t.strftime('%Y%m%d-%H%M%S');f='%s/%s_%s.gz'%(cache,prod,n)
    if not os.path.exists(f):
        os.makedirs(cache,exist_ok=True);b=urllib.request.urlopen(M%(prod,prod,n),timeout=60).read();gzip.decompress(b);open(f,'wb').write(b)
    h=E.codes_new_from_message(gzip.decompress(open(f,'rb').read()));v=E.codes_get_array(h,'values').astype(np.float32);ok=(E.codes_get(h,'Ni'),E.codes_get(h,'Nj'))==(7000,3500);E.codes_release(h);assert ok;return v.reshape(3500,7000)
def onto(v,grid,shape): # means over the cells of the model
    global _m
    from scipy.ndimage import map_coordinates
    g_=abs(float(grid[0][1,0]-grid[0][0,0]));s=4 if shape[1]==640 and g_>.06 else 3 if g_>.033 else 2;a=v[:3500//s*s,:7000//s*s].reshape(3500//s,s,7000//s,s);k=a>=0;n=k.sum((1,3));m=np.where(k,a,0).sum((1,3))/np.maximum(n,1);k=n>s*s/2
    q=[(55-grid[0])*100/s-.5,(grid[1]+130)*100/s-.5];w=map_coordinates(k*1.,q,order=1,cval=0);return np.where(w>.6,map_coordinates(np.where(k,m,0.),q,order=1,cval=0)/np.maximum(w,.1),-1).astype(np.float32)
def mrms(t,grid,shape,cache,good=.25): # good: how well radars must see. Below .5 or so the map often shows nothing where gauges have rain. # the hour up to t: radar and gauges. Where radars see badly the map leans on other weather models, so it is left out there
    r=onto(mfile('MultiSensor_QPE_01H_Pass1',t,cache),grid,shape);q=onto(mfile('RadarAccumulationQualityIndex_01H',t,cache),grid,shape);return np.where((r>=0)&(q>=good),r,-1)
def after(t0,now,grid,shape,cache,log=print): # rain that fell between the start hour and now -> (hours, mm an hour) or None
    try:
        t=H0+dt.timedelta(hours=float(t0));L=[]
        for k in range(1,5):
            e=t+dt.timedelta(minutes=15*k)
            if e>now-dt.timedelta(minutes=3):break
            try:L.append(onto(mfile('RadarOnly_QPE_15M',e,cache),grid,shape))
            except Exception: # the newest is not out yet
                if not L:raise
                break
        if not L:return None
        q=onto(mfile('RadarAccumulationQualityIndex_01H',t,cache),grid,shape);a=np.stack(L);r=np.where((a>=0).all(0)&(q>=.4),a.mean(0)*4,-1).astype(np.float32);log('radar since the start: %d minutes, %.2f mm an hour'%(15*len(L),r[r>=0].mean()));return len(L)/4,r
    except Exception as e:log('no radar since the start:',repr(e)[:90]);return None
def fetch(t0,shape,ll2ij,cache,log=print,hours=6,grid=None,pics=None):
    os.makedirs(cache,exist_ok=True);R=np.full((hours,)+shape,-1,np.float32);got=[];miss=[]
    for q in range(hours):
        t=H0+dt.timedelta(hours=int(t0)-hours+1+q);n=t.strftime('%Y%m%d%H');f='%s/st4_%s.grb2'%(cache,n)
        if grid is not None and not os.environ.get('NOMRMS'):
            try:
                r=mrms(t,grid,shape,cache);assert (r>=0).mean()>.05;R[q]=r;got.append('%s MRMS %.2f mm'%(n[8:],r[r>=0].mean()));continue
            except Exception as e:log('no MRMS map for',n,repr(e)[:80])
        try:
            if not os.path.exists(f):b=urllib.request.urlopen(U%(n[:8],n),timeout=60).read();assert b[:4]==b'GRIB' and b[-4:]==b'7777';open(f,'wb').write(b)
            R[q]=one(open(f,'rb').read(),shape,ll2ij);got.append('%s %.2f mm'%(n[8:],R[q][R[q]>=0].mean()))
        except Exception as e:log('no radar rain for',n,repr(e)[:80]);miss.append(q)
    see=[q for q in range(hours) if q not in miss]
    if pics and see and grid is not None: # the newest hours are not in the national map yet
        f=1.8;a0=recent(pics,int(t0)-hours+1+see[-1],shape,grid,R[see[-1]]>=0);k=(a0>=0)&(R[see[-1]]>=0) if a0 is not None else None # the pictures read too little: how much, by the newest hour that has both
        if a0 is not None and a0[k].sum()>50:f=float(np.clip(R[see[-1]][k].sum()/a0[k].sum(),.6,2.5))
        for q in [q for q in miss if q>=hours-2]:
            try:
                r=recent(pics,int(t0)-hours+1+q,shape,grid,R[see[-1]]>=0)
                if r is not None:r=np.where(r>0,r*f,r);R[q]=r;got.append('%02d live picture x%.1f %.2f mm'%((H0+dt.timedelta(hours=int(t0)-hours+1+q)).hour,f,r[r>=0].mean()))
            except Exception as e:log('radar picture not used',repr(e)[:100])
    log('radar rain:',', '.join(got) or 'none');return R if got else None
def file(R,path,tail=None): # tail: (hours, mm an hour) after the start
    if tail is not None:R=np.concatenate([R,tail[1][None]])
    with open(path,'wb') as f:f.write(np.array([len(R)],'<f4').tobytes());f.write(R.astype('<f4').tobytes())
