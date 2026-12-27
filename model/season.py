"""The time of year: today's sea temperature, sea ice and snow, and the normal climate for today's date. Runs before the model.
python3 season.py -> season.npz (read by oc.py on every grid)
Sea temperature: NOAA's daily analysis of satellites, ships and buoys (nsst, rtgssthr). Sea ice: NOAA's daily satellite analysis. Snow on the ground and plant cover:
the daily snow analysis (satellites and stations) carried in the newest GFS surface file. No forecast of another model goes in.
If a source does not answer, the last good map is used (state.json, "season"), and the newest GFS surface file before that."""
import os,sys,io,json,base64,lzma,re,urllib.request,datetime as dt,numpy as np
W=os.path.dirname(os.path.abspath(__file__))+'/';H0=dt.datetime(1970,1,1);NOM='https://nomads.ncep.noaa.gov/pub/data/nccf/com/';S3='https://noaa-gfs-bdp-pds.s3.amazonaws.com/'
def rd(u,r=None,tries=3):
    x=None
    for k in range(tries):
        try:return urllib.request.urlopen(urllib.request.Request(u,headers={'Range':'bytes='+r} if r else {}),timeout=60).read()
        except urllib.error.HTTPError as e:
            x=e
            if e.code in(403,404):break
        except Exception as e:x=e
    raise x
def grib(b):
    import eccodes as E
    h=E.codes_new_from_message(b);a=E.codes_get_values(h).reshape(E.codes_get(h,'Nj'),E.codes_get(h,'Ni')).astype(np.float32);l=(E.codes_get(h,'latitudeOfFirstGridPointInDegrees'),E.codes_get(h,'longitudeOfFirstGridPointInDegrees'));E.codes_release(h);return a,l
def quarter(a,l): # any regular grid -> cells of a quarter degree, from 90N and 0E
    if l[0]<0:a=a[::-1];l=(-l[0],l[1])
    n,m=a.shape
    if n==2160:a=np.roll(a,-int(round((0-l[1]+1/24)*12))%4320 if l[1]<0 or l[1]>1 else 0,1);return a.reshape(720,3,1440,3).mean((1,3))
    if n==721:a=(a[:-1]+a[1:])/2;return (a+np.roll(a,-1,1))/2
    raise ValueError(a.shape)
def fill(a,ok): # good values spread into the gaps
    from scipy.ndimage import gaussian_filter
    a=np.where(ok,a,0.).astype(float);w=ok*1.
    for s in(1,2,4,10,30,90):
        g=lambda x:gaussian_filter(x,s,mode=('nearest','wrap'));p,c=g(a*(w>0)),g((w>0)*1.);n=(w==0)&(c>.01);a=np.where(n,p/np.maximum(c,1e-6),a);w=np.where(n,1,w)
    return np.where(w>0,a,a[w>0].mean())
def nsidc(ice,land,old): # the daily sea ice maps of the National Snow and Ice Data Center (25 km), as a check on the ice above. Once a day, two pictures, five seconds apart (their robots.txt asks for that)
    import cv2,time
    x=(old or {}).get('src',{}).get('nsidc') or {};today=dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d')
    if x.get('day')==today:return ice,x
    la=89.875-np.arange(720)/4;lo=(np.arange(1440)+.5)/4;km2=np.cos(np.radians(la))[:,None]*27.8**2/1e6*np.ones(1440);LO,LA_=np.meshgrid(lo,la);o={'day':today};e=.081816153;f=lambda p:np.tan(np.pi/4-p/2)/((1-e*np.sin(p))/(1+e*np.sin(p)))**(e/2);p7=np.radians(70);m7=np.cos(p7)/np.sqrt(1-(e*np.sin(p7))**2);new=ice.copy()
    for h,W_,H_,x0,y0 in(('N',304,448,-3850,5850),('S',316,332,-3950,4350)):
        if h=='S':time.sleep(5)
        a=cv2.imdecode(np.frombuffer(rd('https://nsidc.org/data/seaice_index/images/daily_images/%s_daily_extent_hires.png'%h),np.uint8),1).astype(int)[:,:,::-1];blue=np.abs(a-[9,60,112]).sum(2)<14;q=np.where(blue.sum(1)>40)[0];c=np.where(blue.sum(0)>40)[0];k=(q[-1]+1-q[0])/H_;assert abs(k-3.478)<.03 and abs((c[-1]+1-c[0])/W_-3.478)<.03,'the picture has another layout'
        sg=1 if h=='N' else -1;p=np.radians(LA_*sg);g=p>np.radians(40);r_=6378.273*m7*f(np.where(g,p,1.))/f(p7);t=np.radians(LO+(45 if h=='N' else 0));X,Y=r_*np.sin(t),-r_*np.cos(t) if h=='N' else r_*np.cos(t);i,j=np.floor((X-x0)/25),np.floor((y0-Y)/25);g&=(i>=0)&(i<W_)&(j>=0)&(j<H_);u=a[np.clip((q[0]+(j+.5)*k).astype(int),0,a.shape[0]-1),np.clip((c[0]+(i+.5)*k).astype(int),0,a.shape[1]-1)];w=g&~land&(u.min(2)>225);b=g&~land&(np.abs(u-[9,60,112]).sum(2)<40);me=(ice>.15)&(w|b);both=(w&me);A=lambda m:float((m*km2).sum());same=2*A(both)/max(A(w)+A(me),1e-6);o[h]=[round(A(w),2),round(A(me),2),round(same,3)]
        if same<.85 and A(w)>1:new=np.where(w&(new<.15),.5,np.where(b&(new>.15),0.,new));o[h].append('used') # the two should be close; if not, the usual map is stale or broken and the extent from here counts
    return new,o
def main():
    now=dt.datetime.strptime(os.environ['NOW'],'%Y%m%d%H%M') if os.environ.get('NOW') else dt.datetime.now(dt.timezone.utc).replace(tzinfo=None);o={};src={};g={}
    for back in range(5,53,6): # newest GFS surface file: snow, plants, and a spare copy of sea and ice
        t=now-dt.timedelta(hours=back);t=t.replace(hour=t.hour//6*6,minute=0)
        try:
            b=t.strftime(S3+'gfs.%Y%m%d/%H/atmos/gfs.t%Hz.pgrb2.0p25.f000');I=[l.split(':') for l in rd(b+'.idx').decode().split('\n') if l]
            for k,n in(('ts','TMP'),('ice','ICEC'),('snod','SNOD'),('land','LAND'),('veg','VEG')):
                i=next(i for i,q in enumerate(I) if q[3]==n and q[4]=='surface');a,l=grib(rd(b,'%s-%d'%(I[i][1],int(I[i+1][1])-1)));g[k]=quarter(np.where(np.abs(a)>9000,0,a),l)
            src['snow']=t.strftime('%Y-%m-%dT%HZ');break
        except Exception as e:print('NOTE surface file',t,repr(e)[:100]);g={}
    if g:o['snow']=np.where(g['land']>.5,np.clip(g['snod']*100,0,250),0);o['veg']=np.clip(g['veg'],0,100)
    for k,f,ok in(('sst','nsst/prod/nsst.%Y%m%d/rtgssthr_grb_0.083.grib2',lambda a:268<a.min() and a.max()<312),('ice','seaice_analysis/prod/seaice_analysis.%Y%m%d/seaice.t00z.5min.grb.grib2',lambda a:np.mean(a>.5)<.2)):
        for d in range(0,4):
            t=now-dt.timedelta(days=d)
            try:
                a,l=grib(rd(t.strftime(NOM+f)));a=np.where((a>1e6)|~np.isfinite(a),np.nan,a)
                if k=='ice':a=np.nan_to_num(np.where(a>1.01,0,a))
                a=quarter(a,l);assert ok(np.nan_to_num(a,nan=280)),k;o[k]=a;src[k]=t.strftime('%Y-%m-%d');break
            except Exception as e:print('NOTE',k,t.date(),repr(e)[:100])
    if g:
        sea=g['land']<.5
        if 'sst' not in o:o['sst']=np.where(sea,g['ts'],np.nan);src['sst']=src['snow']
        if 'ice' not in o:o['ice']=np.where(sea,g['ice'],0);src['ice']=src['snow']
        o['sst']=fill(np.nan_to_num(o['sst']),sea&np.isfinite(o['sst']));o['ice']=np.clip(fill(o['ice'],sea),0,1)
    old=None
    try:old=json.load(open(W+'state.json')).get('season')
    except Exception:pass
    if old:
        z=np.load(io.BytesIO(lzma.decompress(base64.b64decode(old['d']))));up=lambda a:np.repeat(np.repeat(a.astype(float),2,0),2,1)
        for k,s in(('sst',.02),('ice',.01),('snow',1.),('veg',1.)):
            if k not in o or(k in('sst','ice') and not g):o[k]=up(z[k])*s+(250 if k=='sst' else 0);src[k]=old['src'].get(k,'')+' (kept)'
    if not {'sst','ice','snow'}<=set(o):print('NO SEASON MAPS: the built-in ones are used');return
    try:
        if g:o['ice'],src['nsidc']=nsidc(o['ice'],g['land']>.5,old);print('sea ice, NSIDC and Opus, million km2, and how much they agree:',src['nsidc'])
    except Exception as e:print('NOTE no check of the ice against NSIDC:',repr(e)[:140])
    assert 285<np.average(o['sst'],weights=np.cos(np.radians(89.875-np.arange(720)/4))[:,None]*np.ones(1440))<296
    hr=(now-H0).total_seconds()/3600;np.savez(W+'season.npz',hour=hr,**{k:o[k].astype(np.float32) for k in('sst','ice','snow','veg') if k in o})
    h2=lambda a:a.reshape(360,2,720,2).mean((1,3));b=io.BytesIO();np.savez(b,sst=np.rint((h2(o['sst'])-250)/.02).astype(np.uint16),ice=np.rint(h2(o['ice'])*100).astype(np.uint8),snow=np.rint(h2(o['snow'])).astype(np.uint8),veg=np.rint(h2(o.get('veg',o['ice']*0))).astype(np.uint8))
    json.dump({'src':src,'d':base64.b64encode(lzma.compress(b.getvalue(),preset=6)).decode()},open(W+'season.json','w'));print('OK season maps',src,'| ice %.1f million km2, snow %.1f million km2'%tuple(float((m*np.cos(np.radians(89.875-np.arange(720)/4))[:,None]).sum()*(27.8**2)/1e6) for m in(np.where((o['ice']>.15)&(g['land']<.5 if g else True),1,0),np.where(o['snow']>2,1,0))),os.path.getsize(W+'season.json')//1024,'KB')
if __name__=='__main__':main()
