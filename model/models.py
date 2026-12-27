"""Newest GFS (NOAA), Euro (ECMWF) and ICON (DWD) runs from the public data files, written as gfs.js, euro.js, icon.js for the two weather pages.
python3 models.py   -> ./models/*.js: the newest complete run of each; copied to ./pages if it is newer than what the pages have (state.json, "models")"""
import sys,os,json,base64,re,time,io,urllib.request,urllib.parse,datetime as dt,concurrent.futures as cf
W=os.path.dirname(os.path.abspath(__file__))+'/';UTC=dt.timezone.utc
def rd(u,rng=None,t=60,tries=6):
    for k in range(tries):
        try:return urllib.request.urlopen(urllib.request.Request(u,headers={'Range':'bytes=%s'%rng} if rng else {}),timeout=t).read()
        except urllib.error.HTTPError as e:
            x=e
            if e.code in(403,404):break
        except Exception as e:x=e
        if k<tries-1:time.sleep((1,3,8,15,25)[min(k,4)])
    raise x
def multi(u,R,t=150): # several byte ranges of one file in one request -> list of pieces in the same order
    for k in range(6):
        try:
            q=urllib.request.urlopen(urllib.request.Request(u,headers={'Range':'bytes='+','.join('%d-%d'%x for x in R)}),timeout=t)
            if q.status!=206:raise IOError('no ranges')
            b=q.read();P={}
            for m in re.finditer(rb'Content-[Rr]ange: *bytes (\d+)-(\d+)/[^\r]*\r\n(?:[^\r]+\r\n)*\r\n',b):x=(int(m[1]),int(m[2]));P[x]=b[m.end():m.end()+x[1]-x[0]+1]
            o=[P[x] for x in R];assert all(len(p)==x[1]-x[0]+1 and p[:4]==b'GRIB' and p[-4:]==b'7777' for p,x in zip(o,R));return o
        except urllib.error.HTTPError as e:raise
        except Exception as e:x_=e;time.sleep((2,5,10,20,30,1)[k])
    raise x_
iso=lambda t:t.strftime('%Y-%m-%dT%H:%M:%SZ')
def main():
    import numpy as np,cv2,eccodes as E
    C=json.load(open(W+'constants.json'));uri=lambda u:cv2.imdecode(np.frombuffer(base64.b64decode(u.split(',')[1]),np.uint8),0).astype(np.float32);elev=uri(C['elev'])/255*6;land=uri(C['land'])/255;la=89.75-np.arange(360)/2;wt=np.cos(np.radians(la))[:,None]*np.ones(720);mean=lambda a:float((a*wt).sum()/wt.sum());trop=np.abs(la)<20
    st=json.load(open(W+'state.json')) if os.path.exists(W+'state.json') else {};have=st.get('models',{});[os.makedirs(W+d,exist_ok=True) for d in('pages','models')]
    now=dt.datetime.strptime(os.environ['NOW'],'%Y%m%d%H%M').replace(tzinfo=UTC) if os.environ.get('NOW') else dt.datetime.now(UTC);LAG={'gfs':4.8,'euro':7.5,'icon':3.7} if os.environ.get('NOW') else {};runs=[(now-dt.timedelta(hours=h)).replace(minute=0,second=0,microsecond=0) for h in range(3,31)];runs=[r for r in runs if r.hour%6==0]
    def vals(b):h=E.codes_new_from_message(b);a=E.codes_get_values(h);n=(E.codes_get(h,'Nj'),E.codes_get(h,'Ni')) if E.codes_get(h,'gridType')=='regular_ll' else None;lo0=E.codes_get(h,'longitudeOfFirstGridPointInDegrees') if n else 0;E.codes_release(h);return (a.reshape(n) if n else a).astype(np.float32),lo0
    def cells(a,lo0): # grid points -> centres of the pages' half-degree cells, 180W first
        if a.shape==(361,720):a=np.roll(a,360,1) if abs(lo0)<1 else a;b=(a+np.roll(a,-1,1))/2;return (b[:-1]+b[1:])/2
        assert a.shape==(721,1440),a.shape
        a=np.roll(a,720,1) if abs(lo0)<1 else a;b=(np.roll(a,1,1)+2*a+np.roll(a,-1,1))/4;return ((b[:-2]+2*b[1:-1]+b[2:])/4)[::2,1::2]
    def gb(a,s):b=np.concatenate([a[:,-12:],a,a[:,:12]],1);return cv2.GaussianBlur(b,(0,0),s,borderType=cv2.BORDER_REPLICATE)[:,12:-12]
    J=lambda a,q:'data:image/jpeg;base64,'+base64.b64encode(cv2.imencode('.jpg',np.clip(np.round(a),0,255).astype(np.uint8),[cv2.IMWRITE_JPEG_QUALITY,q])[1].tobytes()).decode()
    lin=lambda a,lo,hi:(a-lo)/(hi-lo)*255;enc=lambda r:np.where(r>.036,np.maximum(np.log(np.maximum(r,.036)/.036)/np.log(300)*255,8),0);pool=cf.ThreadPoolExecutor(10);HH=[6*k for k in range(21)]
    def rain(acc,h):h=max(h,6);return np.maximum(acc[h]-(acc[h-6] if h>6 else 0),0)/6 # mean rate of the 6 hours before, mm/h: that is how the pages read it
    def check(o,name):
        for k in range(21):
            if o['T'][k] is None:continue
            t=mean(o['T'][k]);x=float(o['T'][k][trop].mean());r=mean(o['R'][k])*24;assert 8<t<22 and 21<x<30 and 1.5<r<5.5,(name,k,t,x,r)
            if 'P' in o:p=mean(o['P'][k]);assert 1006<p<1017,(name,k,p)
            if 'U' in o:assert 13<float(o['U'][k][trop].mean())<22 and 9500<float(o['Z'][k][trop].mean())<9820,(name,k)
    def write(name,run,o,first,q):
        check(o,name);d={'run':iso(run),'start':iso(run),'step':6,'w':720,'h':360,'T':[None if x is None else J(lin(x,-60,48),q[0]) for x in o['T']],'R':[None if x is None else J(enc(x),q[1]) for x in o['R']]}
        if 'P' in o:import refresh;P=[gb(x.astype(np.float32),1.) for x in o['P']];d.update(U=[J(lin(x,-50,38),86) for x in o['U']],P=[J(lin(x,935,1065),92) for x in P],Z=[J(lin(x,8000,9800),88) for x in o['Z']],systems=refresh.systems(P,elev))
        d.update(o.get('extra',{}));f=W+'models/%s.js'%name;open(f,'w').write(first+'\nwindow.OD_%s='%name.upper()+json.dumps(d,separators=(',',':'))+';\n');new=have.get(name,'')<iso(run);print('NEW' if new else 'same',name,iso(run),os.path.getsize(f)//1024,'KB',flush=True)
        if new:have[name]=iso(run);import shutil;shutil.copy(f,W+'pages/%s.js'%name)
    def gfs(run):
        b=run.strftime('https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.%Y%m%d/%H/atmos/gfs.t%Hz.pgrb2.0p50.f');rd(b+'120.idx',tries=3);JB=[]
        ix=dict(zip(HH,pool.map(lambda h:[l.split(':') for l in rd(b+'%03d.idx'%h).decode().split('\n') if l],HH)))
        def add(h,n,l,last=False):
            i=[j for j,q in enumerate(ix[h]) if q[3]==n and q[4]==l];i=i[-1 if last else 0];p=int(ix[h][i][1]);e=next((int(q[1])-1 for q in ix[h][i+1:] if int(q[1])>p),'')
            if last:assert re.match(r'0-\d+ (hour|day) acc',ix[h][i][5]),ix[h][i]
            JB.append(((n,l,h),b+'%03d'%h,'%d-%s'%(p,e)))
        for h in HH[1:]:add(h,'APCP','surface',True)
        for h in HH:[add(h,*x) for x in(('TMP','2 m above ground'),('TMP','850 mb'),('PRMSL','mean sea level'),('HGT','300 mb'))]
        for h in(0,60,120):add(h,'RH','2 m above ground')
        add(0,'SNOD','surface');D=dict(zip([j[0] for j in JB],pool.map(lambda j:cells(*vals(rd(j[1],j[2]))),JB)));acc={h:D[('APCP','surface',h)] for h in HH[1:]};T=[D[('TMP','2 m above ground',h)]-273.15 for h in HH]
        s=np.minimum(np.where(np.isfinite(D[('SNOD','surface',0)]),D[('SNOD','surface',0)],0)*100,150);s[(np.repeat(la[:,None],720,1)<-66)&(land>.3)]=100;s=np.where((land<.3)|(s<1.7)|((s<6)&(T[0]>4)),0,s)
        o={'T':T,'U':[D[('TMP','850 mb',h)]-273.15 for h in HH],'P':[D[('PRMSL','mean sea level',h)]/100 for h in HH],'Z':[D[('HGT','300 mb',h)] for h in HH],'R':[rain(acc,h) for h in HH],'extra':{'RH':[J(D[('RH','2 m above ground',h)]*2.55,82) for h in(0,60,120)],'elev':C['elev'],'land':C['land'],'S0':J(255*np.sqrt(s/150),90)}}
        write('gfs',run,o,'// NOAA GFS run %s, 720x360, 6-hourly'%iso(run)[:13],(90,88))
    def euro(run):
        b=run.strftime('https://data.ecmwf.int/forecasts/%Y%m%d/%Hz/ifs/0p25/oper/%Y%m%d%H0000-');rd(b+'120h-oper-fc.index');e4=cf.ThreadPoolExecutor(3);ix=dict(zip(HH,e4.map(lambda h:[json.loads(l) for l in rd(b+'%dh-oper-fc.index'%h).decode().split('\n') if l],HH)));JB=[]
        def add(h,p,l=None):q=next(x for x in ix[h] if x['param']==p and (l is None or x.get('levelist')==l));JB.append(((p,h),h,(q['_offset'],q['_offset']+q['_length']-1)))
        for h in HH[1:]:add(h,'tp')
        for h in HH:add(h,'2t');add(h,'msl');add(h,'t','850');add(h,'gh','300')
        def step(h):J=[j for j in JB if j[1]==h];return {j[0]:cells(*vals(p)) for j,p in zip(J,multi(b+'%dh-oper-fc.grib2'%h,[j[2] for j in J]))}
        D={};[D.update(x) for x in e4.map(step,HH)]
        o={'T':[D[('2t',h)]-273.15 for h in HH],'U':[D[('t',h)]-273.15 for h in HH],'P':[D[('msl',h)]/100 for h in HH],'Z':[D[('gh',h)] for h in HH],'R':[rain({x:D[('tp',x)]*1000 for x in HH[1:]},h) for h in HH]}
        write('euro',run,o,'// ECMWF IFS run %s. Copyright ECMWF, CC BY 4.0. Regridded to 0.5 degree, 6-hourly.'%iso(run)[:13],(88,86))
    def icon(run):
        B='https://opendata.dwd.de/weather/nwp/v1/m/icon/p/';p=urllib.parse.quote(run.strftime('%Y-%m-%dT%H:00'),safe='');u=lambda v,h:B+'%s/r/%s/s/PT%03dH%02dM.grib2'%(v,p,h,0);end=120;rd(u('TOT_PREC',end),'0-99',tries=3)
        a,o=[np.asarray(vals(rd(u(v,0)))[0],np.float64) for v in('CLAT','CLON')]
        if np.abs(a).max()<2:a,o=np.degrees(a),np.degrees(o)
        ij=np.clip(((90-a)*2).astype(int),0,359)*720+(((o+180)%360)*2).astype(int)%720;n=np.bincount(ij,minlength=259200).reshape(360,720).astype(float)
        def g(v,h):
            x=np.bincount(ij,vals(rd(u(v,h)))[0],minlength=259200).reshape(360,720);m=n.copy();s=2.
            while (m==0).any() and s<200: # near the poles the model's cells are wider than the pages'
                k=int(s)*2+1;f=lambda q:cv2.blur(np.concatenate([q[:,-360:],q,q[:,:360]],1),(k,1))[:,360:-360];X,M=f(x),f(m);z=(m==0)&(M>1e-9);x=np.where(z,X/np.maximum(M,1e-12),x);m=np.where(z,1,m);s*=2
            return (x/np.maximum(m,1e-9)).astype(np.float32)
        hs=HH[1:]
        with cf.ThreadPoolExecutor(5) as ex:R=dict(zip(hs,ex.map(lambda h:g('TOT_PREC',h),hs)));T=list(ex.map(lambda h:g('T_2M',h)-273.15 if h<=end else None,HH))
        write('icon',run,{'T':T,'R':[rain(R,h) if h<=end else None for h in HH]},'// DWD ICON run %s. Source: Deutscher Wetterdienst. Averaged to 0.5 degree. null = frame not available.'%iso(run)[:13],(88,86))
    for name,f in(('gfs',gfs),('euro',euro),('icon',icon)):
        if sys.argv[1:] and name not in sys.argv[1:]:continue
        t=time.time()
        for r in runs:
            if (now-r).total_seconds()/3600<LAG.get(name,0):continue
            try:f(r)
            except urllib.error.HTTPError as e:
                if e.code in(403,404):continue
                print('NOTE',name,iso(r),e);break
            except Exception as e:print('NOTE',name,iso(r),repr(e)[:200]);break
            print('%.0f s'%(time.time()-t));break
    json.dump(have,open(W+'pages/models.json','w'));print('OK',have)
if __name__=='__main__':main()
