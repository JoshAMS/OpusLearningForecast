"""What was measured above the ground in the last two hours, for OLF-Rapid: observations only.
 NOAA's hourly file of the reports over North America (obsproc rap.tHHz.prepbufr, out at half past the hour; only the measured values and their quality marks are read): winds that the weather radars
 see over themselves (about 60 of them, every hour), balloons (0 and 12 UTC and special ones) with temperature, moisture and wind, some planes.
 GOES-19 and GOES-18: winds from the drift of clouds and vapour, every 15 minutes, straight from NOAA's files.
profiles(T) -> {hour: [[name, lat, lon, None, [z, T, T-Td, u, v] on dec.LV]]} for the hours T-1 and T, as us.run wants its balloons."""
import os,re,urllib.request,datetime as dt,numpy as np,winds as wn,concurrent.futures as cf
LV=np.array([1000,925,850,700,500,400,300,250,200,150,100,70,50.]);H0=dt.datetime(1970,1,1);U=wn.NOM+'rap.%s/rap.t%02dz.prepbufr.tm00.nr'
DOUBT=dict(radar=4.,profiler=2.5,drift=float(os.environ.get('DRIFTERR','4'))) # against .6 for a balloon. Measured against balloons near them on 28 December 2026: radars miss by 6 to 8 m/s and read 2.5 m/s too slow (those marked doubtful much more: left out), cloud winds miss by 7 m/s
S={k:v for k,v in wn.SL.items()};S.update({k:17+i for i,k in enumerate('TOB TQM QOB QQM'.split())})
def keep(p,f):
    if not os.path.exists(p):
        b=f();open(p+'.tmp','wb').write(b);os.replace(p+'.tmp',p)
    return open(p,'rb').read()
def onlevels(p,x,gap=.16): # values at any pressures -> the levels, straight between neighbours that are close enough, nearest one at the ends
    k=np.isfinite(p)&np.isfinite(x)
    if k.sum()<2:return np.full(13,np.nan)
    lp=np.log(p[k]);v=x[k];i=np.argsort(lp);lp,v=lp[i],v[i];u,j=np.unique(np.round(lp,2),return_inverse=True);v=np.bincount(j,v)/np.bincount(j);L=np.log(LV);r=np.interp(L,u,v);a=np.clip(np.searchsorted(u,L),0,len(u)-1);b=np.maximum(a-1,0);lo,hi=np.abs(u[a]-L),np.abs(u[b]-L);r[(np.minimum(lo,hi)>.03)&((np.maximum(lo,hi)>gap)|(L>u[-1])|(L<u[0]))]=np.nan;return r
def file(h,cache): # -> lat, lon, p, u, v, T (K), q (kg/kg), hour, type
    d=H0+dt.timedelta(hours=int(h));b=keep('%s/rap_%d'%(cache,h),lambda:urllib.request.urlopen(U%(d.strftime('%Y%m%d'),d.hour),timeout=90).read());r=wn.decode(b,('AIRCFT','AIRCAR','PROFLR','VADWND','ADPUPA'),S);g=lambda k:r[:,S[k]].astype(float);n=np.nan
    w=(g('WQM')<=3)&~((g('TYP')==224)&(g('WQM')>2.5));t=(g('TQM')<=3);q=(g('QQM')<=3)&t;return np.stack([g('YOB'),(g('XOB')+180)%360-180,g('POB'),np.where(w,g('UOB'),n),np.where(w,g('VOB'),n),np.where(t,g('TOB')+273.15,n),np.where(q,g('QOB')*1e-6,n),h+g('DHR'),g('TYP')],1)
def drift(T,cache,now): # winds of GOES around the hours T-1 and T
    J=[]
    for s in(19,18):
        for h in(T-2,T-1,T,T+1):
            if h>now:continue
            d=H0+dt.timedelta(hours=int(h))
            for p,ch in(('ABI-L2-DMWC','(?:02|07|14)'),('ABI-L2-DMWVC','08'),('ABI-L2-DMWC','(?:08|09|10)')):
                try:F=re.findall(r'<Key>([^<]+M6C'+ch+r'_G\d\d_s(\d{13})\d_e\d+_c(\d{13})\d\.nc)</Key>',wn.rd('https://noaa-goes%d.s3.amazonaws.com/?list-type=2&prefix=%s/%s/'%(s,p,d.strftime('%Y/%j/%H'))).decode())
                except Exception:continue
                for n,a,c in F:
                    a,c=[(dt.datetime.strptime(x,'%Y%j%H%M%S')-H0).total_seconds()/3600 for x in(a,c)]
                    if c<=now and T-1.45<=a<=T+.45:J.append((s,n))
    def one(x):
        try:return wn.goes(keep(cache+'/'+x[1].split('/')[-1],lambda:wn.rd('https://noaa-goes%d.s3.amazonaws.com/%s'%x)))
        except Exception:return None
    with cf.ThreadPoolExecutor(6) as ex:R=[r for r in ex.map(one,sorted(set(J))) if r is not None and len(r)]
    return (np.concatenate(R) if R else np.zeros((0,8))),len(J)
def profiles(T,cache,now,log=print,box=(20,56,-132,-60)):
    os.makedirs(cache,exist_ok=True);A=[];got=[];ins=lambda x:(x[:,0]>box[0])&(x[:,0]<box[1])&(x[:,1]>box[2])&(x[:,1]<box[3])
    for h in(T-1,T,T+1):
        if h+.4>now:continue
        try:x=file(h,cache);A.append(x[ins(x)&(x[:,2]>60)&(x[:,2]<1060)]);got.append(int(h)%24)
        except Exception as e:log('no reports from above for %02dZ: %s'%(h%24,repr(e)[:70]))
    try:G,nf=drift(T,cache,now);G=G[ins(G)]
    except Exception as e:G=np.zeros((0,8));nf=0;log('no cloud winds:',repr(e)[:80])
    O={};c={}
    x=np.concatenate(A) if A else np.zeros((0,9))
    for H in(T-1,T):
        o=[];y=x[(np.abs(x[:,7]-H)<=.55)|((np.abs(x[:,7]-H)<=1.05)&np.isin(x[:,8],(120,220)))];ty=y[:,8].astype(int);seen=set()
        for ks,nm in(((120,220,221,232),'balloon'),((224,),'radar'),((227,228,229),'profiler')):
            z=y[np.isin(ty,ks)]
            if not len(z):continue
            _,i=np.unique(np.round(z[:,0],1)*1000+np.round(z[:,1],1),return_inverse=True)
            for k in range(i.max()+1):
                v=z[i==k];t=np.abs(v[:,7]-H).min();v=v[np.abs(v[:,7]-H)<=t+(.02 if nm=='balloon' else .6)] # one launch; for the radars the mean of the hour
                if len(v)<4:continue
                q=np.full((5,13),np.nan);q[3],q[4]=onlevels(v[:,2],v[:,3]),onlevels(v[:,2],v[:,4])
                if nm=='balloon':
                    q[1]=onlevels(v[:,2],v[:,5]);Q=onlevels(v[:,2],np.log(np.maximum(v[:,6],1e-8)));e=np.exp(Q)*LV/(.622+.378*np.exp(Q));l=np.log(np.maximum(e,1e-9)/6.112);q[2]=np.clip(q[1]-(243.5*l/(17.67-l)+273.15),0,60);q[2][LV<250]=np.nan
                if nm=='radar':sp=np.hypot(q[3],q[4]);q[3:]*=np.where(sp>3,1+2.5/np.maximum(sp,5),1)
                if nm!='balloon' and np.isfinite(q).any():q[0,12]=DOUBT[nm]
                if np.isfinite(q).any():o.append([nm,float(v[0,0]),float(v[0,1]),None,q.tolist()]);c[nm]=c.get(nm,0)+1
        # winds of single places (clouds, planes): means over boxes of about 100 km at the nearest level
        z=y[np.isin(ty,(230,231,233,234,235))&np.isfinite(y[:,3])];s=np.concatenate([G[np.abs(G[:,5]-H)<=.55][:,[0,1,2,3,4]],z[:,:5]])
        if len(s):
            l=np.abs(np.log(s[:,2:3])-np.log(LV)[None]);k=l.argmin(1);ok=(l.min(1)<.1)&(np.hypot(s[:,3],s[:,4])<110);s,k=s[ok],k[ok];b=np.floor(s[:,0]/.9).astype(int)*1000+np.floor((s[:,1]+200)/1.15).astype(int)
            for u in np.unique(b):
                m=b==u;q=np.full((5,13),np.nan)
                for L in np.unique(k[m]):
                    v=s[m&(k==L)];a=np.median(v[:,3:5],0);v=v[np.hypot(*(v[:,3:5]-a).T)<8]
                    if len(v)>1:q[3,L],q[4,L]=v[:,3].mean(),v[:,4].mean()
                if np.isfinite(q).any():q[0,12]=DOUBT['drift'];o.append(['drift',float(s[m,0].mean()),float(s[m,1].mean()),None,q.tolist()]);c['drift']=c.get('drift',0)+1
        O[int(H)]=o
    log('above the ground: reports of',' '.join('%02dZ'%h for h in got),'|',nf,'files of cloud winds |',' '.join('%s %d'%v for v in c.items()));return O
