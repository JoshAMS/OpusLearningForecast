"""OLF-Rapid learns how much rain falls: its hourly amounts of the last days against the radar (with gauges), on blocks of 12 miles. Where the model has the same area wet but too much in the
heavy band, the amounts are brought to what the radar measured for the same share of the area, strength by strength. The place of the rain is never changed. It counts only while it helps.
In the mountains a second lesson takes over: there the mistakes belong to the place (too much rain on the slopes that face the wind, more so the further ahead). For each place and three spans of lead time it keeps how much
fell in the model and on the radar within about 100 miles, and takes away what was too much. It never adds. (Found on Dec 27 to 29, 2026: in the western mountains 1.3 to 1.8 times too much; gauges agree.)"""
import numpy as np,base64,lzma
K=4;ED=.1*(400**(np.arange(25)/24.)) # strengths: 0.1 to 40 mm an hour
LG=lambda l:0 if l<=3 else 1;MAXL=12;BR=5;LM=lambda l:0 if l<=3 else 1 if l<=8 else 2;SIG=8;PRI=600.;LEAST=.4
RL=(1,3,6,9,12) # leads at which HRRR is scored beside Rapid
def hrrr(t0,l,la,lo): # rain of the hour that ends l hours after the start t0 (hours since 1970), at places. For the score only
    import urllib.request,datetime as dt,eccodes as E
    from scipy.ndimage import map_coordinates,uniform_filter
    t=dt.datetime(1970,1,1)+dt.timedelta(hours=float(t0));b='https://nomads.ncep.noaa.gov/pub/data/nccf/com/hrrr/prod/hrrr.%s/conus/hrrr.t%02dz.wrfsfcf%02d.grib2'%(t.strftime('%Y%m%d'),t.hour,l)
    g=lambda r=None:urllib.request.urlopen(urllib.request.Request(b if r else b+'.idx',headers={'Range':'bytes='+r} if r else {}),timeout=25).read()
    ix=g().decode().strip().split('\n');i=next(i for i,x in enumerate(ix) if ':APCP:surface:%d-%d hour acc'%(l-1,l) in x);m=E.codes_new_from_message(g('%s-%s'%(ix[i].split(':')[1],int(ix[i+1].split(':')[1])-1 if i+1<len(ix) else '')))
    v=E.codes_get_values(m).reshape(1059,1799);E.codes_release(m);d=np.pi/180;n=np.sin(38.5*d);F=np.cos(38.5*d)*np.tan(np.pi/4+38.5*d/2)**n/n;rho=lambda a:6371.229*F/np.tan(np.pi/4+a*d/2)**n;xy=lambda a,o:(rho(a)*np.sin(n*(o+97.5)*d),-rho(a)*np.cos(n*(o+97.5)*d));x0,y0=xy(21.138123,-122.719528);x,y=xy(np.asarray(la,float),(np.asarray(lo,float)+180)%360-180)
    return map_coordinates(uniform_filter(v,2),[(y-y0)/3,(x-x0)/3],order=1,cval=-1).astype(np.float32)
def blocks(a,k=None): # means over 4 x 4 cells; -1 where less than 70 % is known
    h,w=a.shape[0]//K*K,a.shape[1]//K*K;k=np.ones(a.shape,bool) if k is None else k;s=k[:h,:w].reshape(h//K,K,w//K,K).sum((1,3));v=np.where(k,a,0)[:h,:w].reshape(h//K,K,w//K,K).sum((1,3))/np.maximum(s,1);o=np.where(s>=.7*K*K,v,-1);o[:BR]=o[-BR:]=-1;o[:,:BR]=o[:,-BR:]=-1;return o
z_=lambda x:np.where(x>.02,1+np.rint(np.log(np.maximum(x,.02)/.02)*30),0).clip(0,255).astype(np.uint8);x_=lambda b:np.where(b>0,.02*np.exp((b.astype(float)-1)/30),0)
def relief(z): # how mountainous it is around each block (0 to 1), from the ground heights of the 3-mile cells
    import cv2
    q=cv2.blur(np.asarray(z,np.float32),(K,K));u=lambda a:cv2.blur(a,(25,25));f=np.clip((np.sqrt(np.maximum(u(q*q)-u(q)**2,0))-120)/180,0,1);h,w=f.shape[0]//K*K,f.shape[1]//K*K;return f,f[:h,:w].reshape(h//K,K,w//K,K).mean((1,3))
e2=lambda a:base64.b64encode(lzma.compress(np.clip(np.rint(np.sqrt(np.maximum(a,0))*50),0,65535).astype('<u2').tobytes(),preset=9)).decode();d2=lambda t,sh:(np.frombuffer(lzma.decompress(base64.b64decode(t)),'<u2').reshape(sh)/50.)**2
four=lambda a:a[...,:a.shape[-2]//4*4,:a.shape[-1]//4*4].reshape(a.shape[:-2]+(a.shape[-2]//4,4,a.shape[-1]//4,4)).sum((-3,-1)) # for the almanac: sums over 4 x 4 blocks
class Rain:
    def __init__(s,m=None):
        m=m or {};s.p=m.get('p',[]);s.hm=np.array(m.get('hm',np.zeros((2,24))),float);s.ho=np.array(m.get('ho',np.zeros((2,24))),float);s.n=list(m.get('n',[0,0]));s.trust=float(m.get('trust',.6));s.e=list(m.get('e',[0,0,0]));s.done=m.get('done',{});s.ly=s.lym=None;s.z=s.mw=s.mb=None;s.mm=s.mo=None;s.mn=float(m.get('mn',0));s.mt=float(m.get('mt',.8));s.me=list(m.get('me',[0,0,0]))
        s.rv=np.array(m.get('rv',np.zeros((len(RL),2,4))),float);s.rh=m.get('rh',0);s.rq=m.get('rq') or {} # rq: the same hour by hour (leads 1, 3, 6), for the quick score of the page
        if m.get('ms'):s.mm,s.mo=[d2(m[k],m['ms']) for k in('mm','mo')]
    def table(s,g): # strengths ED -> factor
        if s.ly is not None and s.n[g]<30 and s.ly[0][g].sum()>60:k_=(30-s.n[g])/30;HM,HO=s.hm[g]+k_*s.ly[0][g],s.ho[g]+k_*s.ly[1][g] # the same weeks of last year, until this year has seen as much
        else:HM,HO=s.hm[g],s.ho[g]
        if (s.n[g]<2.5 and s.ly is None) or HM[8:].sum()<60 or HO[8:].sum()<60:return None
        c=lambda h:np.r_[np.cumsum(h[::-1])[::-1],0];a,b=c(HM),c(HO);f=np.ones(25)
        for i,x in enumerate(ED):
            if x<.4 or a[i]<12:f[i]=np.nan;continue # too few cells this strong: as for the strength below
            y=np.interp(-a[i],-b,ED);w=a[i]/(a[i]+40);f[i]=np.clip(1+w*(y/x-1),.55,1.5)
        k=np.isfinite(f);q=np.where(k)[0]
        if not len(q):return None
        f[:q[0]]=1;f[q[-1]+1:]=f[q[-1]];f=np.convolve(np.r_[f[:1],f,f[-1:]],[.25,.5,.25],'valid');y=np.maximum.accumulate(ED*f);return y/ED
    def factor(s,l):
        t=s.table(LG(l));t=t if t is not None else s.table(1-LG(l));return None if t is None else 1+s.trust*(t-1)
    def ground(s,z):s.mw,s.mb=relief(z)
    def places(s): # -> three maps on blocks: what is left of the rain in the mountains
        if s.mb is None:return None
        n=s.mn if s.mm is not None else 0;A,B=(s.mm,s.mo) if n else (0.,0.)
        if s.lym is not None:
            k=max((40-n)/40,.2);up=lambda a:np.kron(a,np.ones((4,4)))/16.;g=[np.zeros((3,)+s.mb.shape) for _ in(0,1)]
            for q,a in zip(g,s.lym):u=np.stack([up(x) for x in a]);q[:,:u.shape[1],:u.shape[2]]=u[:,:q.shape[1],:q.shape[2]]
            A,B=A+k*g[0],B+k*g[1]
        elif n<4:return None
        from scipy.ndimage import gaussian_filter
        sm=lambda x:gaussian_filter(x,SIG,mode='constant')*2*np.pi*SIG*SIG;return np.stack([1+s.mt*s.mb*(np.clip((sm(b)+PRI)/(sm(a)+PRI),LEAST,1)-1) for a,b in zip(A,B)])
    def check(s,T,radar): # radar: function hour since 1970 -> map (mm, -1 unknown) or None
        R={};m=0;seen=set();boot=s.mb is not None and s.mm is None # the first time: look back over all that is kept
        for p in s.p:
            F=None
            for i in range(p['s'][0]):
                h=p['t']+i+1;k='%d_%d'%(p['t'],i+1)
                old=k in s.done
                if h>T or (old and not boot) or h<T-(12 if boot else 3):continue
                if h not in R:
                    try:o=radar(h);R[h]=None if o is None else blocks(o,o>=0)
                    except Exception as e:R[h]=None;s.why=repr(e)[:110]
                o=R[h]
                if o is None:continue
                F=x_(np.frombuffer(lzma.decompress(base64.b64decode(p['b'])),np.uint8).reshape(p['s'])) if F is None else F;x=F[i];w=o>=0;s.done.setdefault(k,int(T));g=LG(i+1);m+=1
                if s.mb is not None:
                    if s.mm is None or s.mm.shape[1:]!=x.shape:s.mm,s.mo,s.mn=np.zeros((3,)+x.shape),np.zeros((3,)+x.shape),0.
                    if h not in seen:s.mm*=.985;s.mo*=.985;s.mn=round(s.mn*.985+1,2);seen.add(h)
                    s.mm[LM(i+1)]+=np.where(w,x,0);s.mo[LM(i+1)]+=np.where(w,o,0)
                    if p.get('pf'):
                        y=x*(np.frombuffer(lzma.decompress(base64.b64decode(p['pf'])),np.uint8).reshape((3,)+x.shape)[LM(i+1)]/250.);q=w&(s.mb>.5)&((x>.3)|(o>.3))
                        if q.sum()>20:s.me=[round(float(a),3) for a in(.97*s.me[0]+np.sqrt(((x-o)[q]**2).mean()),.97*s.me[1]+np.sqrt(((y-o)[q]**2).mean()),.97*s.me[2]+1)]
                    if old:continue
                    w=w&(s.mb<.5) # what follows is for the rest of the country
                s.hm[g]=s.hm[g]*.985+np.histogram(x[w],ED)[0];s.ho[g]=s.ho[g]*.985+np.histogram(o[w],ED)[0];s.n[g]=round(s.n[g]*.985+1,2)
                if p.get('f') and p['f'][g]:
                    y=x*np.interp(np.log(np.maximum(x,.05)),np.log(ED),p['f'][g]);q=w&((x>.3)|(o>.3))
                    if q.sum()>30:s.e=[round(float(a),3) for a in(.97*s.e[0]+np.sqrt(((x-o)[q]**2).mean()),.97*s.e[1]+np.sqrt(((y-o)[q]**2).mean()),.97*s.e[2]+1)]
        s.done={k:v for k,v in s.done.items() if v>=T-30}
        if m and s.e[2]>2:s.trust=float(np.clip(s.trust+(.05 if s.e[1]<=s.e[0] else -.1),0,1))
        if m and s.me[2]>4:s.mt=float(np.clip(s.mt+(.03 if s.me[1]<=s.me[0] else -.1),0,1))
        t=s.table(1);P=s.places();return 'RAIN AMOUNTS %d hours compared, trust %.2f'%(m,s.trust)+('; NOTE no radar for an hour: '+s.why if getattr(s,'why',None) else '')+('' if t is None else '; 1, 3, 10 mm an hour times %s'%' '.join('%.2f'%np.interp(np.log(v),np.log(ED),t) for v in(1,3,10)))+('; typical miss without and with it %.2f %.2f mm'%(s.e[0]/s.e[2],s.e[1]/s.e[2]) if s.e[2]>0 else '')+('' if P is None else '; MOUNTAINS trust %.2f, left of the rain at most changed place, 1-3 h %.2f, 4-8 h %.2f, later %.2f'%(s.mt,*[x.min() for x in P])+('; typical miss there without and with it %.2f %.2f mm'%(s.me[0]/s.me[2],s.me[1]/s.me[2]) if s.me[2]>0 else ''))
    def rival(s,T,radar,la,lo,log=lambda *a:None,budget=60): # the score to beat: NOAA's HRRR for the same starts, hours and places, checked by the same radar. It is only scored, nothing of it goes into the model
        import time;t0=time.time()
        if s.rh>=T or not s.p:return 'HRRR SCORE nothing new'
        o=radar(T)
        if o is None:return 'HRRR SCORE no radar'
        from scipy.ndimage import uniform_filter
        o=blocks(o,o>=0);w=o>=0;n=0;f=lambda x:uniform_filter(np.where(w,x>=1.,0.),3)
        for j,l in enumerate(RL):
            p=next((p for p in s.p if p['t']==T-l and p['s'][0]>=l),None)
            if p is None or time.time()-t0>budget:continue
            x=x_(np.frombuffer(lzma.decompress(base64.b64decode(p['b'])),np.uint8).reshape(p['s']))[l-1]
            if p.get('f') and p['f'][LG(l)]:
                y=x*np.interp(np.log(np.maximum(x,.05)),np.log(ED),p['f'][LG(l)]);x=y if s.mb is None else y*(1-s.mb)+x*s.mb
            if p.get('pf'):x=x*(np.frombuffer(lzma.decompress(base64.b64decode(p['pf'])),np.uint8).reshape((3,)+x.shape)[LM(l)]/250.)
            if p.get('x'):x=x_(np.frombuffer(lzma.decompress(base64.b64decode(p['x'])),np.uint8).reshape((-1,)+tuple(p['s'][1:])))[RL.index(l)]
            try:h=hrrr(T-l,l,la,lo);h=blocks(h,h>=0)
            except Exception as e:log('NOTE HRRR of %d hours before not read: %s'%(l,repr(e)[:90]));continue
            k=w&(h>=0)
            if k.sum()<200:continue
            fo=f(o);n+=1;Z=[]
            for i,q in enumerate((x,h)):fq=f(q);z=[np.abs(q-o)[k].mean(),float(((fq-fo)**2)[k].sum()),float((fq**2+fo**2)[k].sum()),1];s.rv[j,i]=s.rv[j,i]*.99+z;Z+=z[1:3]
            if l<=6:s.rq[str(int(T))]=[round(a+b,3) for a,b in zip(s.rq.get(str(int(T)),[0]*4),Z)]
        s.rq={h:v for h,v in s.rq.items() if int(h)>T-64};s.rh=int(T);return 'HRRR SCORE %d leads new; Rapid against HRRR, miss in mm and match (1 is perfect): '%n+', '.join('%d h %.3f/%.3f %.2f/%.2f'%(l,*[s.rv[j,i,0]/s.rv[j,i,3] for i in(0,1)],*[1-s.rv[j,i,1]/max(s.rv[j,i,2],1e-9) for i in(0,1)]) for j,l in enumerate(RL) if s.rv[j,0,3]>0)
    def add(s,T,rain): # rain: [hour from the start, row, column] sums since the start, before any correction
        n=min(len(rain)-1,MAXL);B=np.stack([np.maximum(blocks(rain[i+1]-rain[i]),0) for i in range(n)]);t=[s.factor(1),s.factor(6)];P=s.places();s.p=[p for p in s.p if p['t']!=T and p['t']>=T-MAXL-1]+[{'t':int(T),'s':list(B.shape),'b':base64.b64encode(lzma.compress(z_(B).tobytes(),preset=9)).decode(),'f':[None if x is None else [round(float(v),3) for v in x] for x in t],**({} if P is None else {'pf':base64.b64encode(lzma.compress(np.rint(P*250).astype(np.uint8).tobytes(),preset=9)).decode()})}]
    def said(s,T,rain): # the rain as it went out, with what was measured carried on: for the score against HRRR only, the lessons go on looking at the run itself
        for p in s.p:
            if p['t']==T:n=p['s'][0];p['x']=base64.b64encode(lzma.compress(z_(np.stack([np.maximum(blocks(rain[i+1]-rain[i]),0) for i in range(n)])[[l-1 for l in RL if l<=n]]).tobytes(),preset=9)).decode()
    def apply(s,rain): # -> the same sums with amounts as learned; the strength is that of the blocks around, so that the pattern inside them stays
        import cv2;o=np.zeros_like(rain);P=s.places();H,W=rain.shape[1:];P=None if P is None else [cv2.resize(x.astype(np.float32),(x.shape[1]*K,x.shape[0]*K),interpolation=cv2.INTER_LINEAR) for x in P];P=None if P is None else [np.pad(x,((0,H-x.shape[0]),(0,W-x.shape[1])),mode='edge') for x in P];flat=1. if s.mw is None else 1-s.mw
        for i in range(1,len(rain)):
            x=np.maximum(rain[i]-rain[i-1],0);t=s.factor(i)
            if t is not None:b=cv2.blur(x.astype(np.float32),(K+1,K+1));x=x*(1+flat*(np.interp(np.log(np.maximum(b,.05)),np.log(ED),t)-1))
            if P is not None:x=x*P[LM(i)]
            o[i]=o[i-1]+x
        return o
    def out(s):return {'p':s.p[-13:],'hm':np.round(s.hm,1).tolist(),'ho':np.round(s.ho,1).tolist(),'n':s.n,'trust':round(s.trust,2),'e':s.e,'done':s.done,'rv':np.round(s.rv,4).tolist(),'rh':s.rh,'rq':s.rq,**({} if s.mm is None else {'mm':e2(s.mm),'mo':e2(s.mo),'ms':list(s.mm.shape),'mn':s.mn,'mt':round(s.mt,2),'me':s.me})}
