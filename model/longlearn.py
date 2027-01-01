"""What the two-week forecasts are checked against, and what they learn from it.
check(): after every run. Collects each day's measured high and low at the 860 stations of points.json from the 3-hourly reports, and the day's rain at US stations from the hourly radar;
  when a day is over, every two-week forecast made for it is compared: too warm or cold, how often the real value fell inside the band, how honest the rain chance was. The pressure map of the main run is
  compared with Opus's own map made from observations. Also keeps a small picture of what really happened every 12 hours (out/seen.json).
fix(): used by long.py on the next forecast. add(): puts a new forecast in the waiting list.
Kept in state.json, "long". A forecast is judged after the steady local difference of each station (height, shore) is taken off, which is learned from the first two days: the pages do the same for a place."""
import json,os,sys,base64,re,glob,datetime as dt,numpy as np,score
from score import W,H0,Points,picture,hr
FADE=.96;ND=14;BAND=1.2816;b64=lambda a:base64.b64encode(a.tobytes()).decode();un=lambda s,t=np.int8:np.frombuffer(base64.b64decode(s),t)
day=lambda s:(dt.datetime.strptime(s,'%Y-%m-%d')-H0).days
iso=lambda d:(H0+dt.timedelta(days=int(d))).strftime('%Y-%m-%d')
new=lambda:{'pend':[],'day':{},'hrs':[],'rad':[],'off':None,'sum':{},'rain':{},'map':{},'r12':{},'days':0}
def grid5(a):a=a.reshape(180,360)[15:65].reshape(10,5,72,5).mean((1,3));return a # 75N to 25N, cells of 5 degrees
def get(s):o=new();o.update(s.get('long') or {});return o
def merge(S): # two-week forecasts made on their own machine since the last run
    S.setdefault('got',[]);f=W+'long_mem.json'
    for q in json.load(open(f)) if os.path.exists(f) else []:
        if q['id'] not in S['got']:S['got']=(S['got']+[q['id']])[-40:];S['pend']=[p for p in S['pend'] if p['id']!=q['id']]+[q]
    S['pend']=S['pend'][-36:]
def pages():
    m=json.load(open(W+'out/meta.json'));return json.loads(''.join(json.load(open(W+'out/part%d.json'%i))['s'] for i in range(m['parts'])))
def measured(P,S,s): # adds the new 3-hourly reports and radar pictures to the days
    import obs
    n=len(P.la);loc=P.lo/15;done=set(S['hrs'])
    def D(d):
        k=iso(d)
        if k not in S['day']:S['day'][k]={'hi':b64(np.full(n,-32000,np.int16)),'lo':b64(np.full(n,32000,np.int16)),'n':b64(np.zeros(n,np.int8)),'r':b64(np.zeros(n,np.float32)),'rn':b64(np.zeros(n,np.int8))}
        return S['day'][k]
    for k,v in s['surf'].items():
        h=int(k)
        if h%3 or h in done:continue
        t,_=score.reports(P,obs.unpack(v))
        if np.isfinite(t).sum()<300:continue
        q=np.where(np.isfinite(t),np.rint(np.nan_to_num(t)*10),0).astype(int);L=(h+loc)/24;d0=np.floor(L).astype(int);first=(L-d0)*24<3;S['hrs'].append(h)
        for back in(0,1): # the first report after midnight also closes the day before, as in the forecast
            for d in np.unique(d0-back):
                m=(d0-back==d)&np.isfinite(t)&(first if back else True)
                if not m.any():continue
                x=D(d);hi,lo,c=un(x['hi'],np.int16).copy(),un(x['lo'],np.int16).copy(),un(x['n']).copy();hi[m]=np.maximum(hi[m],q[m]);lo[m]=np.minimum(lo[m],q[m]);c[m]+=1;x.update(hi=b64(hi),lo=b64(lo),n=b64(c))
    us=P.reg<2;got=set(S['rad'])
    for f in glob.glob(W+'in/obs*'):
        for l in open(f):
            try:d=json.loads(l);q=(d.get('data',d) or {}).get('radar') or {};R=q['box'],q['w'],q['h'],q['d'];h=int(round(hr(q['t'])))
            except Exception:continue
            if h in got:continue
            a=un(R[3],np.uint8);a=np.stack([a>>4,a&15],1).ravel()[:R[1]*R[2]].reshape(R[2],R[1]).astype(float);r=np.where(a>0,.05*np.exp((a-1)/14*np.log(400)),0);v=P.at(r,R[0]);got.add(h);d0=np.floor((h+loc)/24).astype(int)
            for e in np.unique(d0[us]):
                m=us&(d0==e);x=D(e);g,c=un(x['r'],np.float32).copy(),un(x['rn']).copy();g[m]+=v[m];c[m]+=1;x.update(r=b64(g),rn=b64(c))
    try: # the gauges of the same stations: the radar mosaic sees only about two of three wet days
        had=set(S.setdefault('gau',[]))
        for f in sorted(glob.glob((os.environ.get('CACHE') or W+'dl')+'/metar/metar_*.npy')):
            h=int(re.findall(r'metar_(\d+)',f)[0])
            if h in had or (S['gau'] and h<S['gau'][0]):continue
            v=np.full(n,np.nan)
            for r in np.load(f):
                i=P.key.get((int(round(float(r[0])*100)),int(round(float(r[1])*100))))
                if i is not None and us[i] and np.isfinite(r[3]):v[i]=r[9] if np.isfinite(r[9]) else 0.
            if np.isfinite(v).sum()<100:continue
            had.add(h);d0=np.ceil((h+loc)/24-1e-6).astype(int)-1 # an hour's rain fell before the hour
            for e in np.unique(d0[us]):
                if iso(e) not in S['day']:continue # a day that has been judged already
                m=us&(d0==e)&np.isfinite(v);x=D(e)
                if 'g' not in x:x.update(g=b64(np.zeros(n,np.float32)),gn=b64(np.zeros(n,np.int8)))
                g,c=un(x['g'],np.float32).copy(),un(x['gn']).copy();g[m]+=v[m].astype(np.float32);c[m]+=1;x.update(g=b64(g),gn=b64(c))
        S['gau']=sorted(had)[-60:]
    except Exception as e:print('NOTE gauges not read:',repr(e)[:160])
    S['rad']=sorted(got)[-60:];S['hrs']=sorted(S['hrs'])[-60:]
def judge(P,S,now,say=print): # now: hour of the newest reports
    n=len(P.la);off=np.array(S['off'],float) if S['off'] else np.zeros((3,n));k=0;S0={'off':S['off'],'var':dict(S.get('var') or {})} # local differences: high, low, number of days behind them
    for d in sorted(S['day']):
        if now<day(d)*24+39:continue
        x=S['day'].pop(d);c=un(x['n']);ok=c>=7;H,L=un(x['hi'],np.int16)/10.,un(x['lo'],np.int16)/10.;rok=(un(x['rn'])>=20)&(P.reg<2);wet=un(x['r'],np.float32)>=1
        if 'g' in x:q=(un(x['gn'])>=20)&(P.reg<2);rok,wet=(q,un(x['g'],np.float32)>=1) if q.sum()>=100 else (rok,wet)
        try:import longfix as LF;PN=LF.at_points(P,H0+dt.timedelta(days=day(d)))
        except Exception as e:PN=None;say('NOTE longfix in the checks:',repr(e)[:120])
        if ok.sum()<200:say('NOTE day',d,'has only',int(ok.sum()),'stations, not used');continue
        S['days']+=1;E=[]
        for f in S['pend']:
            b=f['d'].pop(d,None)
            if b is None:continue
            hi,lo,hs,ls,pw=un(b).reshape(5,n).astype(float);hi,lo,hs,ls,pw=hi/2,lo/2,np.maximum(hs/10,.3),np.maximum(ls/10,.3),pw/100;ld=f['days'].index(d)+1;k+=1;eh,el=H-hi,L-lo
            if ld<=2:E.append((ld,eh,el))
            use=ok&(off[2]>=(1 if ld<=2 else 2));ah,al=eh-off[0],el-off[1];XH=None
            if PN:
                try:st=LF.steady(S0,*PN);q=LF.hilo(ld,[hi,lo,hs,ls],*PN,S0);z=off[2]/(off[2]+1.5);XH,XL=H-q[0]-off[0]*z+st[0],L-q[1]-off[1]*z+st[1] # as the card shows it at a station
                except Exception as e:say('NOTE longfix in the checks:',repr(e)[:120])
            use&=(np.abs(ah)<30)&(np.abs(al)<30)
            for g in range(5):
                m=use&(P.reg==g)
                if m.sum()>=12:
                    zh,zl=np.abs(ah[m])/hs[m],np.abs(al[m])/ls[m];v=[1,ah[m].mean(),al[m].mean(),np.abs(ah[m]).mean(),np.abs(al[m]).mean(),(np.minimum(zh,4)**2).mean()/2+(np.minimum(zl,4)**2).mean()/2,((zh<BAND).mean()+(zl<BAND).mean())/2];q=S['sum'].setdefault(str(g),{});a=q.get(str(ld),[0]*7);q[str(ld)]=[round(float(i*FADE+j),4) for i,j in zip(a,v)]
                    if XH is not None: # size of the miss against the spread, for the bands
                        v=[1,(np.minimum(np.abs(XH[m]),12)**2).mean(),(hs[m]**2).mean(),(np.minimum(np.abs(XL[m]),12)**2).mean(),(ls[m]**2).mean()];q=S.setdefault('var',{}).setdefault(str(g),{});a=q.get(str(ld),[0]*5);q[str(ld)]=[round(float(i*FADE+j),4) for i,j in zip(a,v)]
                m=rok&(P.reg==g)
                if PN and m.sum()>=40:pc=LF.rain(ld,pw,*PN);v=[1,pc[m].mean(),wet[m].mean(),((pc[m]-wet[m])**2).mean()];q=S.setdefault('wet2',{}).setdefault(str(g),{});a=q.get(str(ld),[0]*4);q[str(ld)]=[round(float(i*FADE+j),4) for i,j in zip(a,v)]
                if m.sum()>=40:v=[1,pw[m].mean(),wet[m].mean(),((pw[m]-wet[m])**2).mean()];q=S['rain'].setdefault(str(g),{});a=q.get(str(ld),[0]*4);q[str(ld)]=[round(float(i*FADE+j),4) for i,j in zip(a,v)]
            m=rok
            if m.sum()>=80 and ld>=3:
                B=S['rain'].setdefault('bins',[[0,0,0] for _ in range(5)])
                for i in range(5):y=m&(pw>=i/5)&(pw<(i+1)/5+(i==4));B[i]=[round(B[i][0]+int(y.sum()),1),round(B[i][1]+float(pw[y].sum()),2),round(B[i][2]+int(wet[y].sum()),1)]
        if E:
            E.sort(key=lambda e:e[0]);eh,el=E[0][1:];a=np.maximum(.12,1/(off[2]+1));m=ok&(np.abs(eh)<20)&(np.abs(el)<20);off[0][m]+=a[m]*(eh-off[0])[m];off[1][m]+=a[m]*(el-off[1])[m];off[2][m]+=1
    S['off']=[[round(float(v),2) for v in r] for r in off];S['pend']=[f for f in S['pend'] if f['d'] or f['p']];return k
def maps(S,D,say=print): # the pressure map of the main run against Opus's own newest map, and a picture of what really happened
    r=int(round(hr(D['run'])));P=picture(D['P'][2]);P=P.reshape(180,P.shape[0]//180,360,P.shape[1]//360).mean((1,3))/255*130+935;t=grid5(P);w=np.cos(np.radians(72.5-5*np.arange(10)))[:,None]*np.ones(72);k=0;rms=lambda a:float(np.sqrt((a*a*w).sum()/w.sum()))
    for f in S['pend']:
        for h in list(f['p']):
            if h=='0' or int(h)>r:continue
            b=f['p'].pop(h)
            if int(h)!=r:continue
            x=un(b).reshape(10,72)/2+1000;y=un(f['p']['0']).reshape(10,72)/2+1000 if '0' in f['p'] else x*0+t.mean();ld=str(int(round((r-f['r'])/24)));a=S['map'].get(ld,[0,0,0]);S['map'][ld]=[round(i*FADE+j,3) for i,j in zip(a,(1,rms(x-t),rms(y-t)))];k+=1
        if set(f['p'])<={'0'}:f['p']={}
    if r%12==0:
        import cv2
        if D['R'][3] and D['R'][4]: # rain of the next 12 hours from the first hours of this forecast, used once the map for that time exists
            u=lambda s:(lambda a:np.where(a<5,0,.036*np.exp(np.log(300)*a/255)))(picture(s));m=(u(D['R'][3])+u(D['R'][4]))/2;S['r12'][str(r+12)]=J(np.where(m>.036,np.maximum(np.log(np.maximum(m,.036)/.036)/np.log(300)*255,8),0),62)
        half=lambda s:(lambda a:a.reshape(180,a.shape[0]//180,360,a.shape[1]//360).mean((1,3)))(picture(s));o={'v':(H0+dt.timedelta(hours=r)).strftime('%Y-%m-%dT%H:%M:%SZ')};[o.__setitem__(n,J(half(D[n][2]),q)) for n,q in(('T',70),('U',66),('P',84)) if D[n][2]]
        if str(r) in S['r12']:o['R']=S['r12'][str(r)]
        json.dump(o,open(W+'out/seen.json','w'))
    S['r12']={h:x for h,x in S['r12'].items() if int(h)>=r-3};return k
def J(a,q):
    import cv2
    return 'data:image/jpeg;base64,'+base64.b64encode(cv2.imencode('.jpg',np.clip(np.rint(a),0,255).astype(np.uint8),[cv2.IMWRITE_JPEG_QUALITY,q])[1]).decode()
def near(q,n,m): # sums of the days ahead around n, so that one odd week does not steer a single day
    a=np.zeros(m)
    for k,w in((n-2,.4),(n-1,.8),(n,1),(n+1,.8),(n+2,.4)):
        if str(k) in q:a+=w*np.array(q[str(k)],float)
    return a
def rules(S,n): # for n days ahead: what to add to the high and low, factor on the bands, factor on the odds of a wet day, each for the 5 regions
    b=np.zeros((2,5));f=np.ones(5);o=np.ones(5)
    for g in range(5):
        a=near(S['sum'].get(str(g),{}),n,7)
        if n>=3 and a[0]>0:b[:,g]=np.clip(a[1:3]/a[0]*a[0]/(a[0]+5),-4,4)
        if a[0]>0:v=a[5]/a[0]-(b[:,g]**2).mean()*0;f[g]=np.clip(np.sqrt((a[0]*v+5)/(a[0]+5)),.7,1.7)
    a=sum(near(S['rain'].get(str(g),{}),n,4) for g in(0,1)) # only US radar knows the rain: the same factor for all
    if a[0]>0:p,w=np.clip(a[1]/a[0],.03,.97),np.clip(a[2]/a[0],.03,.97);o[:]=np.clip(np.exp(np.log(w/(1-w)*(1-p)/p)*a[0]/(a[0]+10)),.4,2.5)
    return b,f,o
def soft(la,lo): # share of each region at a place, without hard edges
    c=lambda x,w:np.clip(.5+x/w,0,1);u=c(la-24.4,6)*c(50-la,6)*c(lo+126,8)*c(-66-lo,8);e=c(lo+100,14);t=(1-c(np.abs(la)-20,8))*(1-u);q=1-u-t;return np.stack([u*e,u*(1-e),np.where(la>0,q,0),t,np.where(la>0,0,q)])
def fix(S,n,hi,lo,sh,sl,pw):
    lo_,la_=np.meshgrid(-179.5+np.arange(360),89.5-np.arange(180));w=soft(la_,lo_);b,f,o=rules(S,n);m=lambda v:np.tensordot(v,w,1);k=m(f);x=np.clip(pw,.01,.99);x=x/(1-x)*m(o);hi=hi+m(b[0]);lo=lo+m(b[1]);d=np.maximum(lo+.5-hi,0)/2;return hi+d,lo-d,sh*k,sl*k,x/(1+x)
def add(S,P,O,raw,p0,pm): # raw: {date: (hi,lo,hs,ls,wet)} as maps before any correction; p0: pressure map at the start; pm: {hour: pressure map}
    c=lambda x,m,f:np.clip(np.rint((x-m)*f),-127,127).astype(np.int8);z=(P.zh-P.el)*.0062;id=O['made'][:16].translate(str.maketrans('','','-:T'));S['pend']=[f for f in S['pend'] if f['id']!=id]
    S['pend'].append({'id':id,'r':int(round(hr(O['run']))),'days':list(raw),'d':{d:b64(np.stack([c(P.at(h)+z,0,2),c(P.at(l)+z,0,2),c(P.at(a),0,10),c(P.at(b),0,10),c(P.at(w),0,100)])) for d,(h,l,a,b,w) in raw.items()},'p':{**({'0':b64(c(grid5(p0),1000,2))} if p0 is not None else {}),**{str(h):b64(c(grid5(x),1000,2)) for h,x in pm.items()}}});S['pend']=S['pend'][-36:];return id
def table(S): # for the pages
    r=lambda a,i:round(a[i]/a[0],2);o={'days':S['days'],'wait':len(S['pend']),'reg':{}}
    for g,q in S['sum'].items():o['reg'][g]={n:{'hi':r(a,3),'lo':r(a,4),'bh':r(a,1),'bl':r(a,2),'in':r(a,6),'n':round(a[0],1)} for n,a in q.items()}
    o['wet']={g:{n:{'p':r(a,1),'o':r(a,2),'n':round(a[0],1)} for n,a in q.items()} for g,q in S['rain'].items() if g!='bins'};o['bins']=S['rain'].get('bins');o['map']={n:{'e':r(a,1),'same':r(a,2),'n':round(a[0],1)} for n,a in S['map'].items()};return o
def check():
    F=W+'out/state.json';s=json.load(open(F));P=Points();old=json.load(open(W+'state.json'));S=get(old);merge(S);measured(P,S,s);k=judge(P,S,hr(s['ta']));m=maps(S,pages());s['long']=S;json.dump(s,open(F,'w'),separators=(',',':'));T=table(S);f=W+'out/score.json'
    if os.path.exists(f):d=json.load(open(f));d['long']=T;json.dump(d,open(f,'w'))
    print('OK two-week checks:',k,'days and',m,'maps compared, days so far',S['days'],'| open',sorted(S['day']),'| waiting',len(S['pend']),'(%d KB)'%(len(json.dumps(S))//1024),'| map',T['map'])
if __name__=='__main__':check()
