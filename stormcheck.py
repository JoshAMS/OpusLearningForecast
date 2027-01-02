"""The storm boxes afterwards: what each one said, what the radar then saw, and how far apart the two were. All of it stays in the library on GitHub (branch "reports", folder storms).
keep(): the box that has just run, small enough to keep every one (hourly maps of cells of 3 miles; super box 1 mile). Boxes with strong storms are kept in full too.
verify(): a box whose hours are over is held against the Weather Service's radar system (MRMS): echoes, turning in the clouds, hail size, rain; and against OLF-Rapid's rain of the same hour in the same place.
picked(): what every hour's choice was, quiet hours too. missed(): strong storms anywhere in the country, in a box or not.
reports(): the storm reports of the Storm Prediction Center, and how many of them fell into a box that was running. summary(): what keeps coming back, over many boxes."""
import json,lzma,base64,os,re,urllib.request,datetime as dt,numpy as np
H0=dt.datetime(1970,1,1);T2=lambda s:(dt.datetime.strptime(s[:19],'%Y-%m-%dT%H:%M:%S')-H0).total_seconds()/3600;day=lambda h:(H0+dt.timedelta(hours=float(h)))
FK=['E','R','U','I','G'];SEE=['E','R','ML','LL','I'] # box: echo dBZ, rain mm/h, turning m2/s2, hail mm, gust m/s. Radar: echo, rain, turning 3-6 km up and 0-2 km up (1/1000 per s), hail mm
KF={'E':.4,'R':None,'U':.2,'I':1,'G':1,'ML':5,'LL':5} # steps: 2.5 dBZ, 5 m2/s2, 1 mm, 1 m/s, 0.2/1000 s; rain in steps of a fifth
def code(k,a):return (np.where(a>=.1,np.clip(np.rint(4*np.log2(np.maximum(a,.1)/.1)+1),1,255),0) if k=='R' else np.clip(np.rint(a*KF[k]),0,255)).astype(np.uint8)
def real(k,b):b=b.astype(float);return np.where(b>0,.1*2**((b-1)/4),0) if k=='R' else b/KF[k]
def pk(head,F):h=json.dumps(head).encode();return lzma.compress(len(h).to_bytes(4,'little')+h+b''.join(F[k].tobytes() for k in head['f']),preset=9)
def unpk(b):b=lzma.decompress(b);n=int.from_bytes(b[:4],'little');h=json.loads(b[4:4+n]);p=4+n;s=(len(h['h']),h['H'],h['W']);z=int(np.prod(s));return h,{k:real(k,np.frombuffer(b,np.uint8,z,p+i*z).reshape(s)) for i,k in enumerate(h['f'])}
def jpg(u):import cv2;return cv2.imdecode(np.frombuffer(base64.b64decode(u.split(',',1)[1]),np.uint8),0).astype(np.float32)
def keep(W,kind): # kind: box or super -> {name in the library: bytes}
    f=W+'out/%s.json'%kind
    if not os.path.exists(f):return {}
    t=open(f).read();D=json.loads(t);import cv2;H,Wd=D['H']//2,D['W']//2;hs=D['h'];tt=np.array(D['t']);A=cv2.resize(cv2.resize(jpg(D['A']),(D['W'],D['H'])),(Wd,H))>200
    big=lambda a:a.reshape(H,2,Wd,2).max((1,3));avg=lambda a:a.reshape(H,2,Wd,2).mean((1,3));up=lambda a:a if a.shape==(D['H'],D['W']) else cv2.resize(a,(D['W'],D['H']),interpolation=cv2.INTER_LINEAR);full=lambda u:up(jpg(u))
    E=[full(u)/3.1 for u in D['E']];F={'E':[big(np.max([e for e,x in zip(E,tt) if h-1+1e-3<x<=h+1e-3],0)) for h in hs],'R':[avg((lambda x:np.where(x<5,0,.1*np.exp(np.log(2000)*x/255)))(full(u))) for u in D['R']],'U':[big(full(u)*2) for u in D['U']],'I':[big(full(u)*.4) for u in D['I']],'G':[big(full(u)*.25) for u in D['G']]}
    low={'E':8,'R':.1,'U':12,'I':2,'G':3};F={k:np.stack([code(k,np.where((a>=low[k])&A,a,0)) for a in v]) for k,v in F.items()};T=int(round(T2(D['t0'])));n=day(T).strftime('%Y-%m-%d/%H')+('s' if kind=='super' else '')
    o={'storms/said/%s.xz'%n:pk(dict(kind=kind,T=T,made=D['made'],box=D['box'],H=H,W=Wd,h=hs,f=FK,mi=D['mi']*2,pick=D['pick'],max=D['max']),F)};m=D['max']
    if m['rot']>=300 or m['hail']>=25 or m.get('spin',0)>=.018:o['storms/full/%s.xz'%n]=lzma.compress(t.encode(),preset=9)
    return o
def pic(prod,t,cache,tol): # as echo.pic, also for the maps with cells half as wide (the stronger of each four)
    import echo,eccodes as E,gzip
    if 'Rotation' not in prod:return echo.pic(prod,t,cache,tol)
    N=echo.names(prod);k=[x for x in N if -tol*60<=(x-t).total_seconds()<=60]
    if not k:raise LookupError('no %s near %s'%(prod,t.strftime('%H:%M')))
    h=E.codes_new_from_message(gzip.decompress(urllib.request.urlopen(echo.U%prod+N[max(k)],timeout=60).read()))
    try:v=E.codes_get_array(h,'values',ktype=np.float32)
    except Exception:v=E.codes_get_array(h,'values')
    E.codes_release(h);v=v.reshape(7000,14000);return np.maximum(np.maximum(v[::2,::2],v[1::2,::2]),np.maximum(v[::2,1::2],v[1::2,1::2])).astype(np.float32)
def rainmap(p,t): # rain of the hour up to t. Radar alone sees less than half of it at the mountains of the West (30 Dec 2026: 12 boxes): the maps corrected with rain gauges come first
    for n in('MultiSensor_QPE_01H_Pass2','MultiSensor_QPE_01H_Pass1','RadarOnly_QPE_01H'):
        try:return p(n,t)
        except Exception as e:x=e
    raise x
def strongest(p,t): # strongest echo of the hour up to t. The box looks every minute, so the radar has to be looked at all hour long too: four pictures an hour miss a third of the places over 35 dBZ and more than half of those over 50 (1 Jan 2027)
    try:return p('CREF_1HR_MAX',t)
    except Exception:return np.max([p('MergedReflectivityQCComposite',t-dt.timedelta(minutes=q),6) for q in(0,15,30,45)],0)
def seen(h,cache): # what the radar saw in the hours of a box, on its grid
    from scipy.ndimage import maximum_filter,uniform_filter;os.makedirs(cache,exist_ok=True)
    b=h['box'];la=b[3]-(np.arange(h['H'])+.5)*(b[3]-b[1])/h['H'];lo=b[0]+(np.arange(h['W'])+.5)*(b[2]-b[0])/h['W'];j0,j1=max(int((55-b[3])*100)-8,0),min(int((55-b[1])*100)+8,3500);i0,i1=max(int((b[0]+130)*100)-8,0),min(int((b[2]+130)*100)+8,7000)
    J=np.clip(np.rint((55-la)*100-.5).astype(int)-j0,0,j1-j0-1);I=np.clip(np.rint((lo+130)*100-.5).astype(int)-i0,0,i1-i0-1);sy,sx=max(int(round((b[3]-b[1])/h['H']*100)),1),max(int(round((b[2]-b[0])/h['W']*100)),1);cut=lambda a:a[j0:j1,i0:i1]
    top=lambda a:maximum_filter(np.maximum(cut(a),0),(sy,sx))[np.ix_(J,I)];mean=lambda a:uniform_filter(np.maximum(cut(a),0),(sy,sx))[np.ix_(J,I)];F={k:[] for k in SEE};ok=[]
    for x in h['h']:
        t=day(h['T']+x);p=lambda n,t,tol=12:pic(n,t,cache,tol);F['E'].append(top(strongest(p,t)));F['R'].append(mean(rainmap(p,t)));F['ML'].append(top(p('RotationTrackML60min',t))*1);F['LL'].append(top(p('RotationTrack60min',t))*1);F['I'].append(top(p('MESH_Max_60min',t)));ok.append(mean((p('RadarQualityIndex',t)>=.6)*1.)>.5) # below .6 mountains hide too much: rain in the gauge, none on the radar
    return {k:np.stack(v) for k,v in F.items()},np.stack(ok)
def rapidrain(git,h): # OLF-Rapid's rain of the same start hour, if its run is still in the copy on GitHub -> (hours, y, x)
    git('fetch','-q','--depth','1','--filter=blob:none','origin','+refs/heads/runs:refs/remotes/origin/runs');rd=lambda n:json.loads(git('cat-file','blob','refs/remotes/origin/runs:'+n));b=h['box'];la=b[3]-(np.arange(h['H'])+.5)*(b[3]-b[1])/h['H'];lo=b[0]+(np.arange(h['W'])+.5)*(b[2]-b[0])/h['W'];LO,LA=np.meshgrid(lo,la);import cv2;S=np.zeros((len(h['h']),h['H'],h['W']));V=np.zeros((h['H'],h['W']))
    for a in 'wme':
        q=[x for x in rd('data/us/rmeta_%s.json'%a).get('hist') or [] if abs(T2(x['t0'])-h['T'])<.1]
        if not q:return None
        D=json.loads(''.join(rd('data/arch/%s_%d.json'%(q[0]['id'],i))['s'] for i in range(q[0]['parts'])));B=D['box'];x0,x1=[B[0]+D[k]*(B[2]-B[0])/D['W'] for k in('x0','x1')];X=(LO-x0)/(x1-x0);Y=(B[3]-LA)/(B[3]-B[1]);g=lambda im:cv2.remap(im,(X*im.shape[1]-.5).astype(np.float32),(Y*im.shape[0]-.5).astype(np.float32),cv2.INTER_LINEAR,borderMode=cv2.BORDER_CONSTANT,borderValue=0);w=g(jpg(D['A']))/255;V+=w
        for n,x in enumerate(h['h']):r=g(jpg(D['R'][int(x)]));S[n]+=w*np.where(r<5,0,.036*np.exp(np.log(3000)*r/255))
    return S/np.maximum(V,.01)
LEV={'E35':('E','E',35,35),'E50':('E','E',50,50),'R1':('R','R',1,1),'R10':('R','R',10,10),'turn':('U','ML',75,6),'strong turn':('U','ML',150,10),'hail':('I','I',10,10),'big hail':('I','I',25,25)}
def onto(F,h,b): # maps of box h on the grid of box b
    import cv2;la=b['box'][3]-(np.arange(b['H'])+.5)*(b['box'][3]-b['box'][1])/b['H'];lo=b['box'][0]+(np.arange(b['W'])+.5)*(b['box'][2]-b['box'][0])/b['W'];LO,LA=np.meshgrid(lo,la);X=(LO-h['box'][0])/(h['box'][2]-h['box'][0])*h['W']-.5;Y=(h['box'][3]-LA)/(h['box'][3]-h['box'][1])*h['H']-.5
    return [cv2.remap(np.asarray(f,np.float32),X.astype(np.float32),Y.astype(np.float32),cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE) for f in F]
def compare(h,F,S,ok,R=None): # R: rain of other runs at the same place and time, by name
    from scipy.ndimage import uniform_filter;n=max(int(round(30/h['mi'])),3);o=[];fss=lambda a,b:(lambda p,q:1-((p-q)**2).mean()/max((p*p+q*q).mean(),1e-9))(uniform_filter(a*1.,n),uniform_filter(b*1.,n)) # match of the amounts of storm within 30 miles: 1 perfect
    for i,x in enumerate(h['h']):
        r={'h':x,'seen':round(float(ok[i].mean()),2)}
        for k,(a,b,u,v) in LEV.items():
            p,q=(F[a][i]>=u)&ok[i],(S[b][i]>=v)&ok[i];r[k]=[int(p.sum()),int(q.sum())]+([round(fss(p,q),3)] if p.any() or q.any() else [])
        for nm,Q in (R or {}).items():
            for k,v in((nm+' R1',1),(nm+' R10',10)):p,q=(np.nan_to_num(Q[i])>=v)&ok[i],(S['R'][i]>=v)&ok[i];r[k]=[int(p.sum()),int(q.sum())]+([round(fss(p,q),3)] if p.any() or q.any() else [])
        f=lambda z:uniform_filter(np.clip(z-20,0,35)*ok[i],3);a,b=f(F['E'][i]),f(S['E'][i])
        if (a>8).sum()>30 and (b>8).sum()>30: # by how much the storms would have to be moved to lie best on what was seen: miles to the east and to the north
            A=np.fft.rfft2(a-a.mean());B=np.fft.rfft2(b-b.mean());c=np.fft.irfft2(B*np.conj(A),a.shape);m=int(round(75/h['mi']));c=np.roll(c,(m,m),(0,1))[:2*m+1,:2*m+1];j,k=np.unravel_index(c.argmax(),c.shape);nb=np.sqrt((a-a.mean()).std()*1.)*1;r['shift']=[round(float((k-m)*h['mi'])),round(float((m-j)*h['mi'])),round(float(c[j,k]/max(np.sqrt(((a-a.mean())**2).sum()*((b-b.mean())**2).sum()),1e-9)),2),round(float(c[m,m]/max(np.sqrt(((a-a.mean())**2).sum()*((b-b.mean())**2).sum()),1e-9)),2)]
        r['top']=[round(float(F['E'][i].max())),round(float(S['E'][i].max())),round(float(F['U'][i].max())),round(float(S['ML'][i].max()),1),round(float(S['LL'][i].max()),1),round(float(F['I'][i].max())),round(float(S['I'][i].max())),round(float(F['G'][i].max()),1)];o.append(r)
    return o
def verify(g,W,most=6): # g: github.py. The boxes whose hours are over and that nobody has checked. The radar pictures stay on the server for about a day
    have=set(g.git('ls-tree','-r','--name-only',g.libref()).split());now=(dt.datetime.now(dt.timezone.utc).replace(tzinfo=None)-H0).total_seconds()/3600;rec=[];raw={};k=0
    for n in sorted(have):
        if not n.startswith('storms/said/') or n.replace('said','seen') in have or k>=most:continue
        t=dt.datetime.strptime(n[12:25],'%Y-%m-%d/%H');T=(t-H0).total_seconds()/3600
        if not now-22<T<now-1.5:continue
        h,F=unpk(g.libget(n))
        if T+h['h'][-1]+.35>now:continue
        try:S,ok=seen(h,W+'dl/mrms')
        except Exception as e:print('NOTE storm box of %s not checked:'%n[12:25],repr(e)[:160]);continue
        R={}
        try:
            q=rapidrain(g.git,h)
            if q is not None:R['rapid']=q
        except Exception as e:print('NOTE no rain of Rapid beside it:',repr(e)[:120])
        if h['kind']=='super' and n.replace('s.xz','.xz') in have: # is half a mile better than the storm box it lies in?
            hb,Fb=unpk(g.libget(n.replace('s.xz','.xz')));R['box']=onto([Fb['R'][hb['h'].index(x)] for x in h['h']],hb,h)
        c=compare(h,F,S,ok,R);k+=1;raw[n.replace('said','seen')]=pk({**{q:h[q] for q in('kind','T','box','H','W','h','mi')},'f':SEE},{q:np.stack([code(q,a) for a in v]) for q,v in S.items()});rec.append({'id':t.strftime('%Y%m%d%H')+('s' if n.endswith('s.xz') else ''),'kind':h['kind'],'T':h['T'],'box':h['box'],'mi':h['mi'],'max':h['max'],'why':h['pick'].get('why'),'c':c})
        print('STORM BOX %s checked: '%n[12:25]+' | '.join('+%d h echoes over 35: %d said, %d seen, match %s; rain match %s (Rapid %s)'%(x['h'],*x['E35'][:2],(x['E35']+['-'])[2],(x['R1']+['-'])[2],(x.get('rapid R1',[0,0,'-'])+['-'])[2]) for x in c))
        for f in __import__('glob').glob(W+'dl/mrms/*'):os.remove(f)
    if raw:g.library(more={'storms/checks':rec},raw=raw)
    return rec
def picked(W): # the hour's choice, also of quiet hours: how much storm was expected, where, and why
    p=json.load(open(W+'out/box_pick.json'));return [{'id':day(p['T']).strftime('%Y%m%d%H'),**p}]
def missed(g,W,most=6): # hour by hour over the whole country: strong storms (echoes of 50 dBZ and more, hail) and how many of them lay in a box that was running
    from scipy.ndimage import uniform_filter
    have=set(g.git('ls-tree','-r','--name-only',g.libref()).split());now=int((dt.datetime.now(dt.timezone.utc).replace(tzinfo=None)-H0).total_seconds()/3600-.2);ds={day(now-k).strftime('%Y-%m-%d') for k in range(24)};old=set();P={};B=[]
    for d in ds:
        for F,o in(('where',None),('picks',P)):
            n='storms/%s/%s.xz'%(F,d)
            if n in have:
                for r in map(json.loads,lzma.decompress(g.libget(n)).decode().splitlines()):
                    if o is None:old.add(r['id'])
                    else:o[r['T']]=r
        for x in have:
            if x.startswith('storms/said/'+d) and not x.endswith('s.xz'):B.append(unpk(g.libget(x))[0])
    if not P:return [] # nothing to compare with yet
    rec=[];c=W+'dl/mrms';os.makedirs(c,exist_ok=True)
    for t in range(max(now-most+1,min(P)+1),now+1):
        i=day(t).strftime('%Y%m%d%H')
        if i in old:continue
        try:Z=np.maximum(pic('MergedReflectivityQCComposite',day(t),c,6),pic('MergedReflectivityQCComposite',day(t-.5),c,6));H=pic('MESH_Max_60min',day(t),c,12)
        except Exception as e:print('NOTE no storm map of',i,repr(e)[:80]);continue
        q=lambda a:a.reshape(350,10,700,10).max((1,3));z,h=q(Z),q(H);la=55-(np.arange(350)+.5)*.1;lo=-130+(np.arange(700)+.5)*.1;I=np.zeros((350,700),bool)
        for b in B:
            if b['T']<t<=b['T']+6:I|=((la>b['box'][1])&(la<b['box'][3]))[:,None]&((lo>b['box'][0])&(lo<b['box'][2]))[None]
        S=(z>=50)&(h>=5);r={'id':i,'T':t,'storm':[int(S.sum()),int((S&I).sum())],'hail':[int((h>=10).sum()),int(((h>=10)&I).sum())],'big hail':[int((h>=25).sum()),int(((h>=25)&I).sum())],'score':(P.get(t-1) or {}).get('score'),'go':(P.get(t-1) or {}).get('go')};o=uniform_filter((S&~I)*1.,(31,37)) # cells of 6 miles
        if (S&~I).sum()>=5:j,k=np.unravel_index(o.argmax(),o.shape);r['out']=[round(float(la[j]),1),round(float(lo[k]),1),int(round(o[j,k]*31*37)),round(float(h[max(j-15,0):j+16,max(k-18,0):k+19].max()))];print('STORMS OUTSIDE A BOX %s: %d places of 6 miles around %.1fN %.1fW, hail up to %d mm'%(i,r['out'][2],r['out'][0],-r['out'][1],r['out'][3]))
        rec.append(r);[os.remove(c+'/'+f) for f in os.listdir(c)]
    if rec:g.library(more={'storms/where':rec})
    return rec
def reports(g,W): # storm reports of the last three finished days (12 to 12 UTC), and whether a box was running where they came from
    now=dt.datetime.now(dt.timezone.utc).replace(tzinfo=None);have=set(g.git('ls-tree','-r','--name-only',g.libref()).split());raw={}
    for b in(1,2,3):
        d=(now-dt.timedelta(hours=14)).date()-dt.timedelta(days=b);n='storms/reports/%s.xz'%d
        if n in have:continue
        try:t=urllib.request.urlopen('https://www.spc.noaa.gov/climo/reports/%s_rpts_filtered.csv'%d.strftime('%y%m%d'),timeout=40).read().decode('latin1')
        except Exception as e:print('NOTE no storm reports of %s:'%d,repr(e)[:80]);continue
        L=[];kind=None
        for l in t.splitlines():
            c=l.split(',')
            if c[0]=='Time':kind=c[1];continue
            try:m=int(c[0][:2])*60+int(c[0][2:]);q=(dt.datetime(d.year,d.month,d.day)-H0).total_seconds()/3600+m/60+(24 if m<720 else 0);L.append({'t':round(q,2),'kind':{'F_Scale':'tornado','Speed':'wind','Size':'hail'}[kind],'size':c[1],'la':float(c[5]),'lo':float(c[6]),'where':','.join(c[2:5])})
            except Exception:continue
        B=[]
        for x in have:
            if x.startswith('storms/said/') and not x.endswith('s.xz') and 0<=(dt.date(*map(int,x[12:22].split('-')))-d).days<=1:h,_=unpk(g.libget(x));B.append(h)
        for r in L:r['box']=[int(r['t']-h['T']+1) for h in B if h['T']<r['t']<=h['T']+6 and h['box'][0]<r['lo']<h['box'][2] and h['box'][1]<r['la']<h['box'][3]]
        raw[n]=lzma.compress('\n'.join(json.dumps(r) for r in L).encode());print('STORM REPORTS %s: %d, %d of them in a box that was running'%(d,len(L),sum(bool(r['box']) for r in L)))
    if raw:g.library(raw=raw)
def summary(C): # C: records of storms/checks -> lines: for each hour ahead how much storm was said against seen, and how well it matched
    o=[]
    for kind in('box','super'):
        q=[c for c in C if c['kind']==kind]
        for h in sorted({x['h'] for c in q for x in c['c']}):
            X=[x for c in q for x in c['c'] if x['h']==h];t=[]
            for k in list(LEV)+['rapid R1','rapid R10','box R1','box R10']:
                Y=[x[k] for x in X if k in x];a,b=sum(y[0] for y in Y),sum(y[1] for y in Y);m=[y[2] for y in Y if len(y)>2]
                if b>50 or a>50:t.append('%s %.2f/%.2f'%(k,a/max(b,1),np.mean(m) if m else 0))
            s=[x['shift'] for x in X if 'shift' in x and x['shift'][2]>.3];o.append('%s +%d h (%d boxes): said/seen and match: %s%s'%(kind,h,len(X),', '.join(t),' | storms should lie %+.0f mi east, %+.0f mi north'%(np.mean([z[0] for z in s]),np.mean([z[1] for z in s])) if len(s)>2 else ''))
    return o
