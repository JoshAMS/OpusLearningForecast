"""OLF-Rapid: the lower 48 at 3 miles for 24 hours, every hour. The country is worked out in strips (us.AREAS), one machine each. Every run starts from the 3-mile state the run before it
left behind, takes in the reports and the radar of the last two hours, and learns from how far off its earlier forecasts were.
AREA=w|m|e python3 rapid.py run : needs edges.json (from the last long run) and, if there are any, rstate_AREA.json and rmem_AREA.json. Writes out/."""
import os,io,sys,json,base64,struct,time,lzma,datetime as dt
if __name__=='__main__':os.environ.setdefault('AREA','m')
if __name__=='__main__':os.environ['USRES']='3';os.environ.setdefault('CORE',os.path.abspath(__file__)) # the world model itself is not needed here, only its grid
os.environ.setdefault('OCRES','255')
import numpy as np,cv2
W=os.path.dirname(os.path.abspath(__file__))+'/';H0=dt.datetime(1970,1,1);iso=lambda h:(H0+dt.timedelta(hours=float(h))).strftime('%Y-%m-%dT%H:%M:%SZ');hr=lambda s:(dt.datetime.strptime(s[:19],'%Y-%m-%dT%H:%M:%S')-H0).total_seconds()/3600
# ---- fields as small pictures: a coarse part kept exactly, and what is left as a photo with its own scale ----
def enc(X,q=82,c=16,least=0.): # X: layers of one kind, one below the other in one photo
    X=np.asarray(X,np.float32);X=X[None] if X.ndim==2 else X;n,h,w=X.shape;H,V=-(-h//c),-(-w//c);M=[];R=[];hd=b''
    for a in X:p=cv2.copyMakeBorder(a,0,H*c-h,0,V*c-w,cv2.BORDER_REPLICATE);m=cv2.resize(p,(V,H),interpolation=cv2.INTER_AREA);lo,hi=float(m.min()),float(m.max());st=max((hi-lo)/4000,1e-12);k=np.rint((m-lo)/st).astype(np.uint16);r=p-cv2.resize(k.astype(np.float32)*st+lo,(V*c,H*c),interpolation=cv2.INTER_LINEAR);s=max(float(np.abs(r).max())/127,least,1e-12);M.append(k);R.append(np.clip(np.rint(r/s)+128,0,255).astype(np.uint8));hd+=struct.pack('<fff',lo,st,s)
    b=cv2.imencode('.jpg',np.concatenate(R),[cv2.IMWRITE_JPEG_QUALITY,q])[1].tobytes();d=lzma.compress(np.diff(np.concatenate(M),axis=1,prepend=np.uint16(0)).astype('<u2').tobytes());return struct.pack('<HHHHII',n,h,w,c,len(d),len(b))+hd+d+b
def dec(B,o):
    n,h,w,c,ld,lb=struct.unpack_from('<HHHHII',B,o);o+=16;S=np.frombuffer(B,'<f4',3*n,o).reshape(n,3);o+=12*n;H,V=-(-h//c),-(-w//c);K=np.cumsum(np.frombuffer(lzma.decompress(B[o:o+ld]),'<u2').reshape(n*H,V),axis=1,dtype=np.uint16).reshape(n,H,V);o+=ld;r=cv2.imdecode(np.frombuffer(B,np.uint8,lb,o),0).reshape(n,H*c,V*c)
    return np.stack([(cv2.resize(K[i].astype(np.float32)*S[i,1]+S[i,0],(V*c,H*c),interpolation=cv2.INTER_LINEAR)+(r[i].astype(np.float32)-128)*S[i,2])[:h,:w] for i in range(n)]),o+lb
LQ=np.log(1e4) # cloud, rain and snow: from a millionth to a hundredth, on a log scale
wet=lambda x:np.where(x>1.2e-6,20+235*np.clip(np.log(np.maximum(x,1e-6)/1e-6)/LQ,0,1),0).astype(np.uint8);unwet=lambda v:np.where(v>17,1e-6*np.exp((np.maximum(v.astype(np.float32),20)-20)/235*LQ),0)
def encw(X,q=60):b=cv2.imencode('.jpg',np.concatenate([wet(x) for x in X]),[cv2.IMWRITE_JPEG_QUALITY,q])[1].tobytes();return struct.pack('<HI',len(X),len(b))+b
def decw(B,o):n,m=struct.unpack_from('<HI',B,o);a=unwet(cv2.imdecode(np.frombuffer(B,np.uint8,m,o+6),0));return a.reshape(n,-1,a.shape[1]),o+6+m
MOV=8;NAM=['ps','Ts','Tg1','Tg2','Tg3','swe'];Q3=int(os.environ.get('Q3',72))
SMK=1e-6 # smoke: from 1 to 10,000 millionths of a gram per kg on the same scale
P2=b'\xff\xffP2';RT=287.04*280 # the pressure at the ground is kept without the mark of the mountains: a photo of the real one is wrong by several millibars there
Z6={}
def ground6(): # height of the ground at 6 miles, as the 6-mile model has it
    if not Z6:Z6['z']=np.load(io.BytesIO(b64d(open(W+'us6_fixed.b64').read())))['z'].astype(np.float32)
    return Z6['z']
def lay(S,M,zm,z6,A,B): # a state on ground of height zm -> on the ground of the 6-mile model: pressure for the new height, the air near the ground goes along with it, the air above stays where it is
    dz=z6-zm;ps=S[0];pl=lambda p:(.5*(A[1:]+A[:-1])[:,None,None]+.5*(B[1:]+B[:-1])[:,None,None]*p);p0=pl(ps);T=M[2][-1]*(p0[-1]/1e5)**.2857;pn=ps*np.exp(-9.80665*dz/(287.04*(T+.00325*-dz)));p1=pl(pn);S=S.copy();S[0]=pn;L=len(p0)
    a=np.clip((pn-p1)/1e4,0,1);k=np.clip(sum((p0[i]<=p1) for i in range(L))-1,0,L-2);x=np.log(p0);t=np.take_along_axis;x0,x1=t(x,k,0),t(x,k+1,0);f=np.clip((np.log(p1)-x0)/(x1-x0),0,1).astype(np.float32);N=[]
    for v in M:y=t(v,k,0)*(1-f)+t(v,k+1,0)*f;N.append((v+a*(y-v)).astype(np.float32))
    return S,np.stack(N)
def pack(raw,shape,L,half=False,Q3=Q3,z=None,z6=None,lev=None): # what us.c keeps -> bytes. half: at 6 miles, on the ground of the 6-mile model. z: height of the ground
    ny,nx=shape;a=np.memmap(raw,'<f4','r');n=ny*nx;f=(lambda x:x.reshape(-1,ny//2,2,nx//2,2).mean((2,4))) if half else (lambda x:x);g=lambda i,m:f(np.array(a[i*n:(i+m)*n]).reshape(m,ny,nx));S=np.stack([g(k,1)[0] for k in range(6)]);G=lambda v:g(6+v*L,L)
    if half:
        G_=G;G=lambda v:G_(v) if v>1 else (lambda x:x[:,:,::2].reshape(L,ny//2,2,nx//2).mean(2) if v==0 else x[:,::2].reshape(L,ny//2,nx//2,2).mean(3))(np.array(a[(6+v*L)*n:(6+(v+1)*L)*n]).reshape(L,ny,nx))
    if z is not None:
        z=f(z[None].astype(np.float32))[0]
        if half and z6 is not None:S,N=lay(S,np.stack([G(v) for v in range(MOV)]),z,z6,*lev);z=z6;G=lambda v:N[v]
    o=([] if z is None else [P2])+[enc(S[0],88) if z is None else enc(S[0]*np.exp(z*9.80665/RT),95,8)]+[enc(S[k],88) for k in range(1,6)]
    for v in range(MOV):x=G(v);o.append(encw(x*SMK) if v==7 else encw(x) if v>3 else enc(np.log(np.maximum(x,1e-8)) if v==3 else x,Q3,least=(.06,.06,.03,.004)[v]))
    return b''.join(o)
def unpack(B,L,z=None):
    o=0;S=[];M=[];new=B[:4]==P2;o=4 if new else 0
    for k in range(6):x,o=dec(B,o);S.append(x[0]*np.exp(-z*9.80665/RT).astype(np.float32) if new and k==0 else x[0])
    for v in range(MOV):x,o=decw(B,o) if v>3 else dec(B,o);M.append(np.exp(x) if v==3 else x/SMK if v==7 else x)
    return np.stack(S),np.stack(M)
b64d=base64.b64decode
def rim(ny,nx,a=5,b=20):e=np.minimum(np.minimum(np.arange(ny)[:,None],np.arange(ny)[::-1,None]),np.minimum(np.arange(nx),np.arange(nx)[::-1]));return np.clip((e-a)/(b-a),0,1)
def initfile(B,L,path,z=None): # -> what us.c reads with INIT
    S,M=unpack(B,L,z);w=rim(*S.shape[1:])
    with open(path,'wb') as f:
        f.write(w.astype('<f4').tobytes());f.write(S.astype('<f4').tobytes())
        for m in M:f.write(m.astype('<f4').tobytes())
# ---- the edges: the world around the United States from the last long run ----
WIN=dict(la=(18,56),lo=(-134,-58));EK=('u','v','T','q')
def win(oc):j=np.where((oc.LAT>WIN['la'][0])&(oc.LAT<WIN['la'][1]))[0];i=np.where((((oc.LON if hasattr(oc,'LON') else np.arange(oc.NLON)*360/oc.NLON)+180)%360-180>WIN['lo'][0])&((np.arange(oc.NLON)*360/oc.NLON+180)%360-180<WIN['lo'][1]))[0];return j[0],j[-1]+1,i[0],i[-1]+1
def edges(states,t0,path,made=None): # states: {hour from t0: state}, read one at a time
    import oc;a,b,c,d=win(oc);O={'v':2,'t0':iso(t0),'made':made,'h':[],'d':[]};LO_,LA_=np.meshgrid(np.arange(c,d)*360/oc.NLON,oc.LAT[a:b]);pl=np.asarray(oc.plants(LA_,LO_),np.float32)*np.ones(LA_.shape,np.float32);O['ground']=base64.b64encode(enc(np.asarray(oc.S['tdeep'],np.float32)[a:b,c:d],95,8)+enc(pl,90,8,least=.5)).decode() # warmth deep in the soil and plants of the season
    for h in sorted(states):
        s=states[h];o=[];g=lambda x:np.asarray(x,np.float32)[...,a:b,c:d]
        for k in EK:x=g(s[k]);o.append(enc(np.log(np.maximum(x,1e-8)) if k=='q' else x,72,8,least=(.12,.12,.06,.01)[EK.index(k)]))
        for k in('lnps','ts','t2'):o.append(enc(g(s[k])+(g(oc.S['zs'])/RT if k=='lnps' else 0),92,8))
        O['h'].append(int(h));O['d'].append(base64.b64encode(b''.join(o)).decode())
    try: # what the search for causes has learned about ground, snow and calm nights, as factors: Rapid tries it out
        from causes import K;u={k[1]:k[2] for k in K};O['les']={k:round(float(os.environ[k])/u[k],4) for k in USV if k in os.environ and k in u}
    except Exception as e:print('NOTE no lesson for Rapid:',repr(e)[:90])
    json.dump(O,open(path,'w'));return os.path.getsize(path)
class Edges(dict): # the same as states for us.run, hours counted from T
    def __init__(s,path,T):
        s.o=json.load(open(path));s.dh=int(round(hr(s.o['t0'])-T));super().__init__({h+s.dh:n for n,h in enumerate(s.o['h'])});s.last={}
        if s.o.get('ground'):
            import oc;from scipy.ndimage import map_coordinates;a,b,c,d=win(oc);B=b64d(s.o['ground']);x,p=dec(B,0);v,p=dec(B,p);t=oc.S['tdeep'].copy();t[a:b,c:d]=x[0];oc.S['tdeep']=t;oc.plants=lambda la,lo:map_coordinates(v[0],[np.interp(-np.asarray(la,float),-oc.LAT[a:b],np.arange(b-a)),(np.asarray(lo,float)%360)/360*oc.NLON-c],order=1,mode='nearest')
    def __getitem__(s,h):
        h=int(h)
        if h not in s.last:
            import oc
            while len(s.last)>1:s.last.pop(next(iter(s.last)))
            a,b,c,d=win(oc);B=base64.b64decode(s.o['d'][dict.__getitem__(s,h)]);o=0;S={}
            for k in EK:
                x=np.zeros((oc.L,oc.NLAT,oc.NLON),np.float32)
                x[:,a:b,c:d],o=dec(B,o)
                S[k]=np.exp(x) if k=='q' else x
            for k in('lnps','ts','t2'):x=np.zeros((oc.NLAT,oc.NLON),np.float32);x[a:b,c:d],o=dec(B,o);x[a:b,c:d]-=np.asarray(oc.S['zs'],np.float32)[a:b,c:d]/RT if k=='lnps' and s.o.get('v')==2 else 0;S[k]=x
            s.last[h]=S
        return s.last[h]
class Far(dict): # near: the edges of the last long run for the hours ahead of every Rapid run; far: the last world run's own maps (16 miles) on to day 5, for the runs that go on that long
    def __init__(s,near,far,first):
        s.n,s.f=near,far;s.o=near.o;s.from_=min([h for h in far if h>=first] or [9999]);super().__init__({**{h:0 for h in near if h<s.from_},**{h:0 for h in far if h>=s.from_}})
    def __getitem__(s,h):return (s.f if h>=s.from_ else s.n)[h]
# ---- learning: the forecasts of the last day against the reports, by region, time of day and lead ----
LEADS=(1,2,3,6,9,12,18,24);VAR=('T','D','S');CAP=(2.5,2.5,1.5);R0=(24.,-126.);DR=(3.,4.);RN=(9,16);NPT=300
lc=lambda l:0 if l<=3 else 1 if l<=12 else 2
b16=lambda a:base64.b64encode(np.asarray(a).tobytes()).decode()
def u16(s,t,sh): # '~': packed tighter by z16
    if s[:1]!='~':return np.frombuffer(base64.b64decode(s),t).reshape(sh)
    k=np.dtype(t).itemsize;a=np.frombuffer(lzma.decompress(base64.b85decode(s[1:])),np.uint8).reshape(k,-1).T.copy().view(t);return np.cumsum(a.reshape(sh),0,dtype=t)
def z16(a): # the first lead as it is, the others as the step from the lead before; low and high bytes apart. A memory of forecasts takes half the room
    a=np.asarray(a);return '~'+base64.b85encode(lzma.compress(np.diff(a,axis=0,prepend=np.zeros_like(a[:1])).reshape(-1,1).view(np.uint8).T.tobytes(),preset=9)).decode()
class Learn:
    def __init__(s,m,L=LEADS):
        s.L=L;s.les=m.get('les') or {};s.g=np.array(m.get('g',[.5]*3));s.gs=m.get('gs') or [[0,0,0]]*3;s.rev=m.get('rev') or [];n=(3,3,8)+RN;s.pend=m.get('pend',[]);s.m=u16(m['m'],np.int16,n)/500. if 'm' in m else np.zeros(n);s.n=u16(m['n'],np.uint8,n).astype(float) if 'n' in m else np.zeros(n);s.trust=np.array(m.get('trust',[.7]*3));s.score=m.get('score',{});s.qk=m.get('qk') or {};s.since=m.get('since');s.checks=m.get('checks',0)
        s.wv=2
        if 'm' in m and m.get('wv')!=2:s.m[2]*=.3;s.n[2]=np.minimum(s.n[2],3) # these belong to the wind near the ground as it was worked out before 29 Dec 2026
        try:import almanac;s.alm=almanac.A(m.get('alm')) # the same lessons of the same time of last year
        except Exception:s.alm=None
        s.last=None
        try:import rainlearn;s.rain=rainlearn.Rain(m.get('rain')) # how much rain falls, against the radar
        except Exception:s.rain=None
        s.oldr=m.get('oldr') or {};s.so=m.get('so') or {};s.mos=None;s.mosm=m.get('mos') # lessons at every station (mos.py); what was kept stays kept when they cannot be read
        if L==LEADS and not os.environ.get('NOMOS'):
            try:import mos;s.mos=mos.Mos(s.mosm)
            except Exception as e:
                print('NOTE lessons at the stations not read, they begin anew:',repr(e)[:160],flush=True);s.mosm=None
                try:s.mos=mos.Mos()
                except Exception:pass
    def year(s,T): # once a run: what was learned at this time of the year before; and what is known now goes into the almanac
        if not s.alm:return ''
        d=H0+dt.timedelta(hours=int(T));s.last=s.alm.old(d)
        if s.last and (s.last.get('m') is None or s.last['m'].shape!=s.m.shape):s.last=None
        if s.last and s.rain and 'rm' in s.last:s.rain.ly=(s.last['rm']**2,s.last['ro']**2)
        if s.last and s.rain and 'pm' in s.last:s.rain.lym=(s.last['pm']**2,s.last['po']**2)
        return 'ALMANAC months kept: '+(' '.join(sorted(s.alm.m)) or 'none')+('; share of last year in the lessons: '+', '.join('%s %.2f'%(VAR[v],s.alm.w(VAR[v])) for v in range(3)) if s.last else '; nothing from an earlier year yet')
    def shelf(s,T):
        if s.alm:
            D={'m':s.m,'n':np.minimum(s.n,30)};st={'m':.05,'n':1}
            if s.rain:D.update(rm=np.sqrt(s.rain.hm),ro=np.sqrt(s.rain.ho));st.update(rm=.5,ro=.5)
            if s.rain and s.rain.mm is not None:import rainlearn as rl;D.update(pm=np.sqrt(rl.four(s.rain.mm)),po=np.sqrt(rl.four(s.rain.mo)));st.update(pm=.1,po=.1)
            s.alm.put(H0+dt.timedelta(hours=int(T)),D,st)
    def both(s,v,w=None): # fresh and last year's lessons together
        if not s.last:return s.n[v],s.m[v]
        w=s.alm.w(VAR[v]) if w is None else w;a,b=s.n[v]*(1-w),s.last['n'][v]*w;n=a+b;return n,np.where(n>1e-6,(a*s.m[v]+b*s.last['m'][v])/np.maximum(n,1e-6),0)
    def field(s,v,lead,utc,la,lo,mix=None,trust=None): # the correction at places: interpolated between regions, weak where little is known
        l=np.asarray(lo,float);tod=((utc+l/15)%24)/3-.5;k0=np.floor(tod).astype(int);w=tod-k0;N_,M_=s.both(v,mix);n,m=N_,M_;al=(n*m).sum((0,1))/(n.sum((0,1))+3);t_=(n*m).sum(0);nt=n.sum(0);al=(t_+4*al)/(nt+4);n,m=n[lc(lead)],m[lc(lead)];c=(n*m+(3 if v==2 else .6)*al)/(n+3);n=n+(nt>0)*.5+(N_.sum((0,1))>0)*.5;from_=cv2.GaussianBlur
        g=np.stack([(lambda a,b:np.where(b>.01,a/np.maximum(b,.01),0)*np.clip(b*3,0,1))(from_((c[t]*(n[t]>0)).astype(np.float32),(0,0),.7),from_((n[t]>0).astype(np.float32),(0,0),.7)) for t in range(8)]);from scipy.ndimage import map_coordinates
        y=np.clip((np.asarray(la,float)-R0[0])/DR[0]-.5,0,RN[0]-1);x=np.clip((l-R0[1])/DR[1]-.5,0,RN[1]-1);f=lambda k:map_coordinates(g,[k%8,y,x],order=1,mode='nearest');return np.clip((f(k0*1.)*(1-w)+f(k0+1.)*w)*(s.trust[v] if trust is None else trust),-CAP[v],CAP[v])
    def check(s,MT,now): # MT: {hour: METAR table}
        out=[];keep=[];E={}
        for h,a in MT.items():
            q={}
            for r in a:q[int(round(r[0]*100)),int(round(r[1]*100))]=(r[3],r[4],np.hypot(r[5],r[6]))
            E[h]=q
        up={}
        for p in s.pend:
            n=len(u16(p['la'],np.int16,(-1,)));la,lo=u16(p['la'],np.int16,(n,)),u16(p['lo'],np.int16,(n,));F=u16(p['f'],np.int16,(len(s.L),3,n))/50.;C=u16(p['c'],np.int8,(len(s.L),3,n))/40.;Q=u16(p['r'],np.int8,(len(s.L),3,n))/40. if 'r' in p else None;done=p.setdefault('done',[])
            for i,l in enumerate(s.L):
                h=p['t0']+l
                if h not in E or l in done:continue
                done.append(l);o=np.array([E[h].get((a,b),(np.nan,)*3) for a,b in zip(la.tolist(),lo.tolist())]).T;d=o-F[i]
                for v in range(3):
                    if v==2 and p.get('wv')!=2:continue # wind worked out the old way
                    ok=np.isfinite(d[v])&(np.abs(d[v])<(12,14,12)[v])
                    if ok.sum()<20:continue
                    
                    if s.last and l in(2,6,18):s.alm.tell(VAR[v],[np.abs(d[v][ok]-s.field(v,l,h%24,la[ok]/100.,lo[ok]/100.,mix=q_,trust=1.)).mean() for q_ in(0,.25,.5,.75,1.)]) # which share of last year would have been best
                    if 'arm' in p:s.les.setdefault('e',{}).setdefault('%s%d'%(VAR[v],l),{})[str(h)]=[p['arm'],round(float(np.abs(d[v][ok]).mean()),3)]
                    if Q is not None:x=d[v][ok]+p['g'][v]*Q[i,v][ok];z=s.gs[v];s.gs[v]=[round(float(q),3) for q in(.95*z[0]+np.abs(x).mean(),.95*z[1]+np.abs(x-Q[i,v][ok]).mean(),.95*z[2]+1)]
                    e0,e1=np.abs(d[v][ok]).mean(),np.abs(d[v][ok]-C[i,v][ok]).mean();k='%s%d'%(VAR[v],lc(l));z=s.score.get(k,[0,0,0]);z=[.98*z[0]+e0,.98*z[1]+e1,.98*z[2]+1];s.score[k]=[round(x,3) for x in z];z=s.so.get(k,[0,0,0]);e1=np.abs(d[v][ok]-s.field(v,l,h%24,la[ok]/100.,lo[ok]/100.,trust=1.)).mean() if p.get('mos') else e1;s.so[k]=[round(float(x),3) for x in(.98*z[0]+e0,.98*z[1]+e1,.98*z[2]+1)];y=((la[ok]/100.-R0[0])/DR[0]).astype(int).clip(0,RN[0]-1);x=((lo[ok]/100.-R0[1])/DR[1]).astype(int).clip(0,RN[1]-1);t=((((h%24)+lo[ok]/1500.)%24)/3).astype(int)%8
                    for key,e in zip(zip([v]*len(x),[lc(l)]*len(x),t.tolist(),y.tolist(),x.tolist()),d[v][ok].tolist()):up.setdefault(key,[]).append(e)
            if p['t0']+s.L[-1]>=now-1 and len(done)<len(s.L):keep.append(p)
        for k,e in up.items():
            if len(e)<4:continue
            w=min(len(e),12)/12;s.n[k]=min(s.n[k]*.97+w,30);s.m[k]+=(np.clip(np.median(e),-6,6)-s.m[k])*w/max(s.n[k],1.)
        for v in range(3): # what does not help is turned down, by itself
            a=[z for k,z in (s.so or s.score).items() if k[0]==VAR[v]]
            if a and sum(z[2] for z in a)>6:g=1-sum(z[1] for z in a)/sum(z[0] for z in a);s.trust[v]=np.clip(s.trust[v]+(.05 if g>=0 else -.1),0,1);a=[z for k,z in s.score.items() if k[0]==VAR[v]] or a;out.append('%s %.2f -> %.2f trust %.2f'%({'T':'temperature','D':'dew point','S':'wind'}[VAR[v]],sum(z[0] for z in a)/sum(z[2] for z in a),sum(z[1] for z in a)/sum(z[2] for z in a),s.trust[v]))
        for v in range(3): # Rapid's lesson in the second day of the long run: more of it while it helps, less when it does not
            a,b,n=s.gs[v]
            if n>3:s.g[v]=np.clip(s.g[v]+(.1 if b<a else -.15),0,1)
        s.pend=keep;s.checks+=len(up);return 'LEARN places and hours corrected %d; typical miss without and with what was learned: %s'%(int((s.n>1).sum()),'; '.join(out) or 'not enough yet')
    def add(s,T,la,lo,F,C,**o):b16_=z16 if s.L==LEADS else b16;s.pend=[p for p in s.pend if p['t0']!=T]+[{'t0':int(T),'wv':2,'la':b16(np.rint(la*100).astype(np.int16)),'lo':b16(np.rint(np.clip(lo,-327,327)*100).astype(np.int16)),'f':b16_(np.clip(np.rint(np.nan_to_num(F,nan=-300)*50),-32000,32000).astype(np.int16)),'c':b16_(np.clip(np.rint(C*40),-127,127).astype(np.int8)),**o}]
    def out(s):s.tight();return {'pend':s.pend[-26:],'m':b16(np.clip(np.rint(s.m*500),-32000,32000).astype(np.int16)),'n':b16(np.clip(np.rint(s.n),0,255).astype(np.uint8)),'wv':s.wv,'trust':[round(float(t),2) for t in s.trust],'score':s.score,'qk':s.qk,'checks':s.checks,'since':s.since,'les':s.les,'g':[round(float(x),2) for x in s.g],'gs':s.gs,'so':s.so,**({'mos':s.kept()} if s.mos or s.mosm else {}),**({'oldr':s.oldr} if s.oldr else {}),**({'rev':s.rev} if s.rev else {}),**({'rain':s.rain.out()} if s.rain else {}),**({'alm':s.alm.dump()} if s.alm else {})}
    def tight(s): # forecasts kept the old, wide way
        if s.L!=LEADS:return
        for p in s.pend:
            n=len(u16(p['la'],np.int16,(-1,)))
            if p['f'][:1]!='~':p['f'],p['c']=z16(u16(p['f'],np.int16,(len(s.L),3,n))),z16(u16(p['c'],np.int8,(len(s.L),3,n)))
    def kept(s):
        try:return s.mos.out()
        except Exception as e:print('NOTE lessons at the stations stay as they were:',repr(e)[:160],flush=True);return s.mosm
    def lesson(s,T,names): # what the world run has learned about the ground, the snow and calm nights: tried in every other hour; the hours with and without it judge it against each other -> use it now?
        L=s.les;D=[]
        for k,e in L.get('e',{}).items():
            for h in [h for h in e if int(h)<T-24*6]:del e[h]
            for h,(a,x) in e.items():
                y=[e[str(int(h)+j)] for j in(-1,1) if str(int(h)+j) in e]
                if len(y)==2 and all(q[0]!=a for q in y):D.append((x-(y[0][1]+y[1][1])/2)/max((y[0][1]+y[1][1])/2,.3)*(-1 if a else 1))
        n=len(D);g=float(np.mean(D)) if n else 0.;z=g/(np.std(D)/np.sqrt(n/3)+1e-4) if n>5 else 0. # neighbouring checks are not independent: a third counts
        L['n'],L['gain'],L['z']=n,round(100*g,2),round(float(z),1);old=L.get('is','trial')
        if n>=(600 if old=='trial' else 240):L['is']='on' if z>2 else 'off' if z<-2 else 'on' if old=='on' and z>0 else 'off' if old=='off' and z<0 else 'trial'
        else:L['is']='trial'
        t=(T+T//24)%2;use=bool(t) if L['is']=='trial' or T%8<3 else L['is']=='on';L['last']=int(use and bool(names));return use and bool(names)
# ---- the hourly review for people: what missed, likely why, and what is done about it ----
PLACES=(('western Washington and Oregon',45.8,-122.8),('the inland Northwest',46.3,-118.3),('northern California',39.6,-122.),('southern California',34.4,-118.),('Nevada and Utah',39.6,-115.),('Arizona',33.6,-111.7),('Idaho and western Montana',45.3,-113.5),('eastern Montana and Wyoming',45.,-107.),('the Colorado Rockies',39.2,-106.8),('eastern Colorado',39.3,-103.6),('New Mexico and west Texas',33.4,-104.8),('the Dakotas',46.,-100.),('Nebraska and Kansas',40.,-98.9),('Oklahoma and north Texas',34.3,-98.),('south Texas',29.,-98.),('Minnesota and Wisconsin',45.2,-92.6),('Iowa and Missouri',40.,-93.),('Arkansas and Louisiana',32.7,-92.3),('Illinois and Indiana',40.2,-87.5),('Michigan',43.6,-84.9),('Kentucky and Tennessee',36.6,-86.2),('Mississippi and Alabama',32.6,-87.4),('Ohio and West Virginia',39.7,-82.),('Georgia and the Carolinas',34.3,-81.5),('Florida',28.6,-81.8),('Virginia and Maryland',38.2,-77.5),('Pennsylvania and New York',42.,-76.2),('New England',43.6,-71.5))
def review(pend,a,T,mem): # pend: forecasts waiting for a check. a: this hour's reports
    q={(int(round(x[0]*100)),int(round(x[1]*100))):(x[3],x[4],np.hypot(x[5],x[6]),x[2]) for x in a};X=[]
    for p in pend:
        l=T-p['t0']
        if l not in LEADS:continue
        i=LEADS.index(l);n=len(u16(p['la'],np.int16,(-1,)));la,lo=u16(p['la'],np.int16,(n,)),u16(p['lo'],np.int16,(n,));F=u16(p['f'],np.int16,(len(LEADS),3,n))[i]/50.;C=u16(p['c'],np.int8,(len(LEADS),3,n))[i]/40.;o=np.array([q.get((x,y),(np.nan,)*4) for x,y in zip(la.tolist(),lo.tolist())]).T;d=o[:3]-F
        for v in range(3):d[v]=np.where(np.abs(d[v])<(12,14,12)[v],d[v],np.nan)
        X.append(np.vstack([la/100.,lo/100.,np.full(n,l),d,C,o]))
    if not X:return None
    X=np.concatenate(X,1);la,lo,ld=X[:3];d,C,o=X[3:6],X[6:9],X[9:];R={'at':iso(T),'n':int(len(set(zip(la.tolist(),lo.tolist())))),'leads':sorted({int(x) for x in ld}),'miss':{}}
    for v in range(3):
        k=np.isfinite(d[v])
        if k.sum()>=10:R['miss'][VAR[v]]=[round(float(x),2) for x in(np.abs(d[v][k]).mean(),np.abs(d[v][k]-C[v][k]).mean(),d[v][k].mean())]
    t=H0+dt.timedelta(hours=int(T));dc=-.409*np.cos(2*np.pi*(t.timetuple().tm_yday+10)/365.25);la_=np.radians(la);sun=np.sin(la_)*np.sin(dc)+np.cos(la_)*np.cos(dc)*np.cos(np.radians((T%24)*15+lo-180));g=np.argmin([((la-y)*1.25)**2+(lo-x)**2 for _,y,x in PLACES],0);best=[]
    for v in range(3):
        for z in range(len(PLACES)):
            k=np.isfinite(d[v])&(g==z);m=len(set(zip(la[k].tolist(),lo[k].tolist())))
            if m<4:continue
            b=float(np.median(d[v][k]))
            if abs(b)>=(1.2,1.5,1.2)[v]:best.append((abs(b)/(1.,1.4,.8)[v]*min(m,12)**.5,v,z,b,m,k))
    R['items']=[];had=set()
    for _,v,z,b,m,k in sorted(best,key=lambda x:-x[0]):
        if (z,v) in had or sum(1 for q in had if q[0]==z)>0 or len(R['items'])>=3:continue
        had.add((z,v));f=lambda c:float(np.nanmean(c[k]*1.));night=f(sun<0)>.6;day=f(sun>.12)>.6;calm=f(o[2]<2.1)>=.5;wet=f(o[0]-o[1]<1.2)>=.5;cold=f(o[0]<-1)>=.5;high=f(o[3]>1200)>=.5;up=b>0;e1=np.abs(d[v][k&(ld<=2)]);e2=np.abs(d[v][k&(ld>=6)]);begin=len(e1)>=3 and len(e2)>=3 and np.nanmean(e1)>.8*np.nanmean(e2)
        if v==0:w=(('the air near the ground cooled off more than the model let it on a calm night' if calm else 'the model held on to too much warmth after dark') if night else 'fog or low cloud held the sun back' if wet and day else 'the model let in too much sun, or missed some cloud' if day else 'the model was slow to follow the change around sunrise or sunset') if not up else (('the model lost too much heat at night, with too little cloud or wind' if not calm else 'the model made the calm night too cold near the ground') if night else ('the model kept too much cold air near snow or frozen ground' if cold else 'the model had too much cloud or damp ground') if day else 'the model was slow to follow the change around sunrise or sunset')
        elif v==1:w='the model took too much water out of the air near the ground' if up and night else 'too little water rose from the ground and plants' if up else 'the model kept damp air where drier air had moved in or mixed down' if day else 'too little dew or frost formed, so the air stayed too damp'
        else:w=('the model let the wind near the ground die down too much' if night else 'it brought too little wind down from above, or hills there are finer than 3 miles') if up else ('it mixed too much wind down to the ground at night' if night else 'the ground slowed the wind less than it should')
        if high and v!=1:w+=', in mountain country where nearby stations differ a lot'
        c=float(np.nanmean(C[v][k]));fix='on' if abs(c)>=.15 and c*b>0 else 'wait';h=float(np.nanmean(np.abs(d[v][k])));hc=float(np.nanmean(np.abs(d[v][k]-C[v][k])))
        R['items'].append({'v':VAR[v],'by':round(-b,2),'where':PLACES[z][0],'n':m,'why':w,'start':int(bool(begin)),'fix':fix,'c':round(c,2),'was':[round(h,2),round(hc,2)]})
    return R
# ---- the pictures for the page ----
PB=(-125.,24.,-66.5,50.);PW,PH=936,520
def seam(us): # share of this strip in the country at every one of its cells: the strips add up to 1
    x=np.arange(us.NX)+us.OI;w=np.ones(us.NX);A=[us.AREAS[k] for k in('w','m','e')]
    for a,b in zip(A,A[1:]):
        l,r=b[0]+20,a[0]+a[2]-20;q=np.clip((x-l)/(r-l),0,1)
        if us.AREA in('w','m','e'):
            i='wme'.index(us.AREA)
            if A[i]==a:w*=1-q
            if A[i]==b:w*=q
    return np.tile(w,(us.NY,1))
def export(f,us,L,T,made,path):
    from scipy.ndimage import map_coordinates
    lon=PB[0]+(np.arange(PW)+.5)*(PB[2]-PB[0])/PW;lat=PB[3]-(np.arange(PH)+.5)*(PB[3]-PB[1])/PH;LO,LA=np.meshgrid(lon,lat);J,I=us.ll2ij(LA,LO);inn=(J>=6)&(J<=us.NY-7)&(I>=6)&(I<=us.NX-7);c=np.where(inn.any(0))[0];x0,x1=int(c[0])//4*4,min(PW,-(-(int(c[-1])+1)//4)*4);J,I=J[:,x0:x1],I[:,x0:x1];g=lambda a:map_coordinates(np.asarray(a,np.float32),[J,I],order=1,mode='nearest')
    from scipy.ndimage import distance_transform_edt
    ed=np.clip((np.minimum(np.minimum(J,us.NY-1-J),np.minimum(I,us.NX-1-I))-5)/25,0,1);A=g(seam(us))*ed;U=lambda a,q,k=1:'data:image/jpeg;base64,'+base64.b64encode(cv2.imencode('.jpg',np.clip(np.rint(a if k==1 else cv2.resize(a.astype(np.float32),None,fx=1/k,fy=1/k,interpolation=cv2.INTER_AREA)),0,255).astype(np.uint8),[cv2.IMWRITE_JPEG_QUALITY,q])[1]).decode()
    D=dict(area=us.AREA,t0=iso(T),made=made,box=PB,W=PW,H=PH,x0=x0,x1=x1,n=int(f['hours'][-1]),**({} if int(f['hours'][-1])==len(f['hours'])-1 else {'hh':[int(h) for h in f['hours']]}),A='data:image/png;base64,'+base64.b64encode(cv2.imencode('.png',np.rint(cv2.resize(A.astype(np.float32),None,fx=.25,fy=.25,interpolation=cv2.INTER_AREA)*255).astype(np.uint8))[1]).decode(),z=U(g(f['z'])/4000*255,86,2),T=[],R=[],Wd=[],U=[],Q=[],P=[])
    for m,h in enumerate(f['hours']):
        D['T'].append(U((g(f['T2'][m])+60)/108*255,80,2));s=g(np.hypot(f['U10'][m],f['V10'][m]));D['Wd'].append(U(s*5.1,70,2))
        r=g(np.maximum(f['rain'][m]-f['rain'][m-1],0))/max(int(h-f['hours'][m-1]),1) if m else None;D['R'].append(U(np.where(r>.036,np.maximum(8,255*np.log(np.maximum(r,.036)/.036)/np.log(3000)),0),62) if m else None)
        if h%3==0:D['P'].append(U((g(f['SLP'][m])-935)/130*255,88,4));D['U'].append(U((g(f['T850'][m])+50)/88*255,78,4));D['Q'].append(U(g(f['RH2'][m])*2.55,74,4))
    s=json.dumps(D,separators=(',',':'));open(path,'w').write(s);return len(s)
# ---- for the long runs: the three strips put together on the 6-mile grid ----
NYL,NXL=400,640
PATHS={}
def place(at,h,w,ramp=10,right=True): # where a strip lies on the 6-mile grid (every k-th cell of it if h is that much smaller), and its weight: the strips fade into each other
    oi,oj,nx,ny=at;k=nx//2//w;q=rim(h*k,w*k,4,14).astype(np.float32);x=np.arange(w*k)
    if oi>0:q*=np.clip((x-ramp)/20,0,1).astype(np.float32)
    if right and oi+nx<1008:q*=np.clip((w*k-1-ramp-x)/20,0,1).astype(np.float32)
    y0,x0=(oj//2+40)//k,(oi//2+68)//k;return (Ellipsis,slice(y0,y0+h),slice(x0,x0+w)),q[::k,::k],(NYL//k,NXL//k)
def blend(parts): # [(at, [...,row,column])] -> sum of the strips and their weight
    A=W_=None
    for at,a in parts:
        c,q,sh=place(at,*a.shape[-2:])
        if A is None:A=np.zeros(a.shape[:-2]+sh,np.float32);W_=np.zeros(sh,np.float32)
        A[c]+=a*q;W_[c[1:]]+=q
    A/=np.maximum(W_,1e-6);return A,np.clip(W_,0,1)
def picture(B,path=None,L=30): # B: [(at, bytes)] states at 6 miles -> weight, six ground fields, eight fields of the air; path: also as us.c reads it with INIT
    U=[(at,)+unpack(b,L,ground6()[at[1]//2+40:at[1]//2+40+at[3]//2,at[0]//2+68:at[0]//2+68+at[2]//2]) for at,b in B];S,w=blend([(a,x) for a,x,_ in U]);M,_=blend([(a,y) for a,_,y in U])
    if path: # one file for each strip: us.c takes them in from west to east, each fades into what is there already
        for n,(at,s,m) in enumerate(sorted(U,key=lambda x:x[0][0])):
            c,q,sh=place(at,*s.shape[-2:],right=False);z=np.zeros(sh,np.float32)
            with open('%s%d'%(path,n),'wb') as f:
                for x in(q,*s,*m.reshape(-1,*m.shape[-2:])):z[c[1:]]=x;f.write(z.astype('<f4').tobytes())
        PATHS[path]=','.join('%s%d'%(path,n) for n in range(len(U)))
    return w,S,M
def files(kind,D=None):
    o=[]
    for a in'wme':
        f=(D or W)+'r%s_%s.json'%(kind,a)
        if os.path.exists(f):
            try:o.append(json.load(open(f)))
            except Exception:pass
    return o
def now_picture(us,TH,D=None,log=print): # what the 3-mile model sees at the start of a long run -> as us.run(...,hours=0) gives it, with its weight; None if Rapid has nothing for that hour
    F=[f for f in files('hand',D) if str(int(TH)) in f['pic']]
    if not F:log('NOTE no Rapid picture for',iso(TH));return None
    w,S,M=picture([(f['at'],b64d(f['pic'][str(int(TH))])) for f in F]);c,e=np.cos(us.ROT),np.sin(us.ROT);u=.5*(M[0]+np.concatenate([M[0][...,1:],M[0][...,-1:]],-1));v=.5*(M[1]+np.concatenate([M[1][:,1:],M[1][:,-1:]],1));P=.5*(us.AH[1:]+us.AH[:-1])[:,None,None]+.5*(us.BH_[1:]+us.BH_[:-1])[:,None,None]*S[0];log('Rapid picture at the start, strips',' '.join(f['area'] for f in F),'from the runs of',' '.join(sorted({iso(f['T'])[11:13]+'Z' for f in F})))
    g=lambda x,d:np.where(w>.01,x,d);ps=g(S[0],1e5);return {'ps':ps,'T':g(M[2]*(P/1e5)**.2857,280.),'u':g(u*c+v*e,0),'v':g(-u*e+v*c,0),'q':g(M[3],1e-3),'z':us.fixed()['z'],'w':w,'smoke':M[7]}
HV=('T2','RH2','U10','V10','snow');V3=('SLP','T850','smoke')
def dayfile(f,us,T,path): # the whole first day at 6 miles for the long run: hourly fields, and the columns of air every 3 hours at 12 miles
    m=lambda a:np.asarray(a,np.float32).reshape(-1,us.NY//2,2,us.NX//2,2).mean((2,4));H=[int(h) for h in f['hours']];b=[];k3=[i for i,h in enumerate(H) if (h+T)%3==0];sm=lambda v:np.log(np.maximum(v,.1))
    for v in HV:b.append(enc(m(f[v]),70,8,least=dict(T2=.06,RH2=.4,U10=.08,V10=.08,snow=.03)[v]))
    b.append(encw(m(np.diff(f['rain'],axis=0,prepend=f['rain'][:1]))*1e-4,72))
    for v in V3:x=m(f[v][k3]);b.append(enc(sm(x) if v in('smoke','aod') else x,72,8,least=dict(SLP=.05,T850=.06).get(v,.03)))
    c=f['columns'];L=us.L;n,_,ny,nx=c.shape;assert n==len(k3),(n,len(k3))
    for k,e in((0,.4),(1,.06),(2,.01),(3,.1),(4,.1)):b.append(enc(np.log(np.maximum(c[:,k],1e-8)) if k==2 else c[:,k],80,8,least=e if k else 8))
    for v,e in enumerate((.08,.15,.15,.015)):x=c[:,5+v*L:5+(v+1)*L].reshape(-1,ny,nx);b.append(enc(np.log(np.maximum(x,1e-8)) if v==3 else x,66,8,least=e))
    b=b''.join(b);json.dump({'T':int(T),'area':us.AREA,'at':[us.OI,us.OJ,us.NX,us.NY],'h':[H[0],H[-1]],'n3':len(k3),'s':base64.b64encode(b).decode()},open(path,'w'));return os.path.getsize(path)
def day(o,L=30):
    B=b64d(o['s']);p=0;R={}
    for v in HV:R[v],p=dec(B,p)
    R['dr'],p=decw(B,p);R['dr']=np.where(R['dr']>2.5e-6,R['dr']/1e-4,0)
    for v in V3:x,p=dec(B,p);R[v]=np.where(x>-2.2,np.exp(x),0) if v in('smoke','aod') else x
    c=[]
    for k in range(5):x,p=dec(B,p);c.append((np.exp(x) if k==2 else x)[:,None])
    for v in range(4):x,p=dec(B,p);x=x.reshape(o['n3'],L,*x.shape[1:]);c.append(np.exp(x) if v==3 else x)
    R['columns']=np.concatenate(c,1);return R
to_={} # how far the strips go this time
def take(part,want,D=None,wait=0,log=print,every=45): # what the strips have handed on (hand()), all three from the hour 'want'. Waits up to 'wait' seconds. -> True when the files are here
    import github;D=D or W;t0=time.time();ok={}
    if part>2 and (len(to_)<3 or min(to_.values())<24*part):log('Rapid of %s goes to hour %d only'%(iso(want),min(to_.values(),default=48)));return False
    while True:
        for a in 'wme':
            if a in ok:continue
            try:
                p=D+'hand_%s%d.json'%(a,part);github.one('day.json',p,'%s_%s%d'%(HAND,a,part));o=json.load(open(p));os.remove(p)
                if o['T']!=want:continue
                if 'to' in o:to_[a]=int(o['to'])
                if o.get('none'):log('strip %s of Rapid has no part %d'%(a,part));return False
                for k,n in(('day','rday'),('end','rends'),*(('day%d'%z,'rday%d'%z) for z in range(2,6))):
                    if k in o:json.dump(o[k],open(D+'%s_%s.json'%(n,a),'w'))
                ok[a]=1
            except Exception as e:last=repr(e)[-120:]
        if len(ok)==3:log('the strips of Rapid of %s, part %d, are here after %.0f s'%(iso(want),part,time.time()-t0));return True
        if time.time()-t0+every>wait:log('NOTE of Rapid of %s, part %d, only these strips are there: %s'%(iso(want),part,' '.join(ok) or 'none'));return False
        time.sleep(every)
def before(now): # the hour of the Rapid run just before the long run that starts now
    from zoneinfo import ZoneInfo
    t=(now-dt.timedelta(minutes=30)).replace(minute=0,second=0,microsecond=0)
    for k in range(4): # a long run started late still uses the last run that goes to day 5 (every 4 hours, New York time)
        if (t-dt.timedelta(hours=k)).replace(tzinfo=dt.timezone.utc).astimezone(ZoneInfo('America/New_York')).hour%4==0:t-=dt.timedelta(hours=k);break
    return int((t-H0).total_seconds()//3600)
def day_pictures(us,D=None,kind='day'): # the columns of Rapid's first day, every 3 hours -> {hour since 1970: as now_picture gives it}, to guide the world run
    from scipy.ndimage import map_coordinates
    F=files(kind,D)
    if len(F)<3 or max(f['T'] for f in F)-min(f['T'] for f in F)>1:return {}
    def cols(f): # on the disk, not in memory: the big run beside this one needs that
        p=(D or W)+'dp_%s_%s.npy'%(kind,f['area']);np.save(p,day(f)['columns'].astype(np.float32));return np.load(p,mmap_mode='r')
    X=[(f['at'],[f['T']+f['h'][0],f['T']+f['h'][1]],cols(f)) for f in F];F=None;hs=[h for h in range(max(x[1][0] for x in X),min(x[1][1] for x in X)+1) if h%3==0];z=us.fixed()['z'];L=us.L;y,x=np.mgrid[0:us.NY,0:us.NX]/2.;up=lambda a:map_coordinates(a,[y,x],order=1,mode='nearest');c,e=np.cos(us.ROT).astype(np.float32),np.sin(us.ROT).astype(np.float32)
    def one(h): # only when it is asked for: all hours together would need too much memory
        a,w=blend([(at,c_[[q for q in range(r[0],r[1]+1) if q%3==0].index(h)]) for at,r,c_ in X]);g=lambda b,d:up(np.where(w>.01,b,d));u,v=(np.stack([g(b,0) for b in a[5+n*L:5+(n+1)*L]]) for n in(1,2));return {'ps':g(a[0],1e5),'T':np.stack([g(b,280.) for b in a[5:5+L]]),'u':u*c+v*e,'v':-u*e+v*c,'q':np.stack([g(b,1e-3) for b in a[5+3*L:]]),'z':z,'w':up(w)}
    O={int(h):(lambda h=h:one(h)) for h in hs}
    return O
def long_us(us,ST,TH,cache,log=print,hours=48,env=None,D=None): # the forecast for the US of a long run: the first day from Rapid, the rest worked out at 6 miles from where Rapid ends. -> as us.run gives it, or an error that says why not
    import oc;from scipy.ndimage import map_coordinates
    F=files('day',D);G=files('end',D);T={f['T'] for f in F+G};FT={f['area']:f['T'] for f in F}
    if len(F)<3 or len(G)<3:raise RuntimeError('Rapid is not complete: day %s end %s'%(''.join(f['area'] for f in F),''.join(g['area'] for g in G)))
    # one strip can be an hour behind the others when the long run starts: every strip keeps its state one hour before its end too, so that they meet at the same hour
    if max(T)-min(T)>1 or any(FT.get(g['area'])!=g['T'] for g in G):raise RuntimeError('the strips of Rapid do not belong together: %s'%' '.join(iso(t)[11:13] for t in sorted(T)))
    ends=set.intersection(*({g['h'],g.get('h2',g['h'])} for g in G))
    if not ends:raise RuntimeError('the strips of Rapid are from different hours: %s'%' '.join(iso(t)[11:13] for t in sorted(T)))
    if len(T)>1:log('strips of Rapid from',' '.join(iso(t)[11:13]+'Z' for t in sorted(T)))
    E=int(max(ends)-TH);T=min(T);H0_=int(max(f['T']+f['h'][0] for f in F)-TH)
    if not(H0_<=0 and 18<=E<=hours-6) or min(f['T']+f['h'][1] for f in F)<TH+E:raise RuntimeError('Rapid of %s covers hours %d to %d of this run'%(iso(T),H0_,E))
    t=time.time()
    R={};X=[(f['at'],f['h'],f['T'],day(f)) for f in F];cut=lambda x,h,T:x[int(TH-T-h[0]):int(TH-T-h[0])+E+1]
    for v in HV+('dr',):R[v],W1=blend([(a,cut(d[v],h,T_)) for a,h,T_,d in X])
    k3=[h for h in range(E+1) if (h+TH)%3==0];first=lambda h,T:next(i for i,x in enumerate([x for x in range(h[0],h[1]+1) if (x+T)%3==0]) if x+T>=TH)
    for v in V3:R[v],_=blend([(a,d[v][first(h,T_):first(h,T_)+len(k3)]) for a,h,T_,d in X])
    col,Wc=blend([(a,d['columns'][first(h,T_):first(h,T_)+len(k3)]) for a,h,T_,d in X]);X=None
    # around the lower 48: the world run
    j=np.interp(-us.LA,-oc.LAT,np.arange(oc.NLAT));i=(us.LO%360)/360*oc.NLON;at=lambda f:map_coordinates(np.concatenate([f,f[:,:4]],1),[j,i],order=1);FX=us.fixed();zz=(at(oc.S['zs'])/oc.G-FX['z'])*.0065;Q={};hs=[h for h in range(0,E+4,3)]
    for h in hs:s=ST[h];sl=lambda k:np.asarray(s[k],np.float32) if k in s else np.zeros_like(s['lnps']);t2=sl('t2');Q[h]=dict(T2=at(t2)-273.15+zz,RH2=at(np.clip(s['q'][-1]/oc.qsat(t2,np.exp(s['lnps'])),.03,1))*100,U10=at(sl('u10')),V10=at(sl('v10')),SLP=at(oc.slp(s)),T850=at(oc.onp(s['T'],s['lnps'],850,True))-273.15,rain=at(sl('rain')),outer=us.slim(s))
    def gl(v,h):a=h//3*3;f=(h-a)/3;return Q[a][v] if f==0 else Q[a][v]*(1-f)+Q[a+3][v]*f
    f={v:np.stack([W1*R[v][h]+(1-W1)*(gl(v,h) if v!='snow' else 0) for h in range(E+1)]).astype(np.float32) for v in HV};dr=np.stack([W1*R['dr'][h]+(1-W1)*np.maximum(gl('rain',h)-gl('rain',h-1),0) if h else W1*0 for h in range(E+1)]);f['rain']=np.cumsum(dr,0).astype(np.float32);f['snow']=f['snow']-f['snow'][:1]
    for v in V3:y={h:W1*R[v][n]+(1-W1)*(Q[h][v] if v in Q[h] else 0) for n,h in enumerate(k3)};f[v]=np.stack([y[h//3*3] if h%3==0 or h//3*3+3 not in y else y[h//3*3]*(1-h%3/3)+y[h//3*3+3]*(h%3/3) for h in range(E+1)]).astype(np.float32)
    gc=us.run(ST,TH,[],hours=E//3*3,cache=cache,log=lambda *a:None,start=0,fill=True,nudge=False);assert len(gc)==len(k3),(len(gc),len(k3));Wc=np.asarray(Wc,np.float32);col=np.asarray(col,np.float32);col*=Wc;gc*=1-Wc;col+=gc;gc=None;log('first day from Rapid of %s (hours 0 to %d) put together, %.0f s'%(iso(T),E,time.time()-t))
    if len({f_['T'] for f_ in files('day2',D)})==1 and len(files('day2',D))==3 and files('day2',D)[0]['T']==T and len(FT)==3 and set(FT.values())=={T}:
        try:return second3(us,ST,TH,cache,f,col,Q,E,T,hours,FX,at,zz,D,log)
        except Exception as e:log('NOTE the second day at 3 miles could not be put together, 6 miles instead:',repr(e)[:260])
    # from there on: 6 miles
    w,S,M=picture([(g['at'],b64d(g['s'] if g['h']==TH+E else g['s2'])) for g in G],W+'rend.raw');fin=np.isfinite(M).all() and np.isfinite(S).all();assert fin and 6e4<S[0][w>.5].min() and S[0].max()<1.1e5 and 200<M[2][:,w>.5].min(),'Rapid ends with impossible values'
    g=us.run(ST,TH,[],hours=hours,cache=cache,log=log,start=E,nudge=False,env={**(env or {}),'INIT':PATHS[W+'rend.raw']});[os.remove(p) for p in PATHS.pop(W+'rend.raw').split(',') if os.path.exists(p)]
    if g['stopped']:raise RuntimeError('the second day broke off at hour %s'%g['stopped'])
    for v in V3: # these maps come from Rapid every 3 hours: the hours after the last one lead over to the start of the 6-mile run
        for h in range(k3[-1]+1,E+1):x=(h-k3[-1])/(E-k3[-1]);f[v][h]=f[v][k3[-1]]*(1-x)+g[v][0]*x
    for v in list(f):y=g[v][1:]+((f[v][E]-g[v][0]) if v in('rain','snow') else 0);f[v]=np.concatenate([f[v],y.astype(np.float32)])
    jump={v:round(float(np.sqrt(np.mean((g[v][1]-f[v][E])[40:-40,100:-100]**2))),2) for v in('T2','U10','SLP')};usual={v:round(float(np.sqrt(np.mean((f[v][E]-f[v][E-1])[40:-40,100:-100]**2))),2) for v in jump};log('change over the seam hour',jump,'the hour before',usual)
    c2=g['columns'];k=[h for h in range(E,hours+1) if h%3==0];f.update(columns=np.concatenate([col,c2[1:] if k[0]==E else c2]),hours=np.arange(hours+1),stopped=None,t0=float(TH),z=FX['z'],land=FX['land'],outer={**{h:q['outer'] for h,q in Q.items() if h<=E},**g['outer']},rapid=int(T),rapidE=E);assert len(f['columns'])==hours//3+1 and all(len(f[v])==hours+1 for v in HV+V3);return f
def second3(us,ST,TH,cache,f0,col0,Q0,E,T,hours,FX,at,zz,D=None,log=print): # the second day from the strips at 3 miles too, joined to the first day f0 (hours 0 to E of the run that starts at TH)
    import oc;t=time.time();X=[(o['at'],o['h'],day(o)) for o in files('day2',D)];a0=max(h[0] for _,h,_ in X)+T-TH;b0=min(h[1] for _,h,_ in X)+T-TH;assert a0==E and b0>=hours,('second day covers hours',a0,b0,'of',E,hours);n=hours-E
    cut=lambda x,h:x[TH+E-T-h[0]:TH+E-T-h[0]+n+1];R={}
    for v in HV+('dr',):R[v],W1=blend([(a,cut(d[v],h)) for a,h,d in X])
    k3=[h for h in range(E,hours+1) if (h+TH)%3==0];first=lambda h:[x for x in range(h[0],h[1]+1) if (x+T)%3==0].index(TH+k3[0]-T)
    for v in V3:R[v],_=blend([(a,d[v][first(h):first(h)+len(k3)]) for a,h,d in X])
    col,Wc=blend([(a,d['columns'][first(h):first(h)+len(k3)]) for a,h,d in X]);X=None;Q={}
    for h in range(E//3*3,hours+1,3):s=ST[h];sl=lambda k:np.asarray(s[k],np.float32) if k in s else np.zeros_like(s['lnps']);t2=sl('t2');Q[h]=dict(T2=at(t2)-273.15+zz,RH2=at(np.clip(s['q'][-1]/oc.qsat(t2,np.exp(s['lnps'])),.03,1))*100,U10=at(sl('u10')),V10=at(sl('v10')),SLP=at(oc.slp(s)),T850=at(oc.onp(s['T'],s['lnps'],850,True))-273.15,rain=at(sl('rain')),outer=us.slim(s))
    def gl(v,h):a=h//3*3;x=(h-a)/3;return Q[a][v] if x==0 else Q[a][v]*(1-x)+Q[a+3][v]*x
    N=range(E+1,hours+1);g={v:np.stack([W1*R[v][h-E]+(1-W1)*(gl(v,h) if v!='snow' else 0) for h in N]).astype(np.float32) for v in HV};g['snow']=f0['snow'][E]+np.maximum.accumulate(np.stack([W1*(R['snow'][h-E]-R['snow'][0]) for h in N]).astype(np.float32),0)
    g['rain']=f0['rain'][E]+np.cumsum(np.stack([W1*R['dr'][h-E]+(1-W1)*np.maximum(gl('rain',h)-gl('rain',h-1),0) for h in N]),0).astype(np.float32);f=dict(f0);e0=k3[0]
    for v in V3: # maps every 3 hours, the hours between led over; the first of them starts from the last hour of the first day
        y={h:W1*R[v][i]+(1-W1)*(Q[h][v] if v in Q.get(h,{}) else 0) for i,h in enumerate(k3)};z=f0[v]
        def w(h):
            if h<e0:p=E//3*3;x=(h-p)/3;return z[p]*(1-x)+y[e0]*x
            a=h//3*3;return y[a] if h==a or a+3 not in y else y[a]*(1-(h-a)/3)+y[a+3]*((h-a)/3)
        g[v]=np.stack([w(h) for h in N]).astype(np.float32)
        for h in range(E//3*3+1,E+1):f[v][h]=w(h) if h<e0 else f[v][h]
    gc=us.run(ST,TH,[],hours=hours,cache=cache,log=lambda *a:None,start=k3[0],fill=True,nudge=False);assert len(gc)==len(k3),(len(gc),len(k3));Wc=np.asarray(Wc,np.float32);col=np.asarray(col,np.float32);col*=Wc;gc*=1-Wc;col+=gc;gc=None
    jump={v:round(float(np.sqrt(np.mean((g[v][0]-f[v][E])[40:-40,100:-100]**2))),2) for v in('T2','U10','SLP')};usual={v:round(float(np.sqrt(np.mean((g[v][1]-g[v][0])[40:-40,100:-100]**2))),2) for v in jump};log('change over the seam hour',jump,'the hour after',usual)
    for v in HV+V3+('rain',):f[v]=np.concatenate([f[v],g[v]])
    k0=len(col0)-(1 if k3[0]==(len(col0)-1)*3 else 0);f.update(columns=np.concatenate([col0[:k0],col]),hours=np.arange(hours+1),stopped=None,t0=float(TH),z=FX['z'],land=FX['land'],outer={**{h:q['outer'] for h,q in Q0.items() if h<=E},**{h:q['outer'] for h,q in Q.items()}},rapid=int(T),rapidE=E,rapid2=1);assert len(f['columns'])==hours//3+1 and all(len(f[v])==hours+1 for v in HV+V3+('rain',)),([len(f[v]) for v in HV+V3],len(f['columns']));log('second day at 3 miles put together, %.0f s'%(time.time()-t));return f
def more(us,ST,TH,cache,f0,D=None,wait=lambda k:0,log=print): # days 3 to 5 of the strips behind the two days f0 (hours 0 to 48 of the run that starts at TH): a map every 3 hours. -> f0 with more hours, as far as all three strips are there
    import oc;from scipy.ndimage import map_coordinates
    T=int(f0['rapid']);t=time.time();n0=int(f0['hours'][-1]);assert n0==48 and f0.get('rapid2'),'the two days are not from Rapid'
    j=np.interp(-us.LA,-oc.LAT,np.arange(oc.NLAT));i=(us.LO%360)/360*oc.NLON;at=lambda f:map_coordinates(np.concatenate([f,f[:,:4]],1),[j,i],order=1);FX=us.fixed();zz=(at(oc.S['zs'])/oc.G-FX['z'])*.0065
    N={v:[] for v in HV+V3+('rain',)};hs=[];O={};DR={};later_={};rain=rb=f0['rain'][-1];snow=f0['snow'][-1];g0=at(np.asarray(ST[n0]['rain'],np.float32));reach=n0
    X=[(o['at'],o['h'],day(o)) for o in files('day2',D) if o['T']==T] # the rain between hour 48 of this run and hour 48 of Rapid's
    if len(X)==3:
        reach=min(h[1] for _,h,_ in X)+T-TH
        for h in range(n0+1,reach+1):DR[h],_=blend([(a,np.maximum(d['dr'][h+TH-T-r[0]],0)) for a,r,d in X])
    X=None
    for k in range(3,6):
        if not (len(files('day%d'%k,D))==3 and all(o['T']==T for o in files('day%d'%k,D))) and not take(k,T,D,wait=wait(k),log=log,every=30):break
        F=files('day%d'%k,D)
        try:
            X=[(o['at'],o['h'],day(o)) for o in F];a0=max(h[0] for _,h,_ in X)+T-TH;b0=min(h[1] for _,h,_ in X)+T-TH;assert a0<=reach+1,(a0,reach)
            K=[h for h in range(n0+3,b0+1,3) if h>=a0 and h not in hs and h in ST];assert K,'nothing new'
            for h in range(a0+1,b0+1):DR[h],W1=blend([(a,np.maximum(d['dr'][h+TH-T-r[0]],0)) for a,r,d in X])
            s0,_=blend([(a,d['snow'][0]) for a,r,d in X]);third=lambda r,h:[x for x in range(r[0],r[1]+1) if (x+T)%3==0].index(h+TH-T);new={v:[] for v in N};cl=[]
            for h in K:
                s=ST[h];sl=lambda q:np.asarray(s[q],np.float32) if q in s else np.zeros_like(s['lnps']);t2=sl('t2');G_=dict(T2=at(t2)-273.15+zz,RH2=at(np.clip(s['q'][-1]/oc.qsat(t2,np.exp(s['lnps'])),.03,1))*100,U10=at(sl('u10')),V10=at(sl('v10')),SLP=at(oc.slp(s)),T850=at(oc.onp(s['T'],s['lnps'],850,True))-273.15,smoke=0);g1=at(sl('rain'))
                for v in('T2','RH2','U10','V10'):x,W1=blend([(a,d[v][h+TH-T-r[0]]) for a,r,d in X]);new[v].append((W1*x+(1-W1)*G_[v]).astype(np.float32))
                for v in V3:x,_=blend([(a,d[v][third(r,h)]) for a,r,d in X]);new[v].append((W1*x+(1-W1)*G_[v]).astype(np.float32))
                x,_=blend([(a,d['snow'][h+TH-T-r[0]]) for a,r,d in X]);new['snow'].append((snow+W1*np.maximum(x-s0,0)).astype(np.float32));rain=(rain+W1*sum(DR.get(q,0.) for q in(h-2,h-1,h))+(1-W1)*np.maximum(g1-g0,0)).astype(np.float32);g0=g1;new['rain'].append(rain)
                cl.append(blend([(a,d['columns'][third(r,h)]) for a,r,d in X]));O[h]=us.slim(s)
            gc=us.run(ST,TH,[],hours=K[-1],cache=cache,log=lambda *a:None,start=K[0],fill=True,nudge=False);assert len(gc)==len(K),(len(gc),len(K));cl=np.stack([(w*c+(1-w)*q).astype(np.float32) for (c,w),q in zip(cl,gc)]);gc=None;bad=[v for v in new if not np.isfinite(new[v]).all()];assert not bad,bad
        except Exception as e:log('NOTE day %d at 3 miles could not be put together:'%k,repr(e)[:260]);break
        last=new['snow'][-1]
        for v in N:N[v]+=new[v]
        try: # thunderstorms and fog of this day: its columns of air are not kept, five days of them would not fit in memory
            import hazards;f_={'hours':[K[0]-3]+K,'columns':cl,'rain':np.stack([rb]+new['rain']),**{v:np.stack([new[v][0]]+new[v]) for v in('RH2','U10','V10')}};S_,F_,_=hazards.haz(f_,us.AH,us.BH_,first=K[0]);later_.update({h:(S_[i],F_[i]) for i,h in enumerate(K)})
        except Exception as e:log('NOTE no thunderstorms and fog on day %d:'%k,repr(e)[:160])
        rb=rain;hs+=K;cl=None;reach=b0
        # snow of the hours after the last map of this day
        x,_=blend([(a,d['snow'][b0+TH-T-r[0]]) for a,r,d in X]);snow=np.maximum(last,snow+W1*np.maximum(x-s0,0));X=None;log('day %d at 3 miles put together, hours %d to %d'%(k,K[0],K[-1]))
    if not hs:return f0
    f=dict(f0)
    for v in N:f[v]=np.concatenate([f0[v],np.stack(N[v]).astype(np.float32)])
    f.update(hours=np.array(list(f0['hours'])+hs),later=later_,outer={**f0['outer'],**O});log('days 3 to 5: %d maps to hour %d, %.0f s'%(len(hs),hs[-1],time.time()-t));return f
LEAD2=(27,33,39,45,48)
def second(f,us,TH,MT,old,D=None,log=print): # what Rapid has learned goes on into the second day of the long run, as far as the reports show that it helps there; what is left over the long run learns itself. Changes f, gives what to remember
    G=files('end',D);E=int(f['rapidE']) if 'rapidE' in f else int(f['rapid'])+24-TH if not G else int(G[0]['h'])-TH;L=Learn(old or {},LEAD2);say_=L.check(MT,TH);la,lo=us.LA[4::8,4::8],us.LO[4::8,4::8];K=[]
    for g in G:
        if g.get('mem'):c,q,sh=place(g['at'],g['at'][3]//16,g['at'][2]//16);x=np.zeros(sh,np.float32);x[c[1:]]=q;K.append((x,Learn(g['mem'])))
    W1=sum(w for w,_ in K) if K else np.zeros(la.shape);W1=np.maximum(W1,1e-6);lim=np.clip(W1*4,0,1)
    from scipy.ndimage import map_coordinates
    up=lambda a:cv2.resize(np.asarray(a,np.float32),(us.NX,us.NY),interpolation=cv2.INTER_LINEAR);R=lambda v,h:sum(w*m.field(v,24,(TH+h)%24,la,lo) for w,m in K)/W1*lim if K else np.zeros(la.shape)
    td=lambda t,rh:(lambda q:243.5*q/(17.67-q))(np.log(np.clip(rh,2,100)/100)+17.67*t/(t+243.5))
    m=MT.get(TH);n=len(f['hours'])-1
    if m is not None:
        y,x=us.ll2ij(m[:,0],m[:,1]);k=(x>12)&(x<us.NX-13)&(y>12)&(y<us.NY-13)&np.isfinite(m[:,3])&np.isfinite(m[:,2])&(m[:,0]>25)&(m[:,0]<49.5)&(m[:,1]>-125)&(m[:,1]<-66.5);m,x,y=m[k],x[k],y[k];q=np.argsort((np.rint(m[:,0]*7919)+np.rint(m[:,1]*104729))%9973)[:500];m,x,y=m[q],x[q],y[q];pt=lambda a:map_coordinates(np.asarray(a,float),[y,x],order=1);dz=(pt(f['z'])-m[:,2])*.0065;pc=lambda a:map_coordinates(np.asarray(a,float),[(y-3.5)/8,(x-3.5)/8],order=1,mode='nearest')
        F,C,Q=[np.zeros((len(LEAD2),3,len(m))) for _ in range(3)]
        for i,l in enumerate(LEAD2):
            if l>n:F[i]=np.nan;continue
            Q[i]=[pc(R(v,l)) for v in range(3)];F[i]=[pt(f['T2'][l])+dz,pt(td(f['T2'][l],f['RH2'][l]))+dz*.3,pt(np.hypot(f['U10'][l],f['V10'][l]))]+L.g[:,None]*Q[i];C[i]=[L.field(v,l,(TH+l)%24,m[:,0],m[:,1]) for v in range(3)]
        L.add(TH,m[:,0],m[:,1],F,C,r=b16(np.clip(np.rint(Q*40),-127,127).astype(np.int8)),g=[round(float(x),2) for x in L.g])
    big=0
    for h in range(E+1,n+1):
        a=min((h-E)/6,1);c=[up(R(v,h)*(1-a+a*L.g[v])+a*L.field(v,max(h,25),(TH+h)%24,la,lo)*lim) for v in range(3)];t=f['T2'][h];d=td(t,f['RH2'][h])+c[1];t=t+c[0];d=np.minimum(d,t);w=np.hypot(f['U10'][h],f['V10'][h]);g=np.clip((w+c[2])/np.maximum(w,.5),.6,1.6);big=max(big,float(np.abs(c[0]).max()))
        f['T2'][h]=t;f['RH2'][h]=np.clip(100*np.exp(17.67*d/(d+243.5)-17.67*t/(t+243.5)),2,100);f['U10'][h]*=g;f['V10'][h]*=g
    try: # rain in the mountains
        S_=W_=0
        for g in G:
            if g.get('rp'):b,h_,w_=g['rp'];q=np.frombuffer(b64d(b),np.uint8).reshape(h_,w_)/250.;c,q0,sh=place(g['at'],h_*2,w_*2);x=np.zeros(sh,np.float32);y=x.copy();x[c[1:]]=q0*cv2.resize(q.astype(np.float32),(w_*2,h_*2),interpolation=cv2.INTER_LINEAR);y[c[1:]]=q0;S_=S_+x;W_=W_+y
        if not np.isscalar(W_):
            P_=np.where(W_>1e-3,S_/np.maximum(W_,1e-3),1)*np.minimum(W_,1)+1-np.minimum(W_,1);a=f['rain'][n]-f['rain'][E]
            for v in('rain','snow'):
                if v in f:d_=np.maximum(np.diff(f[v][E:],axis=0),0)*P_;f[v][E+1:]=f[v][E]+np.cumsum(d_,0)
            log('rain of the mountains on the second day: %.0f%% left where it is cut most, all rain %.2f to %.2f mm'%(100*P_.min(),a.mean(),(f['rain'][n]-f['rain'][E]).mean()))
    except Exception as e:log('NOTE rain of the mountains not used on the second day:',repr(e)[:160])
    log('SECOND DAY share of what Rapid learned (temperature, dew point, wind) %s, from %.0f checks; largest change %.1f C; own: %s'%(' '.join('%.2f'%x for x in L.g),L.gs[0][2],big,say_));return L.out()
# ---- one run ----
USV=dict(SKIN=8.,CZIL=.1,TAIL=4.,AUT=1.,RS=1.) # the usual values in us.c
def main():
    import us,metar;t0=time.time();say=lambda *a,**k:print(*a,flush=True);A=us.AREA;now=dt.datetime.strptime(os.environ['NOW'],'%Y-%m-%dT%H:%M:%SZ') if os.environ.get('NOW') else dt.datetime.now(dt.timezone.utc).replace(tzinfo=None);CD=os.environ.get('CACHE') or W+'dl';os.makedirs(W+'out',exist_ok=True);made=now.strftime('%Y-%m-%dT%H:%M:%SZ')
    try: # room to spare
        if not os.environ.get('NOSWAP') and 'Swap:              0' in __import__('subprocess').run(['free','-m'],capture_output=True,text=True).stdout:__import__('subprocess').run('fallocate -l 2G /swapr && chmod 600 /swapr && mkswap /swapr >/dev/null && swapon /swapr',shell=True)
    except Exception:pass
    hn=(now-H0).total_seconds()/3600;want=int(hn-.4) # the hour that this run is for
    for k_ in range(4): # the reports of the hour come at about :26, those of 0 and 12 UTC not before :59 (they wait for the balloons): then the run goes ahead without them, from its own state, the reports up to the hour before and the radar
        MT={h:a for h,a in metar.fetch(int(hn)-27,want,CD+'/metar').items()}
        if os.environ.get('NOREP'):MT.pop(want,None)
        if want in MT or want%12==0 or os.environ.get('NOW') or k_==3:break
        time.sleep(60)
    TM=max(MT) if MT else 0;T=max(want,TM)
    if not MT or TM<hn-6:say('NO NEW RUN: no reports of the last six hours');return
    if TM<T:say('NOTE the reports of',iso(T)[11:16],'are not out yet: goes ahead with those up to',iso(TM)[11:16],'and the radar')
    st=json.load(open(W+'rstate_%s.json'%A)) if os.path.exists(W+'rstate_%s.json'%A) else {}
    if st.get('T')==T and not os.environ.get('AGAIN'):say('NO NEW RUN: hour already done');return
    if not os.environ.get('NOW') and not os.environ.get('NOLATER'): # the long run puts its edges on GitHub as soon as it has them, long before it is through
        try:
            import github;github.one('edges.json',W+'edges_new.json','edges');new_=json.load(open(W+'edges_new.json'))['t0'];old_=json.load(open(W+'edges.json'))['t0'] if os.path.exists(W+'edges.json') else ''
            if new_>old_ and hr(new_)<=T:os.replace(W+'edges_new.json',W+'edges.json');say('newer edges from GitHub:',new_)
        except Exception as e:say('edges as they came with the run:',repr(e)[-120:])
    E=Edges(W+'edges.json',T);mem=Learn(json.load(open(W+'rmem_%s.json'%A)) if os.path.exists(W+'rmem_%s.json'%A) else {'since':iso(T)});say('strip',A,'start of the forecast',iso(T),'edges from',E.o['t0'],'to',max(E))
    HR=min(25,max(E),int(os.environ.get('HRS',25)));assert HR>=3 and min(E)<=0,'edges too old';pend_=list(mem.pend)
    try:say(mem.year(T))
    except Exception as e:mem.last=None;say('NOTE almanac not read:',repr(e)[:160])
    say(mem.check(MT,T))
    try:
        if mem.mos and not len(mem.mos.la) and mem.pend:say(mem.mos.seed(pend_,MT,T))
        if mem.mos:say(mem.mos.update(MT,T))
    except Exception as e:mem.mos=mem.mosm=None;say('NOTE lessons at the stations not used, they begin anew in an hour:',repr(e)[:160])
    if mem.rain and not os.environ.get('NORAINL'):
        try:import radar as rr;mem.rain.ground(us.fixed()['z']);kn_=lambda h:(lambda K_:K_[int(h)] if int(h) in K_ else rr.mrms(H0+dt.timedelta(hours=float(h)),(us.LA,us.LO),(us.NY,us.NX),CD+'/st4',.5))(rr.known(T,(us.LA,us.LO),(us.NY,us.NX),CD+'/st4',good=.5,log=say));say(mem.rain.check(T,kn_))
        except Exception as e:say('NOTE rain amounts not compared:',repr(e)[:160])
        try:say(mem.rain.rival(TM if TM<T else T,kn_,us.LA,us.LO,say))
        except Exception as e:say('NOTE HRRR not scored:',repr(e)[:160])
    try: # the quick score for the page: the last hours against those of the day before, with HRRR as the yardstick
        import quick
        if os.path.exists(W+'quick0.json'): # hours from before this score was there
            q0=json.load(open(W+'quick0.json')).get(A) or {};mem.qk={**{h:v for h,v in (q0.get('qk') or {}).items() if int(h)>T-60},**mem.qk}
            if mem.rain:mem.rain.rq={**{h:v for h,v in (q0.get('rq') or {}).items() if int(h)>T-60},**mem.rain.rq}
        PD={p['t0']:p for p in pend_}
        def fc(t,l):
            p=PD.get(t)
            if p is None or l not in mem.L:return None
            n=len(u16(p['la'],np.int16,(-1,)));i=mem.L.index(l);x=u16(p['f'],np.int16,(len(mem.L),3,n))[i]/50.+u16(p['c'],np.int8,(len(mem.L),3,n))[i]/40.;return u16(p['la'],np.int16,(n,))/100.,u16(p['lo'],np.int16,(n,))/100.,x[0],x[1]
        if not os.environ.get('NORAINL'):say(quick.add(mem.qk,fc,MT,T,say))
    except Exception as e:say('NOTE no quick score:',repr(e)[:160])
    try:
        rv=review(pend_,MT[T],T,mem) if T in MT else None # without reports there is nothing to look back on
        if rv:mem.rev=(mem.rev+[rv])[-24:];say('REVIEW',json.dumps(rv))
    except Exception as e:say('NOTE no review this hour:',repr(e)[:160])
    if T%3==2 and st.get('h2')==T-2 and st['h']>T-2:st={**st,'h':st['h2'],'s':st['s2']} # the long run that follows starts two hours earlier: go that far back, so that it finds its first hour here
    age=T-st['h'] if st else 99;env={'COLS':'4','COLOFF':str(T%3),'DUMP0':'-2'}
    if 1<=age<=6:
        S=-int(age);initfile(b64d(st['s']),us.L,W+'init.raw',us.fixed()['z']);env['INIT']=W+'init.raw';say('goes on from its own state of',iso(st['h']))
        if not os.environ.get('NOVAP'): # what the weather satellites see of dry slots and moisture aloft
            try:
                import vapor;vapor.correct(W+'init.raw',us,H0+dt.timedelta(hours=st['h']),CD+'/goes',say)
            except Exception as e:say('NOTE satellite vapour not used:',repr(e)[:160])
            try:
                import lowcloud
                if (lowcloud.LIVE or os.environ.get('LC')) and not os.environ.get('NOLC'):lowcloud.correct(W+'init.raw',us,H0+dt.timedelta(hours=st['h']),CD+'/goes',say)
            except Exception as e:say('NOTE low cloud of the satellites not used:',repr(e)[:160])
    else:S=max(max([h for h in E if h<=-3] or [min(E)]),-6);say('no fresh state of its own: starts from the long run,',S,'hours')
    S=min(S,-2) if 'INIT' not in env else S;env['DUMP0']=str(max(S,-2))
    os.environ.setdefault('DT3','45' if 4<now.month<10 else '60');dt_=float(os.environ['DT3']) # strong storms rise too fast for the long step
    if not os.environ.get('NOCUR'):
        try:
            import ocean
            if ocean.fetch(CD+'/sea',W,rows=(),log=say):os.environ['CURD']=W
        except Exception as e:say('NOTE currents not used:',repr(e)[:120])
    if not os.environ.get('NOSMOKE'):
        try:
            import fires;F_=fires.fetch(T,CD+'/fire',say)
            if F_ is not None:
                fires.write(W+'smoke.dat',F_,us,None,T,say);env.update(SMOKE=W+'smoke.dat',SMC=W+'smc.raw')
                if edgesmoke(files('smoke'),us,T,W+'smb.dat'):env['SMB']=W+'smb.dat'
            [os.remove(W+p) for p in('smc.raw',) if os.path.exists(W+p)]
        except Exception as e:say('NOTE smoke not worked out:',repr(e)[:160])
    B=T%3;hand=[h for h in([-B]+([1] if B==2 else [])) if S<=h<=HR];env['SAVE']='0=%s,%d=%s,%d=%s'%(W+'s0.raw',HR-1,W+'s2.raw',HR,W+'s1.raw');env['SAVEFED']=','.join('%d=%s'%(h,W+'f%d.raw'%h) for h in hand)
    LS=E.o.get('les') or {};on=mem.lesson(T,LS) if not os.environ.get('NOLES') else False
    if on:env.update({k:'%.5g'%(USV[k]*x) for k,x in LS.items() if k in USV})
    say('LESSON of the world run',('used this hour ' if on else 'not used this hour ')+str(LS) if LS else 'none yet','|',mem.les.get('is'),'gain %s %% from %s comparisons, z %s'%(mem.les.get('gain'),mem.les.get('n'),mem.les.get('z')))
    if T%3==1 and S<=-1:env['SAVE']='-1=%s,'%(W+'sm.raw')+env['SAVE']
    up=None
    if not os.environ.get('NOALOFT'):
        try:import aloft;up=aloft.profiles(T,CD+'/aloft',(now-H0).total_seconds()/3600,say)
        except Exception as e:say('NOTE winds aloft not used:',repr(e)[:160])
    if not os.environ.get('NOSKY'): # the cloud that the satellites see, straight to the radiation (skycast.py)
        try:
            import skycast
            if skycast.write(W+'cld.dat',E,T,us,CD+'/goes',say,back=int(np.clip(-S,1,2))):env['CLD']=W+'cld.dat'
        except Exception as e:say('NOTE sky of the satellites not used:',repr(e)[:160])
    f=None;S0=S
    for k_ in range(3): # a run that breaks off is tried again: first with shorter time steps, then also from the long run instead of its own state
        d_=dt_ if k_==0 else {60.:40.,45.:30.}.get(dt_,30.)
        if k_:say('REPAIR try %d: time steps of %d s%s'%(k_+1,d_,', starts from the long run' if k_==2 else ''))
        if k_==2:
            env.pop('INIT',None);S=min(max(max([h for h in E if h<=-3] or [min(E)]),-6),-2);env['DUMP0']=str(max(S,-2));env['SAVE']=','.join(x for x in env['SAVE'].split(',') if float(x.split('=')[0])>=S)
        try:
            if os.environ.get('BREAK') and k_<int(os.environ['BREAK']):raise RuntimeError('broken on purpose, for a test')
            g=us.run(E,T,[MT],hours=HR,balloons=up,cache=CD,log=say,env=env,start=S,nudge=True,radar=True,dt_=d_)
        except Exception as e:say('REPAIR the run did not work:',repr(e)[:200]);continue
        if f is None or (g['stopped'] or 99)>=(f['stopped'] or 99):f=g
        if not g['stopped']:break
        say('REPAIR the run broke off at hour',g['stopped'])
    if f is None:raise RuntimeError('three tries failed: ask the user for help')
    [os.remove(W+p) for p in('init.raw','smoke.dat','smb.dat','cld.dat') if os.path.exists(W+p)];sz=lambda n:os.path.getsize(W+'out/'+n)//1024;at=[us.OI,us.OJ,us.NX,us.NY];sh=(us.NY,us.NX)
    if f['stopped']:say('NOTE broke off at hour',f['stopped'])
    try:z6=ground6()[us.OJ//2+40:us.OJ//2+40+us.NY//2,us.OI//2+68:us.OI//2+68+us.NX//2]
    except Exception as e:z6=None;say('NOTE no 6-mile ground:',repr(e)[:80])
    zz=dict(z=us.fixed()['z'],z6=z6,lev=(us.AH,us.BH_)) if z6 is not None else {}
    e64=lambda p,**k:base64.b64encode(pack(W+p,sh,us.L,**k,**zz)).decode();js=lambda o,n:json.dump(o,open(W+'out/%s_%s.json'%(n,A),'w'),separators=(',',':'))
    js({'T':T,'h':T,'made':made,'area':A,'s':e64('s0.raw'),**({'h2':T-1,'s2':e64('sm.raw')} if os.path.exists(W+'sm.raw') else {})},'rstate');js({'T':T,'made':made,'area':A,'at':at,'pic':{str(T+h):e64('f%d.raw'%h,half=True) for h in hand}},'rhand');say('own state %d KB, pictures for the long run (%s) %d KB'%(sz('rstate_%s.json'%A),' '.join(iso(T+h)[11:13]+'Z' for h in hand),sz('rhand_%s.json'%A)))
    try:mem.shelf(T)
    except Exception as e:say('NOTE almanac not written:',repr(e)[:160])
    # what was learned goes into the maps, the second day of the long run goes on with it (second()); the model's own numbers are kept for the next check
    from scipy.ndimage import map_coordinates
    k0=list(f['hours']).index(0);nh=len(f['hours'])-k0;ff={k:f[k][k0:] for k in('T2','RH2','U10','V10','rain','SLP','T850')};ff['rain']=ff['rain']-ff['rain'][:1];ff.update(hours=f['hours'][k0:],z=f['z'])
    if mem.rain and not os.environ.get('NORAINL'):
        try:mem.rain.add(T,ff['rain']);q=mem.rain.apply(ff['rain']);say('rain of the first 12 hours %.2f mm, with learned amounts %.2f'%(ff['rain'][min(12,nh-1)].mean(),q[min(12,nh-1)].mean()));d0_=np.diff(ff['rain'],axis=0);x_=np.where(d0_>.02,np.clip(np.diff(q,axis=0)/np.maximum(d0_,.02),.3,1.6),1);f['snow'][k0+1:]=f['snow'][k0]+np.cumsum(np.maximum(np.diff(f['snow'][k0:],axis=0),0)*x_,0) if 'snow' in f else 0;ff['rain']=q;f['rain'][k0:]=f['rain'][k0]+q
        except Exception as e:say('NOTE learned rain amounts not used:',repr(e)[:160])
    if not os.environ.get('NOCARRY'): # what was measured in the last hours goes on into the first hours of the forecast
        try:
            import raincast,radar as rr;R_=rr.known(T,(us.LA,us.LO),(us.NY,us.NX),CD+'/st4');q,s_=raincast.blend(ff['rain'],R_,T,f['snow'][k0:] if 'snow' in f else None,ff['T2'],say);ff['rain']=q;f['rain'][k0:]=f['rain'][k0]+q
            if s_ is not None:f['snow'][k0:]=s_
            if mem.rain and not os.environ.get('NORAINL'):mem.rain.said(T,q)
        except Exception as e:say('NOTE measured rain not carried on:',repr(e)[:160])
    own=seam(us)>.5;m=MT[TM];y,x=us.ll2ij(m[:,0],m[:,1]);k=(x>12)&(x<us.NX-13)&(y>12)&(y<us.NY-13)&np.isfinite(m[:,3])&np.isfinite(m[:,2]);k[k]&=own[np.rint(y[k]).astype(int),np.rint(x[k]).astype(int)];m,x,y=m[k],x[k],y[k]
    allm=(m,x,y);mc=None;old=None
    try: # what the runs 6 and 12 hours older said
        if not os.environ.get('NOOLD'):import oldruns;old=oldruns.Old(mem.oldr);say(old.start(T,ff))
    except Exception as e:old=None;say('NOTE older runs not used:',repr(e)[:160])
    try: # what was learned at every station: the correction of each hour at the stations and on the maps
        if mem.mos:t1=time.time();mc=Lessons(us,mem.mos,ff,f,k0,T,TM,MT,*allm,say,old);say('LESSONS AT STATIONS worked out in %.0f s'%(time.time()-t1))
    except Exception as e:mc=None;say('NOTE lessons at the stations not used this hour:',repr(e)[:300]);__import__('traceback').print_exc()
    q=np.arange(len(m))
    if len(m)>NPT:q=np.argsort((np.rint(m[:,0]*7919)+np.rint(m[:,1]*104729))%9973)[:NPT];m,x,y=m[q],x[q],y[q]
    pt=lambda a:map_coordinates(np.asarray(a,float),[y,x],order=1);dz=(pt(f['z'])-m[:,2])*.0065;F=np.full((len(LEADS),3,len(m)),np.nan);C=np.zeros_like(F)
    td=lambda t,rh:(lambda q:243.5*q/(17.67-q))(np.log(np.clip(rh,2,100)/100)+17.67*t/(t+243.5))
    def peak(t,l,dz,wind=False): # stations on ridges: the model's own air at their height, not a fixed step
        try:
            q=[us.on_peaks(t,f['columns'][min(n,len(f['columns'])-1)],f['z'],pt(f['z']),y,x,m[:,2],wind) for n in sorted({l//3,-(-l//3)})];return q[0] if len(q)==1 else q[0]+(q[1]-q[0])*(l%3)/3
        except Exception as e:
            if l==LEADS[0]:say('NOTE stations on ridges:',repr(e)[:160])
            return t+dz
    for i,l in enumerate(LEADS):
        if l<nh:
            F[i]=[peak(pt(ff['T2'][l]),l,dz),pt(td(ff['T2'][l],ff['RH2'][l]))+dz*.3,peak(pt(np.hypot(ff['U10'][l],ff['V10'][l])),l,0*dz,True)]
            C[i]=mc.at(l)[:,q] if mc else [mem.field(v,l,(T+l)%24,m[:,0],m[:,1]) for v in range(3)]
    mem.add(T,m[:,0],m[:,1],F,C,**({'arm':int(on)} if LS else {}),**({'mos':1} if mc else {}))
    try: # what this run says at every station, for the library on GitHub: 8 hours of it, 2 in the runs that do not go on to 48 hours
        import atstations;L_=[l for l in (LEADS if later(now) else (3,12)) if l<nh];r_=atpoints(us,ff,f,*allm,L_,mem,T,cor=mc);js(atstations.rapid(A,T,made,L_,allm[0],r_.pop('z'),r_.pop('swe'),r_),'st1');say('at %d stations: %d KB for the library'%(len(allm[0]),sz('st1_%s.json'%A)))
    except Exception as e:say('NOTE station forecasts not kept:',repr(e)[:200])
    s4=lambda a:cv2.resize(a.astype(np.float32),(us.NX,us.NY),interpolation=cv2.INTER_LINEAR);la,lo=us.LA[4::8,4::8],us.LO[4::8,4::8]
    for l in range(nh):
        c=mc.maps(l,ff,f) if mc else [s4(mem.field(v,max(l,1),(T+l)%24,la,lo))*min(l/2,1) for v in range(3)];t=ff['T2'][l];d=td(t,ff['RH2'][l])+c[1];t=t+c[0];d=np.minimum(d,t);ff['T2'][l]=t;ff['RH2'][l]=np.clip(100*np.exp(17.67*d/(d+243.5)-17.67*t/(t+243.5)),2,100);w=np.hypot(ff['U10'][l],ff['V10'][l]);g=np.clip((w+c[2])/np.maximum(w,.5),*((.25,2.5) if mc else (.6,1.6)));ff['U10'][l]*=g;ff['V10'][l]*=g
    if old:
        try:old.keep(T,ff);mem.oldr=old.out()
        except Exception as e:say('NOTE this run not kept for later ones:',repr(e)[:160])
    if mc:
        try:mem.mos.keep()
        except Exception as e:say('NOTE forecasts at the stations not kept for the check:',repr(e)[:160])
    js(mem.out(),'rmem');js({'area':A,'at':iso(T),'made':made,'rev':mem.rev,'trust':[round(float(x),2) for x in mem.trust],'score':mem.score,'places':int((mem.n>1).sum()),'les':{**{k:x for k,x in mem.les.items() if k!='e'},'set':LS},**({'rain':{'trust':mem.rain.trust,'e':mem.rain.e,'f':(lambda t:None if t is None else [round(float(v),2) for v in t[::4]])(mem.rain.factor(6))}} if mem.rain else {})},'rlearn')
    rp_={}
    try: # how much of the rain in the mountains should be left on the second day
        P_=mem.rain.places() if mem.rain else None
        if P_ is not None and not os.environ.get('NORAINL'):rp_={'rp':[base64.b64encode(np.rint(P_[2]*250).astype(np.uint8).tobytes()).decode(),*P_[2].shape]}
    except Exception as e:say('NOTE rain of the mountains not handed on:',repr(e)[:120])
    if nh>=19 and not f['stopped']:js({'T':T,'h':T+HR,'made':made,'area':A,'at':at,'s':e64('s1.raw',half=True),**({'h2':T+HR-1,'s2':e64('s2.raw',half=True)} if os.path.exists(W+'s2.raw') else {}),'mem':{k:x for k,x in mem.out().items() if k in('m','n','trust')},'les':{k:x for k,x in mem.les.items() if k!='e'},**rp_},'rend');say('end state %d KB, first day for the long run %d KB'%(sz('rend_%s.json'%A),dayfile(f,us,T,W+'out/rday_%s.json'%A)//1024)) # f holds the corrected hours too: ff are views of it
    if os.path.exists(W+'smc.raw'):js(keepsmoke(W+'smc.raw',us,T,[h for h in f['hours'] if (h+T)%3==0]),'rsmoke');os.remove(W+'smc.raw');say('smoke near the ground: highest now %.0f, at the end %.0f'%(f['smoke'][k0].max(),f['smoke'][-1].max()))
    n=export(ff,us,us.L,T,made,W+'out/rapid_%s.json'%A);say('maps %d KB, memory %d KB'%(n//1024,sz('rmem_%s.json'%A)))
    try:
        if (LIVE48 or os.environ.get('GOON')) and later(now) and nh>=26 and not f['stopped'] and max(E)>=36:
            P_=mem.rain.places() if mem.rain and not os.environ.get('NORAINL') else None;os.replace(W+'s1.raw',W+'go.raw')
            np.savez(W+'go.npz',T=T,**({'mcm':np.stack(mc.kept_).astype(np.float16),'mcs':mc.ST} if mc and len(mc.kept_)>=25 else {}),HR=HR,dt=dt_,made=made,**{k:ff[k][24:] for k in('T2','RH2','U10','V10','rain')},**{k:ff[k][24:] for k in('SLP','T850')},**({} if P_ is None else {'P':P_[2]}))
            __import__('subprocess').Popen([sys.executable,'-W','ignore',W+'rapid.py','on'],stdout=open(W+'on.log','w'),stderr=__import__('subprocess').STDOUT,stdin=__import__('subprocess').DEVNULL,start_new_session=True,cwd=W);say('GOES ON to 48 hours by itself, see on.log')
    except Exception as e:say('NOTE does not go on to 48 hours:',repr(e)[:200])
    import glob;[os.remove(p) for p in glob.glob(W+'*.raw') if os.path.basename(p) not in('go.raw','go2.raw')];say('READY TO SAVE %.0f s'%(time.time()-t0),iso(T),'to +%d h'%(nh-1))
# ---- smoke on boxes of 8 cells: what one strip needs from its neighbours at the edge ----
def keepsmoke(fn,us,T,H):a=np.fromfile(fn,'<f4').reshape(-1,us.L//2,us.NY//8,us.NX//8);b=np.where(a<.3,0,np.clip(np.rint(np.log(np.maximum(a,.3)/.3)*20)+1,1,255)).astype(np.uint8);return {'T':int(T),'area':us.AREA,'at':[us.OI,us.OJ,us.NX,us.NY],'h':[int(T+h) for h in H][:len(a)],'s':base64.b64encode(lzma.compress(b.tobytes(),preset=9)).decode()}
def edgesmoke(F,us,T,path):
    if not F:return False
    HH=sorted({h for f in F for h in f['h']});HH=[h for h in HH if h>=T-7];n=us.L//2
    if not HH:return False
    A=np.zeros((len(HH),n,80,126),np.float32);W_=np.zeros((len(HH),80,126),np.float32)
    for f in F:
        oi,oj,nx,ny=f['at'];b=np.frombuffer(lzma.decompress(b64d(f['s'])),np.uint8).reshape(len(f['h']),n,ny//8,nx//8);x=np.where(b>0,.3*np.exp((b.astype(np.float32)-1)/20),0);w=rim(ny//8,nx//8,0,3)+.01
        for i,h in enumerate(f['h']):
            if h in HH:k=HH.index(h);c=(slice(oj//8,(oj+ny)//8),slice(oi//8,(oi+nx)//8));A[(k,slice(None))+c]+=x[i]*w;W_[(k,)+c]+=w
    A/=np.maximum(W_,1e-3)[:,None];c=(Ellipsis,slice(us.OJ//8,(us.OJ+us.NY)//8),slice(us.OI//8,(us.OI+us.NX)//8))
    with open(path,'wb') as f:f.write(np.array([len(HH)]+[h-T for h in HH],'<f4').tobytes());f.write(A[c].astype('<f4').tobytes())
    return True
# ---- on to day 5: the run before each long run does not stop after its first day ----
HAND='rapid48';LAST=int(os.environ.get('LASTH',120));LIVE48=True;SH2=(.9,.9,.2) # how much of what was learned for hour 24 (temperature, dew point, wind) counts on the second day
def later(now): # is this the run of the hour before a long run? They start at 1:12, 5:12 and 9:12, morning and evening, in New York
    if os.environ.get('GOON'):return os.environ['GOON']=='1'
    from zoneinfo import ZoneInfo;return now.replace(tzinfo=dt.timezone.utc).astimezone(ZoneInfo('America/New_York')).hour%4==0
def hand(o,part,A,say=print): # for the long runs: one file on a branch of its own
    p=W+'out/%s_%s%d.json'%(HAND,A,part);json.dump(o,open(p,'w'),separators=(',',':'))
    if os.environ.get('NOHAND'):return
    for k in range(4):
        try:import github;github.put('day.json',p,'%s_%s%d'%(HAND,A,part));say('handed to the long runs: part %d, %d KB'%(part,os.path.getsize(p)//1024));return
        except Exception as e:say('NOTE not handed on:',repr(e)[-160:]);time.sleep(5+5*k)
def go(): # from the end of the first day on, a day at a time. Every finished day is handed to the long runs at once
    import us;t0=time.time();say=lambda *a,**k:print(*a,flush=True);A=us.AREA;Z=dict(np.load(W+'go.npz'));T,HR=int(Z['T']),int(Z['HR']);made=str(Z['made']);rd=lambda n:json.load(open(W+'out/%s_%s.json'%(n,A)));CD=os.environ.get('CACHE') or W+'dl'
    E=Edges(W+'edges.json',T)
    try: # the last world run left its maps for days 2 to 5
        if not os.path.exists(W+'edges5.json'):
            import github;github.one('edges5.json',W+'edges5.json','edges5')
        B=Edges(W+'edges5.json',T)
        if max(B)>max(E):E=Far(E,B,HR-2);say('edges from the world run of',B.o['t0'],'for hours',E.from_,'to',max(E))
    except Exception as e:say('NOTE no edges for days 3 to 5:',repr(e)[-200:])
    H2=min(LAST,int(max(E)));ends=[h for h in range(48,LAST+1,24) if h<=H2] or [H2];say('strip',A,'goes on from hour',HR,'to',ends[-1],'edges from',E.o['t0']);w=rim(us.NY,us.NX);q=rd('rend');hand({'T':T,'made':made,'to':ends[-1],'day':rd('rday'),'end':{k:v for k,v in q.items() if k not in('s','s2')}},1,A,say);raw=W+'go.raw';env={'COLS':'4','COLOFF':str(T%3)}
    if not os.environ.get('NOCUR') and __import__('glob').glob(W+'cur_*.bin')+__import__('glob').glob(W+'cur*.npy'):os.environ['CURD']=W
    if not os.environ.get('NOSMOKE'):
        try:
            import fires;F_=fires.fetch(T,CD+'/fire',say)
            if F_ is not None:fires.write(W+'smoke3.dat',F_,us,None,T,say);env['SMOKE']=W+'smoke3.dat'
        except Exception as e:say('NOTE smoke not worked out:',repr(e)[:160])
    mem=Learn(rd('rmem'));KT=('T2','RH2','U10','V10','SLP','T850');nk=HR-24+1 # hours of the first day that are used again
    ff={k:[Z[k][:nk]] for k in KT};rr=[Z['rain'][:nk]];HH=list(range(24,HR+1));P=None;at_=[];r0=0.;last=HR;fast=float(Z['dt'])
    if 'P' in Z:P=cv2.resize(Z['P'].astype(np.float32),(Z['P'].shape[1]*4,Z['P'].shape[0]*4),interpolation=cv2.INTER_LINEAR);P=np.pad(P,((0,us.NY-P.shape[0]),(0,us.NX-P.shape[1])),mode='edge');say('rain of the mountains: %.0f%% left where it is cut most'%(100*P.min()))
    la,lo=us.LA[4::8,4::8],us.LO[4::8,4::8];s4=lambda a:cv2.resize(a.astype(np.float32),(us.NX,us.NY),interpolation=cv2.INTER_LINEAR);td=lambda t,rh:(lambda q:243.5*q/(17.67-q))(np.log(np.clip(rh,2,100)/100)+17.67*t/(t+243.5))
    try:import atstations;u_=atstations.unpack(json.load(open(W+'out/st1_%s.json'%A)));m_=np.stack([u_['la'],u_['lo'],u_['el']],1);y_,x_=us.ll2ij(m_[:,0],m_[:,1])
    except Exception as e:u_=None;say('NOTE no station forecasts of the later days:',repr(e)[:160])
    import prog;kp=prog.kept('on_keep.pkl') # days that were finished before the machine was restarted
    if kp and kp['T']==T:ff,rr,HH,at_,last,rt,raw=[kp[k] for k in('ff','rr','HH','at_','last','rt','raw')];say('NOTE started again: days to hour %d are there'%last)
    for day_,end in enumerate(ends,2):
        t1=time.time()
        if end<=last:continue
        if os.path.exists(raw) or not os.path.exists(W+'go2.raw'):
            with open(W+'go2.raw','wb') as o: # a kept state as us.c reads it: its weight first
                o.write(w.astype('<f4').tobytes())
                with open(raw,'rb') as i:__import__('shutil').copyfileobj(i,o,1<<24)
            os.remove(raw)
        raw=W+'gn.raw';g=None;env['INIT']=W+'go2.raw'
        if end<ends[-1]:env['SAVE']='%d=%s'%(end,raw)
        else:env.pop('SAVE',None)
        for k in range(2):
            d=fast if k==0 else {60.:40.,45.:30.}.get(fast,30.)
            try:g=us.run(E,T,[],hours=end,cache=CD,log=say,env=dict(env),start=last,nudge=False,radar=False,dt_=d)
            except Exception as e:say('REPAIR the way to hour %d did not work:'%end,repr(e)[:200]);continue
            if not g['stopped']:break
            say('REPAIR it broke off at hour',g['stopped'])
        os.remove(W+'go2.raw')
        if day_==2 and (g is None or (g['stopped'] or 99)<40):raise RuntimeError('no second day')
        if day_>2 and (g is None or g['stopped']):say('NOTE day %d did not work, the run ends at hour %d'%(day_,last));[hand({'T':T,'made':made,'none':1},x,A,say) for x in range(day_,len(ends)+2)];break
        n=min(len(g['hours']),int(g['stopped'] or 999)-last);H=[int(h) for h in g['hours'][:n]];say('hours %d to %d'%(H[0],H[-1]))
        dayfile(g,us,T,W+'out/rday%d_%s.json'%(day_,A));hand({'T':T,'made':made,'day%d'%day_:rd('rday%d'%day_)},day_,A,say)
        if u_ is not None:
            try: # every 6, later every 12 hours at the stations of the first day, for the library
                L_=[l for l in((30,36,42,48) if day_==2 else (end-12,end)) if H[0]<l<=H[-1]];q_=np.asarray(g['rain'],float);r_=atpoints(us,{**g,'rain':q_-q_[0]+(Z['rain'][min(HR-24,len(Z['rain'])-1)] if day_==2 else rt)},g,m_,x_,y_,L_,mem,T,first=last);at_.append((L_,r_))
                k_={k:np.concatenate([x[1][k] for x in at_]) for k in at_[0][1] if k not in('z','swe')};d_=json.dumps(atstations.rapid(A,T,made,sum([x[0] for x in at_],[]),m_,at_[0][1]['z'],at_[0][1]['swe'],k_,2));open(W+'out/st2_%s.json'%A,'w').write(d_);say('later days at %d stations: %d KB for the library'%(len(m_),len(d_)//1024))
            except Exception as e:say('NOTE station forecasts of day %d not kept:'%day_,repr(e)[:200])
        # the maps for the page: hour by hour to 48, every 3 hours from there on. What was learned for hour 24 stays in, less from day to day, and the rain of the mountains
        pick=[i for i in range(1,n) if day_==2 or H[i]%3==0];x_new={k:np.asarray(g[k],np.float32)[pick] for k in KT}
        for i,h in enumerate([H[p] for p in pick]):
            c=nextdays(Z,h,us) if 'mcm' in Z else [s4(mem.field(v,24,(T+h)%24,la,lo))*SH2[v]*.8**(day_-2) for v in range(3)];t=x_new['T2'][i];x=td(t,x_new['RH2'][i])+c[1];t=t+c[0];x=np.minimum(x,t);x_new['T2'][i]=t;x_new['RH2'][i]=np.clip(100*np.exp(17.67*x/(x+243.5)-17.67*t/(t+243.5)),2,100);q=np.hypot(x_new['U10'][i],x_new['V10'][i]);y=np.clip((q+c[2])/np.maximum(q,.5),.6,1.6);x_new['U10'][i]*=y;x_new['V10'][i]*=y
        r=np.maximum.accumulate(np.asarray(g['rain'][:n],np.float32),0);r=(r-r[0])*(1 if P is None else P);rr.append(rr[-1][-1]+r[pick])
        if day_==2:
            jump={v:round(float(np.sqrt(np.mean((x_new[v][0]-ff[v][0][-1])[20:-20,20:-20]**2))),2) for v in('T2','U10','SLP')};usual={v:round(float(np.sqrt(np.mean((x_new[v][1]-x_new[v][0])[20:-20,20:-20]**2))),2) for v in jump};say('change over the seam hour',jump,'the hour after',usual)
        for k in KT:ff[k].append(x_new[k])
        rt=(Z['rain'][min(HR-24,len(Z['rain'])-1)] if day_==2 else rt)+np.asarray(g['rain'][n-1],float)-np.asarray(g['rain'][0],float);HH+=[H[p] for p in pick];last=H[-1];g=x_new=None
        f_={k:np.concatenate(v) for k,v in ff.items()};f_.update(rain=np.concatenate(rr),hours=np.array(HH)-24,z=us.fixed()['z']);k=export(f_,us,us.L,T+24,made,W+'out/rapid2_%s.json'%A);say('day %d ready after %.0f s, %.0f s in all, maps to +%d h %d KB, rain since hour 24 %.2f mm'%(day_,time.time()-t1,time.time()-t0,last,k//1024,(f_['rain'][-1]-f_['rain'][0]).mean()));f_=None
        try:prog.keep('on_keep.pkl',dict(T=T,ff=ff,rr=rr,HH=HH,at_=at_,last=last,rt=rt,raw=raw))
        except Exception as e:say('NOTE this day not kept for a restart:',repr(e)[:120])
        if last<end:break
    if os.path.exists(W+'on_keep.pkl'):os.remove(W+'on_keep.pkl')
    if os.path.exists(W+'gn.raw'):os.remove(W+'gn.raw')
    say('READY TO SAVE 48 h, %.0f s'%(time.time()-t0),iso(T),'to +%d h'%last)
class Lessons: # mos.py for this run: the model at the stations hour by hour, the corrections there and on the maps
    ST=3
    def __init__(s,us,M,ff,f,k0,T,TM,MT,m,x,y,say,old=None):
        from scipy.ndimage import map_coordinates
        s.us,s.M,s.k0=us,M,k0;nh=len(ff['T2']);s.nh=min(nh,25);ka=k0+int(TM-T);assert ka>=0,'the run starts after the last reports'
        pt=lambda a:map_coordinates(np.asarray(a,np.float32),[y,x],order=1);z=pt(f['z']);h=m[:,2];s.td=lambda t,rh:(lambda q:243.5*q/(17.67-q))(np.log(np.clip(rh,2,100)/100)+17.67*t/(t+243.5));nc=len(f['columns'])
        def peak(a,l,w): # as in main(): on ridges the model's own air
            q=[us.on_peaks(a,f['columns'][min(n,nc-1)],f['z'],z,y,x,h,w) for n in sorted({l//3,-(-l//3)})];return q[0] if len(q)==1 else q[0]+(q[1]-q[0])*(l%3)/3
        def one(k):
            l=max(k-k0,0);return peak(pt(f['T2'][k]),l,False),pt(s.td(f['T2'][k],f['RH2'][k]))+(z-h)*.0065*.3,peak(pt(np.hypot(f['U10'][k],f['V10'][k])),l,True)
        R=np.array([one(k0+l) for l in range(s.nh)]);g=lambda n,q=1.:np.stack([pt(f[n][k0+l])*q for l in range(s.nh)]) if f.get(n) is not None else np.full((s.nh,len(m)),np.nan,np.float32);A=one(ka) if ka!=k0 else R[0]
        sn=pt(f['swe'][k0])>3 if f.get('swe') is not None else np.zeros(len(m),bool)
        M.start(T,TM,MT,m[:,0],m[:,1],h,h-z,sn,dict(T=R[:,0],D=R[:,1],S=R[:,2],Ts=g('Tskin'),T8=g('T850'),cl=g('cloud'),pb=g('pbl'),lw=g('lwdown'),T0=A[0],D0=A[1],S0=A[2],U=g('U10'),V=g('V10'),**({n:np.stack([old.points(k,l,y,x) for l in range(s.nh)]) for k,n in enumerate(('x6','x12'))} if old else {})));s.old=old
        a=s.ST//2;s.J=np.arange(a,us.NY,s.ST);s.I=np.arange(a,us.NX,s.ST);s.cut=lambda q:np.asarray(q,np.float32)[a::s.ST,a::s.ST].ravel();s.A0=[s.cut(f['T2'][ka]),s.cut(s.td(f['T2'][ka],f['RH2'][ka])),s.cut(np.hypot(f['U10'][ka],f['V10'][ka]))];s.kept_=[];s.sn=s.cut(f['swe'][k0])>3 if f.get('swe') is not None else np.zeros(len(s.J)*len(s.I),bool)
        M.places(s.cut(us.LA),s.cut(us.LO),s.cut(f['z']),s.cut(cv2.blur(np.asarray(us.fixed()['land'],np.float32),(3,3))),s.A0[0],s.cut(f['cloud'][min(k0+1,len(f['cloud'])-1)]) if f.get('cloud') is not None else None,s.A0[2]);s.max=np.zeros(3);X,Y=np.meshgrid((np.arange(us.NX)-a)/s.ST,(np.arange(us.NY)-a)/s.ST);s.X,s.Y=X.astype(np.float32),Y.astype(np.float32);s.gy,s.gx=[q.ravel() for q in np.meshgrid(s.J,s.I,indexing='ij')]
        c=M.at(min(3,s.nh-1))[0];assert np.isfinite(c).mean()>.9,'corrections missing';say('correction 3 hours ahead at %d stations, mean size %s'%(len(m),' '.join('%.2f'%np.nanmean(np.abs(q)) for q in c)))
    def at(s,l):return np.nan_to_num(s.M.at(min(l,24))[0]) if l else np.zeros((3,len(s.M.ix)))
    def maps(s,l,ff,f): # before the corrected hour is written into ff
        q=min(max(l,1),s.nh-1);k=s.k0+q;g=lambda n:s.cut(f[n][k]) if f.get(n) is not None else np.full(len(s.sn),np.nan,np.float32)
        if l==0:s.c1=None
        if q==1 and getattr(s,'c1',None) is not None:c=s.c1
        elif l>q and s.kept_:c=s.kept_[-1].reshape(3,-1) # past the last hour: as there
        else:
            t,rh,u,v=[s.cut(ff[n][q]) for n in('T2','RH2','U10','V10')];c=s.M.grid(q,dict(T=t,D=s.td(t,rh),S=np.hypot(u,v),Ts=g('Tskin'),T8=g('T850'),cl=g('cloud'),pb=g('pbl'),lw=g('lwdown'),T0=s.A0[0],D0=s.A0[1],S0=s.A0[2],**({n:s.old.points(i_,q,s.gy,s.gx) for i_,n in enumerate(('x6','x12'))} if s.old else {})),s.sn,u,v);s.c1=c if q==1 else None
        assert np.isfinite(c).all();sh=(len(s.J),len(s.I));s.kept_+=[c.reshape(3,*sh)] if len(s.kept_)==l else [];return [cv2.remap(x.reshape(sh),s.X,s.Y,cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE)*(.5 if l==0 else 1) for x in c]
def nextdays(Z,h,us): # what was learned at the stations goes on after the first day: the correction of the same hour of the day before, half of it (wind .9), less from day to day. Tested on 30 h to 48 h ahead
    C,st=Z['mcm'],int(Z['mcs']);a=st//2;q=(h-1)%24+1;w=float(np.clip((30-h)/6,0,1));x=w*C[24].astype(np.float32)+(1-w)*C[q].astype(np.float32);X,Y=np.meshgrid((np.arange(us.NX)-a)/st,(np.arange(us.NY)-a)/st);return [cv2.remap(x[v],X.astype(np.float32),Y.astype(np.float32),cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE)*(w+(1-w)*(.5,.5,.9)[v])*.8**max((h-25)//24,0) for v in range(3)]
def atpoints(us,ff,f,m,x,y,L_,mem,T,first=0,cor=None): # the forecast at the stations m for the hours L_; ff: fields after the start, f: the run as it came out (its first hour is hour "first")
    from scipy.ndimage import map_coordinates
    pt=lambda a:map_coordinates(np.asarray(a,float),[y,x],order=1);z=pt(f['z']);h=m[:,2];td=lambda t,rh:(lambda q:243.5*q/(17.67-q))(np.log(np.clip(rh,2,100)/100)+17.67*t/(t+243.5));k0=list(f['hours']).index(0) if first==0 and 0 in list(f['hours']) else 0;o={k:[] for k in 'T D Ts T8 P R Sn S U V cl pb lw cT cD cS'.split()}
    for l in L_:
        i=l-first;C=f['columns'][min(int(round(i/3)),len(f['columns'])-1)];t=pt(ff['T2'][i]);w=pt(np.hypot(ff['U10'][i],ff['V10'][i]));c=cor.at(l) if cor and l<=24 else [mem.field(v,min(l,24),(T+l)%24,m[:,0],m[:,1]) for v in range(3)]
        g=lambda k,q=1:pt(f[k][k0+i])*q if k in f and f[k] is not None else np.full(len(m),np.nan)
        for k,v in dict(T=us.on_peaks(t,C,f['z'],z,y,x,h),D=pt(td(ff['T2'][i],ff['RH2'][i]))+(z-h)*.0065*.3,Ts=g('Tskin'),T8=pt(ff['T850'][i]),P=pt(ff['SLP'][i]),R=pt(ff['rain'][i]),Sn=g('snow'),S=us.on_peaks(w,C,f['z'],z,y,x,h,True),U=pt(ff['U10'][i]),V=pt(ff['V10'][i]),cl=g('cloud'),pb=g('pbl'),lw=g('lwdown'),cT=c[0],cD=c[1],cS=c[2]).items():o[k].append(v)
    return {**{k:np.array(v) for k,v in o.items()},'z':z,'swe':pt(f['swe'][k0]) if 'swe' in f and f['swe'] is not None else np.full(len(m),0.)}
HKEEP,HKEEP2=12,1 # hourly runs and 5-day runs in the database of the page (100 MB at most); the 5-day runs of three days lie as files beside the page (us/rold), GitHub keeps three days of both
def writes(fn,q=''): # q='2': the way to 48 hours. fn: saved answer of db_list on the page's collection "us". Prints the files arguments for db_write_files: the pieces first, the record that names them last
    A=os.environ['AREA'];U={}
    if fn!='none' and os.path.exists(fn):
        for l in open(fn):
            try:d=json.loads(l)
            except Exception:continue
            if 'id' in d:U[d['id']]=d
    old=(U.get('rmeta%s_%s'%(q,A)) or {}).get('data') or {};t=open(W+'out/rapid%s_%s.json'%(q,A)).read();D=json.loads(t);P=[t[i:i+228000] for i in range(0,len(t),228000)];o=lambda p,f:{'op':'set','path':'us/'+p,'file_path':W+'out/'+f,**({'ifVersion':U[p]['version']} if p in U else {})};X=[]
    # every run lies under a name of its own in the collection "arch" (R...), written once; the list "hist" names those of the last hours, newest first. What falls off the list is deleted
    tf=W+'out/rh_%s%s.json'%(A,q);tried=json.load(open(tf)) if os.path.exists(tf) else [];rid='R%s%s_%d'%(A,q,int(time.time()));json.dump(tried+[[rid,len(P)]],open(tf,'w'))
    for i,p in enumerate(P):n='%s_%d'%(rid,i);json.dump({'made':D['made'],'i':i,'s':p},open(W+'out/rh_'+n+'.json','w'));X.append({'op':'set','path':'arch/'+n,'file_path':W+'out/rh_'+n+'.json'})
    for i in range(0,len(X),4):print('CALL',i//4+1,json.dumps(X[i:i+4]))
    try:x=json.load(open(W+'out/rmem_%s.json'%A))['rain'];hr=x['rv'] if x.get('rh') and not q else None;import quick;y=json.load(open(W+'out/rmem_%s.json'%A));qk=quick.page(y.get('qk') or {},x.get('rq') or {},max([int(h) for h in [*(y.get('qk') or {}),*(x.get('rq') or {})]] or [0])) if not q else None # the rain scores of Rapid and HRRR, for the page
    except Exception:hr=qk=None
    H=[h for h in old.get('hist') or [] if h.get('id') and h['id']!=rid];again=[h for h in H if h['t0']==D['t0']];H=[{'id':rid,'t0':D['t0'],'made':D['made'],'parts':len(P),**({'to':24+int(D['n'])} if q else {})}]+[h for h in H if h['t0']!=D['t0']];H.sort(key=lambda h:h['t0'],reverse=True);K=HKEEP2 if q else HKEEP
    json.dump({'area':A,'t0':D['t0'],'made':D['made'],'done':dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),'parts':len(P),'id':rid,'hist':H[:K],**({'hr':hr} if hr else {}),**({'qk':qk} if qk else {})},open(W+'out/rmeta%s_%s.json'%(q,A),'w'));print('LAST CALL',json.dumps([o('rmeta%s_%s'%(q,A),'rmeta%s_%s.json'%(q,A))]))
    known={h['id'] for h in H}
    for id_,n in [(h['id'],h['parts']) for h in H[K:]+again]+[(a_,n_) for a_,n_ in tried if a_ not in known]:print('THEN',json.dumps([{'op':'delete','path':'arch/%s_%d'%(id_,i),'ifVersion':1} for i in range(n)]))
if __name__=='__main__':
    if len(sys.argv)>2 and sys.argv[1]=='writes':
        try:import github;print=github.tee
        except Exception as e:print('NOTE no github.py:',repr(e)[:80])
        writes(sys.argv[2],sys.argv[3] if len(sys.argv)>3 else '')
    elif sys.argv[1:2]==['on']:
        try:import prog;t_,n_,_=prog.alive(os.environ['AREA']+'5');prog.start(os.environ['AREA']+'5',t_,n_)
        except Exception as e:print('NOTE no progress:',repr(e)[:160],flush=True)
        try:go()
        except Exception as e:__import__('traceback').print_exc();print('NO 48 HOURS:',repr(e)[:300],flush=True)
    else:
        try: # how far the run is, for the page; and whether the machine was restarted under way: then it goes on as the run of the same hour
            import prog
            if not os.environ.get('NOPROG'):
                t_,n_,w_=prog.alive(os.environ['AREA']);prog.start(os.environ['AREA'],t_,n_)
                if n_:os.environ['NOW']=w_;print('NOTE started again after a restart of the machine: goes on as the run of',w_,flush=True)
        except Exception as e:print('NOTE no progress:',repr(e)[:160],flush=True)
        main()
