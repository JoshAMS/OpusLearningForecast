"""What OLF-Rapid learns at every station from its own misses (1 Jan 2027). It uses nothing but OLF's own forecasts and measured weather.
The miss of the coming hours (measured minus forecast) is worked out by a regression, one for each lead and for temperature, dew point and wind, from: what the station shows now against the start of the run (carried
forward with a weight that fades with the lead), how much the model itself moves away from its start, the miss of the same hour yesterday, the steady miss of the station, the same things at the stations around it
(by distance and height), and what the model says about sky, inversion, wind, snow and ground. Two sets of numbers: for places with a station and for places without one; the maps use the second and go over to
the first close to a station. The numbers are learned hour by hour from the forecasts that have come due (half of it forgotten in HALF days), starting from those of mos0.json (fitted on 30 Dec to 1 Jan).
Mos(memory).update(MT,T): forecasts that have come due; .start(...), .at(lead), .grid(...): the corrections; .keep(...): what is to be checked later; .out(): memory."""
import json,os,base64,lzma,datetime as dt,numpy as np
W_=os.path.dirname(os.path.abspath(__file__))+'/';H0=dt.datetime(1970,1,1)
LE=(1,2,3,6,9,12,18,24);HALF=5.;RIDGE=400.;NB=32;TRAIN=120;LIM=(12.,14.,12.);CAPS=(6.,6.,4.);KH=26 # hours of misses kept
KER=((25.,150.,.3),(80.,250.,1.),(300.,600.,3.)) # reach in km, in metres of height, weight of "no miss": near, middle, wide
b85=lambda a:base64.b85encode(lzma.compress(np.ascontiguousarray(a).tobytes(),preset=6)).decode()
def u85(s,t,sh):return np.frombuffer(lzma.decompress(base64.b85decode(s)),t).reshape(sh).copy()
def q8(x,st):return np.where(np.isfinite(x),np.clip(np.rint(np.nan_to_num(x)/st),-127,127),-128).astype(np.int8)
def d8(x,st):return np.where(x==-128,np.nan,x*np.float32(st)).astype(np.float32)
def sun(h,la,lo): # sine of the height of the sun, h: hours since 1970
    t=H0+dt.timedelta(hours=float(h));d=-.409*np.cos(2*np.pi*(t.timetuple().tm_yday+10)/365.25);a=np.radians(la);return np.sin(a)*np.sin(d)+np.cos(a)*np.cos(d)*np.cos(np.radians((h%24)*15+lo-180))
# ---- the numbers that go into the regression ----
RUN=('T0','D0','S0');PHY=(('T',.05),('D',.05),('S',.05),('Ts',.1),('T8',.1),('cl',.01),('pb',20.),('lw',2.)) # of the model, at each hour
OR=('m','now','mean','ar');OL=('ys','y12','yp','te');NR=('ms','mm','mb','nowm','means','meanm','arm','mk','ark');NL=('ysn','ym','yb','ypM','teM','aru') # own station: of the run, of the hour; stations around: of the run, of the hour
SH='1 d dT dD day ngt tnd inv gs cl pb lw dep S3 calm zp zn sn ninv nclr ncalm nlw ngs dcl dsn dgs ddep ndep nzn nzp el T Dw x6 x12 dx6 dx12'.split();HN=('c1','s1','c2','s2')
OWN=['o_'+k for k in OR+OL]+['o_mT','o_mD'];NEI=['n_'+k for k in NR+NL]+['n_mT','n_mD']
HX=('d','inv','cl');HO=('o_m','o_ys','o_yp','o_te');HXN=('n_mm','n_ym','n_ypM','n_teM')
NAMES=SH+list(HN)+[a+'*'+h for a in HX for h in HN]+OWN+[a+'*'+h for a in HO for h in HN]+NEI+[a+'*'+h for a in HXN for h in HN];P=len(NAMES)
ISO=np.array([k.startswith('o_') for k in NAMES]);ISN=np.array([k.startswith('n_') for k in NAMES]);SETS={'own':np.where(ISO|~(ISO|ISN)|np.isin(NAMES,['n_ms','n_mm','n_mb','n_nowm','n_ym','n_yb','n_meanm','n_arm','n_aru','n_mk','n_ark']))[0],'map':np.where(~ISO)[0]}
def table(v,V,f,la,lo,el,z,sn,nb,own=None): # f: the model {T D S Ts T8 cl pb lw at the hour V, T0 D0 S0 at the start}; z: height above the ground of the model; nb, own: {name: [3,n]} -> [n,P]
    nn=np.nan_to_num;n=len(la);la=np.asarray(la,np.float32);lo=np.asarray(lo,np.float32);s=sun(V,la,lo).astype(np.float32);day=np.clip(s*4,0,1);ngt=np.clip(-s*4,0,1);T,D,S=f['T'],f['D'],f['S'];lw=np.clip((nn(f['lw'],nan=250.)-5.67e-8*(T+273.15)**4)/50,-3,1);cl=nn(f['cl'],nan=.5);inv=np.clip(nn(f['T8']-T),-15,15)/5;gs=np.clip(nn(f['Ts']-T),-8,8)/3
    dep=np.clip(T-D,0,25)/8;calm=np.clip(1-S/3,0,1);z=np.clip(nn(z),-500,500)/200;zp,zn=np.maximum(z,0),np.minimum(z,0);dd=[f[k+'0']-f[k] for k in 'TDS'];X=np.zeros((n,P),np.float32);ix={k:i for i,k in enumerate(NAMES)}
    o=dict(zip(SH,(1.,dd[v],dd[0],dd[1],day,ngt,(sun(V+1,la,lo)-sun(V-1,la,lo))*2,inv,gs,cl,np.clip(nn(f['pb'],nan=300.)/1000,0,2),lw,dep,S/3,calm,zp,zn,sn*1.,ngt*inv,ngt*(1-cl),ngt*calm,ngt*lw,ngt*gs,day*cl,day*sn,day*gs,day*dep,ngt*dep,ngt*zn,ngt*zp,nn(el)/1500,T/10,D/10)));a=((V%24)+lo/15)%24*2*np.pi/24;h=dict(zip(HN,(np.cos(a),np.sin(a),np.cos(2*a),np.sin(2*a))));o.update(h)
    if v==2:o['dT'],o['dD']=dd[0],dd[1]
    for k in('x6','x12'):q=np.clip(nn(f[k][v]),-8,8) if k in f else np.zeros(n,np.float32);o[k]=q;o['d'+k]=q*day # what the runs 6 and 12 hours older say for this hour, against this one
    for p,A,K in(('o_',own,OR+OL),('n_',nb,NR+NL)):
        if A is None:continue
        yp,te,day_=('yp','te',('ys','y12','yp')) if p=='o_' else ('ypM','teM',('ysn','ym','yb','ypM'));same=1/(1+(nn(A[yp][0])/5)**2+(nn(A[yp][1])/7)**2) # other air than yesterday at this hour: what was missed then says little
        for k in K:x=nn(A[k][v]);o[p+k]=x*same if k in day_ else x/(1+(x/6)**2) if k==te else x
        o[p+'mT'],o[p+'mD']=[nn(A['m' if p=='o_' else 'mm'][q]) for q in(0,1)]
    for k,x in o.items():X[:,ix[k]]=x
    for g,on in((HX,1),(HO,own is not None),(HXN,nb is not None)):
        if on:
            for q in g:
                for k in HN:X[:,ix[q+'*'+k]]=X[:,ix[q]]*h[k]
    return X
SC=np.ones(P,np.float32)
for i_,k_ in enumerate(NAMES):SC[i_]=2. if k_[:2] in('o_','n_') or k_ in('x6','x12','dx6','dx12') or k_[0]=='d' and (len(k_)<3 or k_[1]=='*') else 1. # usual size
# ---- stations around a place ----
class Near:
    def __init__(s,la,lo,el,LA=None,LO=None,Z=None): # stations; places (none: the stations themselves, each without itself)
        from scipy.spatial import cKDTree
        u=lambda a,o:np.stack([np.cos(np.radians(a))*np.cos(np.radians(o)),np.cos(np.radians(a))*np.sin(np.radians(o)),np.sin(np.radians(a))],-1)*6371.;t=cKDTree(u(la,lo));self=LA is None
        if self:LA,LO,Z=la,lo,el
        k=min(NB+self,len(la));d,i=t.query(u(LA,LO),k=k);d,i=d.reshape(len(LA),-1),i.reshape(len(LA),-1)
        if self:own=i==np.arange(len(la))[:,None];d=np.where(own,1e6,d)
        dz=np.abs(np.nan_to_num(np.asarray(el)[i])-np.nan_to_num(np.asarray(Z))[:,None]);s.i=i;s.W=[np.where(d<6*L,np.exp(-d/L-dz/H),0).astype(np.float32) for L,H,_ in KER];s.w1=np.exp(-d/12.-dz/100.).astype(np.float32);s.d0=d.min(1)
        s.ns=len(la);s.R=None
    def only(s,i):s.i=s.i[i];s.W=[w[i] for w in s.W];s.w1=s.w1[i]
    def mean(s,x,k,c): # weighted mean of x [...,stations] around each place, pulled to 0 by the weight c
        if s.R is None:
            from scipy.sparse import csr_matrix;p=np.arange(0,s.i.size+1,s.i.shape[1]);s.R=[csr_matrix((w.ravel(),s.i.ravel(),p),shape=(len(s.i),s.ns)) for w in s.W+[s.w1]]
        y=np.asarray(x,np.float32).reshape(-1,s.ns).T;ok=np.isfinite(y);return ((s.R[k]@np.where(ok,y,0))/(s.R[k]@ok.astype(np.float32)+c)).T.reshape(np.shape(x)[:-1]+(-1,))
    def __call__(s,x,k):return s.mean(x,k,KER[k][2]) # mean of x around, weak where little is known
    def close(s,x):return s.mean(x,3,.25) # what is left over at stations close by
# ---- how alike the misses of two places are (fitted on runs of 30 and 31 December 2026, per variable): share and reach (km) of a near and of a wide part, then how fast likeness falls with the difference in warmth brought to one height (C),
# in the model's cloud, in wind (m/s) and in the error of the model's height (m). With it the misses of all stations are carried to a place by optimal interpolation
LIKE=((.54,340.,.05,1e6,10.6,1.3,1e4,190.),(.52,63.5,.28,877.,1e4,1e4,1e4,1e4),(.31,59.6,.23,545.,39.5,1e4,26.6,67.7))
def alike(v,A,B): # A, B: dict(xy=km, th, cl, S, ze) of places -> [A,B]
    a0,L,a1,L1,hT,hc,hS,hz=LIKE[v];d=np.sqrt(np.maximum(((A['xy'][:,None]-B['xy'][None])**2).sum(-1),0));ab=lambda k:np.abs(A[k][:,None]-B[k][None]);return (a0*np.exp(-d/L)+a1*np.exp(-d/L1))*np.exp(-ab('th')/hT-ab('cl')/hc-ab('S')/hS-ab('ze')/hz)
KEY=lambda la,lo:list(zip(np.rint(np.asarray(la)*100).astype(int).tolist(),np.rint(np.asarray(lo)*100).astype(int).tolist()))
class Mos:
    def __init__(s,m=None,prior=True):
        m=m or {};s.need=prior;n=m.get('n',0);st=u85(m['st'],'<i2',(3,n)).astype(np.float32) if n else np.zeros((3,0),np.float32);s.la,s.lo,s.el=st[0]/100,st[1]/100,st[2];s.t=m.get('t');s.h3,s.h12=[d8(u85(m[k],np.int8,(KH,3,n)),.1) if k in m else np.full((KH,3,n),np.nan,np.float32) for k in('h3','h12')] # misses at hour t-KH+1 ... t
        s.hc=d8(u85(m['hc'],np.int8,(3,3,n)),.1) if 'hc' in m else np.full((3,3,n),np.nan,np.float32) # misses of the corrected forecasts 3 hours ahead, hours t-2 ... t
        s.mA,s.mB=[u85(m[k],'<f2',(3,n)).astype(np.float32) if k in m else np.zeros((3,n),np.float32) for k in('mA','mB')];s.seen=u85(m['seen'],'<i4',(n,)) if 'seen' in m else np.zeros(n,np.int32);s.pend=m.get('p',[]);s.tr=m.get('tr',[]);tu=np.triu_indices(P);s.N=np.zeros((8,3));s.A=np.zeros((8,3,P,P));s.b=np.zeros((8,3,P));s.score=m.get('score') or {};s.b0=np.zeros((2,8,3,P),np.float32)
        if prior:
            try:
                q=json.load(open(W_+'mos0.json'))
                if q['names']==NAMES:s.b0=u85(q['b'],'<f4',(2,8,3,P))
            except Exception as e:print('NOTE no first numbers for the lessons at stations:',repr(e)[:120])
        if 'A' in m and m.get('names')==hash_(NAMES):
            s.N=np.array(m['N'],float);d=u85(m['dg'],'<f4',(8,3,P)).astype(float);c=u85(m['A'],'<i2',(8,3,len(tu[0])))/2000.;s.b=u85(m['b'],'<f4',(8,3,P)).astype(float)
            A=np.zeros((8,3,P,P));A[...,tu[0],tu[1]]=c;A=A+np.triu(A.transpose(0,1,3,2).swapaxes(-1,-2),1).swapaxes(-1,-2) if 0 else A;A=np.triu(A)+np.swapaxes(np.triu(A,1),-1,-2);g=np.sqrt(np.maximum(d,1e-9));s.A=A*g[...,None]*g[...,None,:]
        elif m.get('tr'):s.tr=[] # other numbers than now
    def out(s):
        n=len(s.la);tu=np.triu_indices(P);d=np.einsum('...ii->...i',s.A);g=np.sqrt(np.maximum(d,1e-9));c=(s.A/(g[...,None]*g[...,None,:]))[...,tu[0],tu[1]]
        return {'n':n,'t':s.t,'st':b85(np.rint(np.stack([s.la*100,s.lo*100,np.nan_to_num(s.el)])).astype('<i2')),'h3':b85(q8(s.h3,.1)),'h12':b85(q8(s.h12,.1)),'hc':b85(q8(s.hc,.1)),'mA':b85(s.mA.astype('<f2')),'mB':b85(s.mB.astype('<f2')),'seen':b85(s.seen.astype('<i4')),'p':s.pend,'tr':s.tr,'N':np.round(s.N,1).tolist(),'dg':b85(d.astype('<f4')),'A':b85(np.rint(c*2000).astype('<i2')),'b':b85(s.b.astype('<f4')),'names':hash_(NAMES),'score':s.score}
    def join(s,la,lo,el,T): # places of these stations in the list; new ones are added
        K={k:i for i,k in enumerate(KEY(s.la,s.lo))};q=KEY(la,lo);new=[i for i,k in enumerate(q) if k not in K]
        if new:
            a=lambda x:np.concatenate([x,np.full(x.shape[:-1]+(len(new),),np.nan,x.dtype)],-1);z=lambda x:np.concatenate([x,np.zeros(x.shape[:-1]+(len(new),),x.dtype)],-1)
            for j,i in enumerate(new):K[q[i]]=len(s.la)+j
            s.la,s.lo,s.el=[np.concatenate([x,np.asarray(y)[new]]).astype(np.float32) for x,y in((s.la,la),(s.lo,lo),(s.el,el))];s.hc=a(s.hc);s.h3,s.h12,s.mA,s.mB,s.seen=a(s.h3),a(s.h12),z(s.mA),z(s.mB),z(s.seen)
        ix=np.array([K[k] for k in q],int);s.seen[ix]=T;e=np.asarray(el,np.float32);s.el[ix]=np.where(np.isfinite(e),e,s.el[ix]);return ix
    def measured(s,a): # a: METAR table -> [3, stations of the list]
        q={k:i for i,k in enumerate(KEY(a[:,0],a[:,1]))};i=np.array([q.get(k,-1) for k in KEY(s.la,s.lo)],int);o=np.stack([a[:,3],a[:,4],np.hypot(a[:,5],a[:,6])]).astype(np.float32);return np.where(i>=0,o[:,i],np.nan).astype(np.float32)
    def update(s,MT,T): # forecasts that have come due up to hour T
        if s.t is None:s.t=int(T)
        sh=int(T)-s.t
        if sh>0:
            for k in('h3','h12'):x=getattr(s,k);y=np.full_like(x,np.nan);y[:max(KH-sh,0)]=x[sh:] if sh<KH else 0;setattr(s,k,y)
            y=np.full_like(s.hc,np.nan);y[:max(3-sh,0)]=s.hc[sh:] if sh<3 else 0;s.hc=y;s.t=int(T)
        s.O={};n=len(s.la);done=0
        ob=lambda h:s.O[h] if h in s.O else s.O.setdefault(h,s.measured(MT[h])) if h in MT else None
        keep=[]
        for p in s.pend: # every station, 3 and 12 hours ahead
            F=u85(p['f'],'<i2',(len(p['l']),3,p['n']))*np.float32(.05);ix=u85(p['i'],'<i2',(p['n'],)).astype(int);C=d8(u85(p['c'],np.int8,(len(p['l']),3,p['n'])),.05);left=[]
            for j,l in enumerate(p['l']):
                h=p['t']+l
                if h>T or h in MT or h>T-3: # waits for reports that are not out yet
                    if h not in MT:left.append(j);continue
                    o=ob(h)
                    if o is None or h<=T-KH:continue
                    e=o[:,ix]-F[j];e=np.where(np.abs(e)<np.array(LIM)[:,None],e,np.nan);x=s.h3 if l<=6 else s.h12;x[h-s.t+KH-1][:,ix]=np.where(np.isfinite(e),e,x[h-s.t+KH-1][:,ix]);g=np.isfinite(e)
                    if l==3 and h>s.t-3:s.hc[h-s.t+2][:,ix]=e-C[j]
                    s.mA[:,ix]=s.mA[:,ix]*.99+np.nan_to_num(e);s.mB[:,ix]=s.mB[:,ix]*.99+g;done+=1
                    for v in range(3):
                        c=g[v]&np.isfinite(C[j,v]) # was it better with the correction?
                        if c.sum()>20:k='%s%d'%('TDS'[v],l);z=s.score.get(k,[0,0,0]);s.score[k]=[round(.97*z[0]+float(np.abs(e[v,c]).mean()),3),round(.97*z[1]+float(np.abs(e[v,c]-C[j,v,c]).mean()),3),round(.97*z[2]+1,3)]
            if left:keep.append({**p,'l':[p['l'][j] for j in left],'f':b85(np.rint(F[left]/.05).astype('<i2')),'c':b85(q8(C[left],.05))} if len(left)<len(p['l']) else p)
        s.pend=keep;keep=[];nt=0
        for p in s.tr: # the rows for the regression
            left={}
            for l,x in p['l'].items():
                h=p['t']+int(l)
                if h not in MT:
                    if h>T-3:left[l]=x
                    continue
                f=s.opened(p,x);ix=f.pop('ix');o=ob(h)[:,ix];j=LE.index(int(l))
                for v in range(3):
                    y=o[v]-f['f']['TDS'[v]];k=np.isfinite(y)&(np.abs(y)<LIM[v])&np.isfinite(f['own']['m'][v])
                    if k.sum()<10:continue
                    X=table(v,h,f['f'],s.la[ix],s.lo[ix],s.el[ix],f['z'],f['sn'],f['nb'],f['own'])[k]/SC;y=y[k];w=np.clip(1.5/np.maximum(np.abs(y),1.5),0,1);g=.5**(1/(24*HALF)) if int(l)<12 else .5**(1/(8*HALF));Xw=X*w[:,None];s.A[j,v]=s.A[j,v]*g+Xw.T@X;s.b[j,v]=s.b[j,v]*g+Xw.T@y;s.N[j,v]=s.N[j,v]*g+w.sum();nt+=int(k.sum())
            if left:keep.append({**p,'l':left})
        s.tr=keep;return 'STATIONS %d known, %d hours of forecasts come due, %d rows learned from; miss without and with: %s'%(len(s.la),done,nt,'; '.join('%s %.2f -> %.2f'%(k,z[0]/z[2],z[1]/z[2]) for k,z in sorted(s.score.items()) if z[2]>1) or 'not yet')
    def seed(s,pend,MT,T): # the first hour with this file: the misses of the last day from the forecasts that Rapid has kept so far (300 stations)
        u=lambda x,t,sh:np.frombuffer(base64.b64decode(x),t).reshape(sh);s.t=int(T);s.O={};k_=0
        for p in pend:
            if p.get('wv')!=2:continue
            la,lo=u(p['la'],'<i2',(-1,))/100.,u(p['lo'],'<i2',(-1,))/100.;n=len(la);F=u(p['f'],'<i2',(len(LE),3,n))/50.
            for l in(3,12):
                h=p['t0']+l
                if h in MT and T-KH<h<=T:
                    ix=s.join(la,lo,np.full(n,np.nan),T);o=s.measured(MT[h]);e=o[:,ix]-F[LE.index(l)];e=np.where(np.abs(e)<np.array(LIM)[:,None],e,np.nan).astype(np.float32);(s.h3 if l==3 else s.h12)[h-s.t+KH-1][:,ix]=e;s.mA[:,ix]=s.mA[:,ix]*.99+np.nan_to_num(e);s.mB[:,ix]=s.mB[:,ix]*.99+np.isfinite(e);k_+=1
        return 'STATIONS first hour: %d hours of earlier forecasts taken in at %d stations'%(k_,len(s.la))
    def trust(s,v,l): # turned down when it does not help
        z=s.score.get('%s%d'%('TDS'[v],3 if l<=6 else 12))
        if not z or z[2]<4:return .8
        return float(np.clip(.5+8*(1-z[1]/max(z[0],1e-6)+.03),.0,1.)) # worse by 9 %: off; as good: three quarters; 4 % better: all
    def beta(s,which,v,l): # numbers for lead l, between those of the two leads around it
        j=int(np.clip(np.searchsorted(LE,l),1,7));w=float(np.clip((l-LE[j-1])/(LE[j]-LE[j-1]),0,1));r=0
        for q,c in((j-1,1-w),(j,w)):
            if c>0:
                k=(which,v,q)
                if k not in s.B:ix=SETS[which];b0=s.b0[int(which=='map'),q,v][ix].astype(float);A=s.A[q,v][np.ix_(ix,ix)];s.B[k]=b0+np.linalg.solve(A+np.eye(len(ix))*RIDGE*max(LE[q]/3,1),s.b[q,v][ix]-A@b0)
                r=r+c*s.B[k]
        return r
    # ---- this run ----
    def start(s,T,a,MT,la,lo,el,z,sn,F): # a: last hour with reports; F: {name: [hours 0.., stations]} the model at the stations and T0 D0 S0 at hour a
        if s.need and not s.b0.any() and s.N.max()<1000:raise RuntimeError('nothing to start from: mos0.json is missing')
        s.B={};s.T,s.a=int(T),int(a);s.ix=ix=s.join(la,lo,el,int(T));s.F,s.z,s.sn=F,np.asarray(z,np.float32),np.asarray(sn,bool);n=len(s.la);s.O={};ob=lambda h:s.O[h] if h in s.O else s.O.setdefault(h,s.measured(MT[h]) if h in MT else np.full((3,n),np.nan,np.float32));s.ob=ob
        g=lambda x:np.nan_to_num(x[...,ix]);f=lambda x:x[...,ix];m=np.full((3,len(ix)),np.nan,np.float32);M0=np.stack([F[k] for k in RUN]);m=ob(s.a)[:,ix]-M0;m=np.where(np.abs(m)<np.array(LIM)[:,None],m,np.nan);hh=lambda x,h:x[h-s.t+KH-1][:,ix] if 0<=h-s.t+KH-1<KH else np.full((3,len(ix)),np.nan,np.float32);s.hh=hh
        mean=np.where(s.mB[:,ix]>2,s.mA[:,ix]/(s.mB[:,ix]+4),np.nan);s.M0=M0;s.near=Near(s.la[ix],s.lo[ix],s.el[ix]);N=s.near;s.here=s.place(la,lo,np.nan_to_num(np.asarray(el,np.float32)),F['T0'],F['cl'][min(1,len(F['cl'])-1)],F['S0'],s.z);s.C=[alike(v,s.here,s.here) for v in range(3)];s.inv={};now=hh(s.h3,s.a);ar=s.hc[s.a-s.t+2][:,ix] if 0<=s.a-s.t+2<3 else np.full((3,len(ix)),np.nan,np.float32);s.ar=ar;s.rs={'m':m,'now':now,'mean':mean,'ar':ar};s.nr=lambda N:{'mk':s.carry('m',m,N),'ark':s.carry('ar',ar,N),'ms':N(m,0),'mm':N(m,1),'mb':N(m,2),'nowm':N(now,1),'means':N(mean,0),'meanm':N(mean,1),'arm':N(ar,1)};q=s.nr(N);s.ro={**s.rs,'m':np.where(np.isfinite(m),m,q['ms']),'ar':np.where(np.isfinite(ar),ar,q['arm'])};s.up={};s.rn=q;s.cache={}
    def hist(s,l): # the same hour yesterday, by lead
        V=s.T+l;d=24*(1+(int(l)-1)//24) if l>0 else 24;h=V-d;A=s.hh;k=lambda x:A(x,h) if h<=s.a else np.full((3,len(s.ix)),np.nan,np.float32);e=np.stack([k(s.h3),*(A(s.h3,h+q) if h+q<=s.a else np.full((3,len(s.ix)),np.nan,np.float32) for q in(-1,1))]);w=np.isfinite(e)*np.array([1.,.5,.5],np.float32)[:,None,None];ys=np.where(w.sum(0)>0,(np.nan_to_num(e)*w).sum(0)/np.maximum(w.sum(0),.5),np.nan);M=np.stack([s.F[x][l] for x in 'TDS']);o=s.ob(h)[:,s.ix] if h<=s.a else np.full_like(M,np.nan);o0=s.ob(s.a-d)[:,s.ix];yp=np.clip(o-M,-10,10);te=np.clip((o-o0)-(M-s.M0),-10,10);return {'ys':ys,'y12':k(s.h12),'yp':yp,'te':te}
    def place(s,la,lo,el,T0,cl,S0,ze):
        f=lambda x,d=0.:np.nan_to_num(np.asarray(x,np.float32),nan=d);return dict(xy=np.stack([f(lo)*np.cos(np.radians(39.)),f(la)],1)*111.2,th=f(T0)+.0065*f(el),cl=f(cl,.3),S=f(S0),ze=f(ze))
    def carry(s,nm,x,N): # the misses x of the stations [3,n] at the places of N (the stations themselves: each without its own)
        o=[]
        for v in range(3):
            k=np.isfinite(x[v])
            if k.sum()<20:o.append(np.zeros(len(N.i),np.float32));continue
            if (nm,v) not in s.inv:Ci=np.linalg.inv(np.where(np.eye(k.sum(),dtype=bool),1.02,s.C[v][np.ix_(k,k)]));s.inv[nm,v]=(Ci@x[v][k],np.diag(Ci))
            w,d=s.inv[nm,v]
            if N is s.near:q=s.C[v][:,k]@w;y=x[v][k];q[k]=y-w/d;o.append(q.astype(np.float32))
            else:o.append(np.concatenate([alike(v,{a:b[i:i+2000] for a,b in s.there.items()},{a:b[k] for a,b in s.here.items()})@w for i in range(0,len(N.i),2000)]).astype(np.float32))
        return np.stack(o)
    def along(s,l,u,v,LA=None,LO=None): # what the corrected forecasts miss now, at the stations around the place the air comes from
        from scipy.spatial import cKDTree
        if not s.up:
            k=np.isfinite(s.ar).any(0);i=s.ix[k];s.up=dict(k=k,c=np.cos(np.radians(39.)),n=int(k.sum()));x=np.stack([s.lo[i]*s.up['c'],s.la[i]],1)*111.2;s.up['t']=cKDTree(x) if k.sum()>40 else None
        n=len(u)
        if s.up['t'] is None:return np.zeros((3,n),np.float32)
        own=np.cumsum(s.up['k'])-1 if LA is None else None;LA,LO=(s.la[s.ix],s.lo[s.ix]) if LA is None else (LA,LO);f=min(l,9)*3.6*1.6;p=np.stack([LO*s.up['c']*111.2-np.nan_to_num(u)*f,LA*111.2-np.nan_to_num(v)*f],1);d,i=s.up['t'].query(p,k=24);a=s.ar[:,s.up['k']][:,i];w=np.exp(-d/90.)[None]*np.isfinite(a)
        if own is not None:w=w*(i!=np.where(s.up['k'],own,-1)[:,None])[None] # never the place itself
        return ((np.nan_to_num(a)*w).sum(-1)/(w.sum(-1)+1.)).astype(np.float32)
    def model(s,l):return {**{k:s.F[k][l] for k,_ in PHY},**{k:s.F[k][l] for k in('x6','x12') if k in s.F},'T0':s.M0[0],'D0':s.M0[1],'S0':s.M0[2]}
    def nl(s,N,h,l,u=None,v=None,LA=None,LO=None):return {'aru':s.along(l,*((s.F['U'][l],s.F['V'][l]) if 'U' in s.F else (np.zeros(len(s.ix)),)*2)) if LA is None else s.along(l,u,v,LA,LO),'ysn':N(h['ys'],0),'ym':N(h['ys'],1),'yb':N(h['ys'],2),'ypM':N(h['yp'],1),'teM':N(h['te'],1)}
    def at(s,l): # correction at the stations, l hours ahead: [3,n]; and what the numbers for places without a station would give there
        if l in s.cache:return s.cache[l]
        h=s.hist(l);nb={**s.rn,**s.nl(s.near,h,l)};own={**s.ro,**h};f=s.model(l);la,lo,el=s.la[s.ix],s.lo[s.ix],s.el[s.ix];C=[];G=[]
        for v in range(3):
            X=table(v,s.T+l,f,la,lo,el,s.z,s.sn,nb,own)/SC;has=np.isfinite(s.rs['m'][v]);Xg=X if 'x6g' not in s.F else table(v,s.T+l,{**f,'x6':s.F['x6g'][l],'x12':s.F['x12g'][l]},la,lo,el,s.z,s.sn,nb,own)/SC;g=Xg[:,SETS['map']]@s.beta('map',v,l);c=X[:,SETS['own']]@s.beta('own',v,l);t=s.trust(v,l);G.append(np.clip(g*t,-CAPS[v],CAPS[v]));C.append(np.clip(np.where(has,c,g)*t,-CAPS[v],CAPS[v]))
        for c in(C,G):c[1]=np.minimum(c[1],np.maximum(f['T']+c[0]-f['D'],0));c[2]=np.maximum(c[2],-f['S']) # never damper than full, no wind below nothing
        s.cache[l]=np.stack(C).astype(np.float32),np.stack(G).astype(np.float32),h;return s.cache[l]
    def places(s,LA,LO,Z,land=None,T0=None,cl=None,S0=None): # the places of the maps. Far from every station and over water (the numbers are learned on land) there is no correction
        N=Near(s.la[s.ix],s.lo[s.ix],s.el[s.ix],LA,LO,Z);r=np.clip(np.exp(-N.d0/150.)*4,0,1);r=r if land is None else r*np.maximum(np.clip(land,0,1),np.clip(np.exp(-N.d0/15.)*2,0,1));s.on=np.where(r>.02)[0];i=s.on;N.only(i);s.reach=r[i].astype(np.float32);s.ng=len(r);s.gp=N,LA[i],LO[i],Z[i];g=lambda a:np.zeros(len(i)) if a is None else np.asarray(a)[i];s.there=s.place(LA[i],LO[i],Z[i],g(T0),g(cl),g(S0),np.zeros(len(i)));s.grn=s.nr(N)
    def grid(s,l,f,sn,u=None,v=None): # correction at places without a station. f: the model there, as in start() -> [3,n]
        C,G,h=s.at(l);N,LA,LO,Z=s.gp;f={k:np.asarray(x)[...,s.on] for k,x in f.items()};sn=sn[s.on];z_=np.zeros(len(LA),np.float32);nb={**s.grn,**s.nl(N,h,l,z_ if u is None else u[s.on],z_ if v is None else v[s.on],LA,LO)};z=np.zeros(len(LA),np.float32);r=N.close(np.where(np.isfinite(s.rs['m']),C-G,np.nan));o=[]
        for v in range(3):X=table(v,s.T+l,f,LA,LO,Z,z,sn,nb)[:,SETS['map']]/SC[SETS['map']];o.append(np.clip(np.clip(X@s.beta('map',v,l)*s.trust(v,l),-CAPS[v],CAPS[v])+r[v],-CAPS[v],CAPS[v]))
        r=np.zeros((3,s.ng),np.float32);r[:,s.on]=np.stack(o)*s.reach;return r
    def keep(s): # this run's forecasts, to be checked when they come due
        T=s.T;L=[l for l in(3,12) if l<len(s.F['T'])];F=np.stack([[s.F[k][l] for k in 'TDS'] for l in L]);s.pend=[p for p in s.pend if p['t']!=T]+[{'t':T,'n':len(s.ix),'l':L,'i':b85(s.ix.astype('<i2')),'f':b85(np.rint(np.nan_to_num(F,nan=-999.)/.05).astype('<i2')),'c':b85(q8(np.stack([s.at(l)[0] for l in L]),.05))}]
        q=np.random.default_rng(T).permutation(np.where(np.isfinite(s.rs['m'][0]))[0])[:TRAIN];L=[l for l in LE if l<len(s.F['T']) and (l<12 or (T+l)%3==0)];st=dict(PHY) # the long leads only every third run: neighbouring runs miss alike
        if len(q)<20:s.trim();return
        r=np.concatenate([s.M0[:,q],np.stack([s.ro[k][:,q] for k in OR]).reshape(-1,len(q)),np.stack([s.rn[k][:,q] for k in NR]).reshape(-1,len(q))]);D={}
        for l in L:
            h=s.hist(l);n_=s.nl(s.near,h,l);y=np.concatenate([np.stack([h[k][:,q] for k in OL]).reshape(-1,len(q)),np.stack([n_[k][:,q] for k in NL]).reshape(-1,len(q))]);p=np.stack([s.F[k][l][q]/st_ for k,st_ in PHY[:3]]);p2=np.stack([s.F[k][l][q]/st_ for k,st_ in PHY[3:]]);off=np.array([0,0,0,0,125.]) [:,None];x_=np.concatenate([np.nan_to_num(s.F[k][l][:,q]) if k in s.F else np.zeros((3,len(q))) for k in('x6','x12')]);D[str(l)]=[b85(np.rint(np.nan_to_num(p,nan=-32000.)).astype('<i2')),b85(np.where(np.isfinite(p2),np.clip(np.rint(np.nan_to_num(p2)*np.array([1/3,1/3,1,1,1])[:,None]-off),-127,127),-128).astype(np.int8)),b85(q8(y,.1)),b85(q8(x_,.1))]
        s.tr=[p for p in s.tr if p['t']!=T]+[{'t':T,'n':len(q),'i':b85(s.ix[q].astype('<i2')),'z':b85(np.rint(np.clip(s.z[q],-2000,2000)).astype('<i2')),'sn':b85(s.sn[q].astype(np.int8)),'m0':b85(np.rint(r[:3]/.05).astype('<i2')),'r':b85(q8(r[3:],.1)),'l':D}]
        s.trim()
    def opened(s,p,x):
        n=p['n'];r=d8(u85(p['r'],np.int8,(3*(len(OR)+len(NR)),n)),.1).reshape(-1,3,n);m0=u85(p['m0'],'<i2',(3,n))*np.float32(.05);a=u85(x[0],'<i2',(3,n))*np.float32(.05);b=u85(x[1],np.int8,(5,n));y=d8(u85(x[2],np.int8,(3*(len(OL)+len(NL)),n)),.1).reshape(-1,3,n);x_=d8(u85(x[3],np.int8,(6,n)),.1);c=lambda i,st,off=0:np.where(b[i]==-128,np.nan,(b[i].astype(np.float32)+off)*st).astype(np.float32)
        return dict(ix=u85(p['i'],'<i2',(n,)).astype(int),z=u85(p['z'],'<i2',(n,)).astype(np.float32),sn=u85(p['sn'],np.int8,(n,))>0,f=dict(T=a[0],D=a[1],S=a[2],Ts=c(0,.3),T8=c(1,.3),cl=c(2,.01),pb=c(3,20.),lw=c(4,2.,125),x6=x_[:3],x12=x_[3:],T0=m0[0],D0=m0[1],S0=m0[2]),own={k:r[i] for i,k in enumerate(OR)}|{k:y[i] for i,k in enumerate(OL)},nb={k:r[len(OR)+i] for i,k in enumerate(NR)}|{k:y[len(OL)+i] for i,k in enumerate(NL)})
    def trim(s): # stations that have not been heard of for two days leave the list
        k=s.seen>s.t-48
        if k.all():return
        to=np.cumsum(k)-1;f=lambda i:np.where(k[i],to[i],-1)
        for L in(s.pend,s.tr):
            for p in L:
                i=u85(p['i'],'<i2',(p['n'],)).astype(int)
                if not k[i].all():return # comes later, when nothing is waiting for them
        for p in s.pend+s.tr:p['i']=b85(f(u85(p['i'],'<i2',(p['n'],)).astype(int)).astype('<i2'))
        s.la,s.lo,s.el,s.seen=s.la[k],s.lo[k],s.el[k],s.seen[k];s.hc=s.hc[...,k];s.h3,s.h12,s.mA,s.mB=s.h3[...,k],s.h12[...,k],s.mA[:,k],s.mB[:,k];s.ix=to[s.ix]
def hash_(x):import zlib;return zlib.crc32((' '.join(x)+' 4').encode()) # other numbers in table(): another figure here, and mos0.json anew
