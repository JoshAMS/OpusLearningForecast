"""What each run said at the stations, kept for good in the library on GitHub (branch "reports") beside what the stations measured, and the daily check of one against the other.
rapid(): one record of an OLF-Rapid strip, written by rapid.py. records(): what github.py puts into the library. day(): the misses of one day sorted by situation. patterns(): which of them keep coming back.
Runs on numpy alone, so that anyone with a copy of the library can use it."""
import json,lzma,base64,os,glob,datetime as dt,numpy as np
# name: (kind, factor). T Td Ts snow-free numbers in C, S U V m/s, P mb, R S_ mm since the start, cl 0-1, pb m, lw W/m2, cT cD cS: what learned corrections add to T, Td and S
FL=[('T','<i2',10),('D','<i2',10),('Ts','<i2',10),('T8','<i2',10),('P','<i2',10),('R','<i2',10),('Sn','<i2',10),('S','i1',5),('U','i1',4),('V','i1',4),('cl','u1',200),('pb','u1',.1),('lw','u1',.5),('cT','i1',20),('cD','i1',20),('cS','i1',20)]
LIM={'<i2':(-32767,32767,-32768),'i1':(-127,127,-128),'u1':(0,254,255)};OFF={'P':1000}
b85=lambda b:base64.b85encode(b).decode()
def pack(A,leads,n): # A: {name: array (leads, stations)}
    o=b''
    for k,t,f in FL:
        a,b,m=LIM[t];x=np.asarray(A[k],float)-OFF.get(k,0) if k in A else np.full((len(leads),n),np.nan);q=np.where(np.isfinite(x),np.clip(np.rint(np.nan_to_num(x)*f),a,b),m).astype(t);o+=q.tobytes()
    return b85(lzma.compress(o,preset=9))
def unpack(r):
    b=lzma.decompress(base64.b85decode(r['v']));n,L=r['n'],len(r['lead']);p=0;o={}
    for k,t,f in FL:s=np.dtype(t).itemsize;q=np.frombuffer(b,t,n*L,p).reshape(L,n).astype(float);p+=s*n*L;o[k]=np.where(q==LIM[t][2],np.nan,q/f+OFF.get(k,0))
    st=np.frombuffer(lzma.decompress(base64.b85decode(r['st'])),'<i2').reshape(5,n).astype(float);o.update(la=st[0]/100,lo=st[1]/100,el=st[2],z=st[3],swe=st[4]/10);return o
def rapid(area,T,made,leads,m,z,swe,A,part=1): # m: station table (lat lon height ...), z: height of the model's ground there
    t=dt.datetime(1970,1,1)+dt.timedelta(hours=int(T));n=len(m);st=np.stack([m[:,0]*100,m[:,1]*100,m[:,2],z,np.clip(swe,0,3000)*10]);return {'id':t.strftime('%Y%m%d%H')+area+str(part),'made':made,'n':n,'lead':[int(l) for l in leads],'st':b85(lzma.compress(np.rint(st).astype('<i2').tobytes(),preset=9)),'v':pack(A,leads,n)}
def records(P,W): # {folder: [records]} of the run that has just finished in the folder W
    o={}
    if P in('w','m','e'):o['rapid']=[json.load(open(f)) for f in sorted(glob.glob(W+'out/st*_%s.json'%P))]
    elif P=='world':
        import score;S=score.Points();q=score.forecasts(S);r=int(q['core'][0]);t=dt.datetime(1970,1,1)+dt.timedelta(hours=r);o['world']=[{'id':t.strftime('%Y%m%d%H'),'run':r,'f':{k:{str(int(h-r)):S.pack(*x) for h,x in v.items()} for k,(_,v) in q.items() if k in('core','opus','us')}}]
    elif P=='long':
        L=json.load(open(W+'out/state.json'))['long']['pend'][-1];o['twoweeks']=[{k:L[k] for k in('id','r','days','d')}]
    return o
REG=[('Northeast',39,47.5,-80,-66.5),('Mid-Atlantic',36.5,39,-83,-74),('Carolinas',32,36.5,-84.5,-75),('Southeast',24,36.5,-92,-75),('Midwest',36.5,49.5,-97,-80),('South Plains',25,37,-104,-92),('Central Plains',37,43,-104,-95),('North Plains',43,49.5,-105,-95),('Colorado and Utah',37,41.2,-114,-104),('N Rockies',41.2,49.5,-117,-104),('Arizona and New Mexico',31,37,-115,-104),('Great Basin',37,42.5,-120.5,-114),('California',32,42,-124.8,-114),('Northwest',42,49.5,-125,-117)]
def where(la,lo):
    o=np.full(len(la),-1)
    for i,(n,a,b,c,d) in enumerate(REG):o[(o<0)&(la>=a)&(la<b)&(lo>=c)&(lo<d)]=i
    return o
SIT=['all','calm (seen under 1.5 m/s)','windy (seen 5 m/s and more)','ridge (150 m above the ground of the model)','valley floor (100 m below)','snow on the ground','clear sky in the model','cloudy in the model','inversion (warmer 1.5 km up than at the ground)','rain or snow in the model'];PART=['night 0-7','morning 7-11','day 11-17','evening 17-24'];LG=[(1,3),(4,7),(8,12),(13,24),(25,48),(49,120)];VAR=['T','T with what was learned','dew point','dew point with what was learned','wind','wind with what was learned']
def day(d,stations,recs): # d: 'YYYY-MM-DD'; stations: {hour: table}; recs: Rapid's records of that day and the two before. -> sums (region, part of the day, lead, situation, variable) of n, miss, |miss|, miss squared; miss = forecast - measured
    H0=dt.datetime(1970,1,1);h0=int((dt.datetime.strptime(d,'%Y-%m-%d')-H0).total_seconds()//3600);S=np.zeros((len(REG),4,len(LG),len(SIT),6,4));O={h:{(int(round(r[0]*100)),int(round(r[1]*100))):r for r in t} for h,t in stations.items()};used=0
    for r in recs:
        T=int((dt.datetime.strptime(r['id'][:10],'%Y%m%d%H')-H0).total_seconds()//3600);hit=[(i,l) for i,l in enumerate(r['lead']) if h0<=T+l<h0+24 and T+l-h0 in O]
        if not hit:continue
        u=unpack(r);R=where(u['la'],u['lo']);key=list(zip(np.rint(u['la']*100).astype(int).tolist(),np.rint(u['lo']*100).astype(int).tolist()))
        for i,l in hit:
            q=O[T+l-h0];no=np.full(12,np.nan);o=np.array([q.get(k,no) for k in key]);lt=((T+l)%24+u['lo']/15)%24;pt=np.digitize(lt,[7,11,17]);g=next(j for j,(a,b) in enumerate(LG) if a<=l<=b);so=np.hypot(o[:,5],o[:,6]);e=[u['T'][i]-o[:,3]]*2+[u['D'][i]-o[:,4]]*2+[u['S'][i]-so]*2;e=[e[0],e[1]+np.nan_to_num(u['cT'][i]),e[2],e[3]+np.nan_to_num(u['cD'][i]),e[4],e[5]+np.nan_to_num(u['cS'][i])]
            wet=(u['R'][i]-u['R'][i-1]>.2) if i else u['R'][i]>.2;M=[np.ones(len(R),bool),so<1.5,so>=5,u['el']-u['z']>150,u['z']-u['el']>100,u['swe']>3,u['cl'][i]<.2,u['cl'][i]>.6,u['T8'][i]>u['T'][i],wet]
            for v,x in enumerate(e):
                ok=np.isfinite(x)&(np.abs(x)<(20 if v<4 else 15))&(R>=0)
                for s,mk in enumerate(M):
                    k=ok&mk
                    if k.any():
                        for j,w in enumerate((1.,x[k],np.abs(x[k]),x[k]**2)):np.add.at(S,(R[k],pt[k],g,s,v,j),w)
            used+=1
    return S,used
def save(S,f=None):return lzma.compress(np.round(S,2).astype('<f4').tobytes(),preset=9)
def load(b): # days before 31 Dec 2026 have no hours 49 to 120
    a=np.frombuffer(lzma.decompress(b),'<f4').reshape(len(REG),4,-1,len(SIT),6,4).astype(float);return np.concatenate([a,np.zeros(a.shape[:2]+(len(LG)-a.shape[2],)+a.shape[3:])],2) if a.shape[2]<len(LG) else a
def patterns(D,least=3,top=20): # D: list of sums, one a day. Which misses keep their sign from day to day: mean miss of a day against its spread between the days
    X=np.stack(D);n=X[...,0];b=np.where(n>=8,X[...,1]/np.maximum(n,1),np.nan);k=np.isfinite(b).sum(0);m=np.nanmean(np.where(k>0,b,0),0);s=np.nanstd(np.where(k>0,b,0),0);t=np.abs(m)/np.maximum(s/np.sqrt(np.maximum(k-1,1)),.15);o=[]
    for i in np.argwhere((k>=least)&(t>2.5)&(np.abs(m)>np.array([1,1,1.2,1.2,.8,.8]))):
        r,p,g,q,v=i;o.append((float(np.abs(m[tuple(i)])*np.sqrt(min(k[tuple(i)],20))),'%s, %s, %d-%d h ahead, %s: %s %+.1f %s on %d days'%(REG[r][0],PART[p],*LG[g],SIT[q],VAR[v],m[tuple(i)]*(1.8 if v<4 else 2.237),'F' if v<4 else 'mph',k[tuple(i)])))
    return [x for _,x in sorted(o,reverse=True)[:top]]
