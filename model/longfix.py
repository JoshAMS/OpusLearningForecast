"""Last step of the two weeks, between the versions and the page. Everything in it was learned from OLF's own runs and from weather stations:
1. normals(): the usual high and low and the share of wet days for the date (normal.b64: monthly records of weather stations, GHCN of NOAA, 2003-2019; mknorm.py).
2. hilo(): steady differences of whole regions, from day 4 on back toward the normal as far as the skill has faded (keep0 high, keep1 low: from look-back runs of December 2021 to 2026), then an honest band (band_a, band_b).
3. rain(): the chance of a wet day made honest (rain0 to rain2: logistic line on the odds and on the normal share of wet days).
4. places(): what the 860 stations have shown about their own steady difference, for the card of a place nearby.
If anything fails here, long.py goes on with the plain rules of longlearn.py, as before."""
import numpy as np,json,os,io,lzma,base64,datetime as dt
W=os.path.dirname(os.path.abspath(__file__))+'/';ND=14
T_=json.load(open(W+'longfix.json')) if os.path.exists(W+'longfix.json') else {} # the numbers, by region (0 East, 1 West, 2 North, 3 Tropics, 4 South)
REST=(.5,-.5) # the true high is half a degree above the highest of the 3-hourly reports that the checks use, the true low as much below the lowest (1,400 station days, 24 to 29 December 2026)
LAT=89.5-np.arange(180);LON=-179.5+np.arange(360)
def normals(date): # -> maps of one degree: high and low (C, as the highest and lowest 3-hourly value), share of wet days, trust 0-1 (stations near)
    from scipy.ndimage import map_coordinates
    from score import picture
    z=np.load(io.BytesIO(lzma.decompress(base64.b64decode(open(W+'normal.b64').read()))));u=lambda k:np.cumsum(np.cumsum(z[k],-2,dtype=np.int8),-1,dtype=np.int8).astype(float)
    x=date.month-1+(date.day-15.5)/30.4;i=int(np.floor(x));w=x-i;t=lambda a:a[i%12]*(1-w)+a[(i+1)%12]*w
    def up(a):b=np.concatenate([a[:,-2:],a,a[:,:2]],1);y,x=np.meshgrid(np.arange(180)/2-.25,np.arange(360)/2-.25+2,indexing='ij');return map_coordinates(b,[y,x],order=1,mode='nearest')
    e=picture(json.load(open(W+'constants.json'))['elev'])/255*6000;e=e.reshape(180,e.shape[0]//180,360,e.shape[1]//360).mean((1,3))*.0062
    h=up(t(u('hi')))*.4;d=up(t(u('dr')))*.2;return h-e-REST[0],h-d-e-REST[1],np.clip(up(t(u('wt')))*.008,.01,.97),np.clip(up(u('cf'))*.01,0,1)
def regions():
    import longlearn as LL
    lo,la=np.meshgrid(LON,LAT);return LL.soft(la,lo)
def inside(): # the lower 48, where the card takes the level from the 3-mile runs: 1 inside, 0 outside
    lo,la=np.meshgrid(LON,LAT);c=lambda x,w:np.clip(.5+x/w,0,1);return c(la-25,4)*c(49.5-la,3)*c(lo+125,4)*c(-67-lo,4)
def by(name,n,w): # a number for each region at n days ahead -> map
    return np.tensordot(np.array(T_[name],float)[:,n-1],w,1)
PT=[]
def points():
    import score
    if not PT:PT.append(score.Points())
    return PT[0]
def level(S): # steady difference of each region (high, low), from the stations' own differences of the days that are over
    o=np.zeros((2,5))
    if not S or not S.get('off'):return o
    off=np.array(S['off'],float);r=points().reg
    for g in range(5):
        m=(r==g)&(off[2]>=2)
        if m.sum()>=12:nd=np.median(off[2][m]);o[:,g]=np.clip(np.median(off[:2][:,m],1)*nd/(nd+5),-4,4)
    return o
def at_points(P,date): # normals and shares of the regions at the stations
    import longlearn as LL
    N=normals(date);z=(P.zh-P.el)*.0062;return [P.at(N[0])+z,P.at(N[1])+z]+[P.at(a) for a in N[2:]],LL.soft(P.la,P.lo)
def sums(S,key,g,n,m): # what the checks of the days ahead around n have added up
    import longlearn as LL
    return LL.near((S or {}).get(key,{}).get(str(g),{}),n,m)
def hilo(n,x,N,w,S=None): # n days ahead; x: [high, low, sh, sl]; N: normals; w: shares of the regions; S: the lessons. -> the same four, corrected
    o=[];b=level(S)
    for v in(0,1):
        C,cf=N[v],N[3];f=x[v]+np.tensordot(b[v],w,1)*cf;k=1-(1-by('keep%d'%v,n,w))*cf;o.append(C+k*(f-C))
    d=np.maximum(o[1]+.5-o[0],0)/2;o[0],o[1]=o[0]+d,o[1]-d
    for v in(0,1):
        A,B=[np.array(T_['band_%s%d'%(q,v)],float)[:,n-1] for q in 'ab'];A2=A**2
        for g in range(5): # the checks say how large the misses were: 20 forecasts count as much as the table
            a=sums(S,'var',g,n,5)
            if a[0]>0:A2[g]=(A2[g]*20+np.clip(a[1+2*v]/a[0]-B[g]**2*a[2+2*v]/a[0],.5,60)*a[0])/(20+a[0])
        o.append(np.sqrt(np.tensordot(A2,w,1)+np.tensordot(B,w,1)**2*x[2+v]**2)*by('shape',n,w)) # shape: the misses have long tails, 8 in 10 fall into a narrower band than that of a bell curve
    return o
def rain(n,p,N,w,S=None): # chance of a wet day
    lg=lambda q:np.log(q/(1-q));t=lambda i:by('rain%d'%i,n,w);p=np.clip(p,.01,.99);c=N[3];y=t(0)+t(1)*lg(p)+t(2)*(lg(np.clip(N[2],.02,.9))*c+(1-c)*lg(p));a=sum(sums(S,'wet2',g,n,4) for g in(0,1))
    if a[0]>0:q,r=np.clip(a[1]/a[0],.03,.97),np.clip(a[2]/a[0],.03,.97);y=y+np.clip(np.log(r/(1-r)*(1-q)/q)*a[0]/(a[0]+30),-.9,.9)*(w[0]+w[1])
    return 1/(1+np.exp(-y))
def steady(S,N,w): # the steady part of what hilo() adds: maps for high and low
    b=level(S);return np.stack([np.tensordot(b[v],w,1)*N[3] for v in(0,1)])
def places(S,b): # [[lat*100, lon*100, high, low (tenths of a degree C)]] for the page: what a station still differs by after the steady part b was added
    if not S or not S.get('off'):return []
    P=points();off=np.array(S['off'],float);k=(off[2]>=2)&(np.abs(off[:2])<9).all(0);o=off[:2]*off[2]/(off[2]+1.5)-np.stack([P.at(a) for a in b])+np.array(REST)[:,None];return [[int(round(a*100)),int(round(b*100)),int(round(h*10)),int(round(l*10))] for a,b,h,l in zip(P.la[k],P.lo[k],o[0][k],o[1][k])]
