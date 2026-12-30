"""Guides a world run with the finer runs that are already finished: OLF-Rapid (3 miles, lower 48, first day) and the 6-mile run of Alaska (two days).
Every three hours the world's map is compared with theirs, and part of the difference goes in until the next one, as us.into() does it for the start. guide(...) gives the function for oc.run(..., guide=, gh=)."""
import os,json,base64,numpy as np
W=os.path.dirname(os.path.abspath(__file__))+'/'
def rapid_pics():
    import us,rapid
    return us,rapid.day_pictures(us)
def alaska_pics(): # the columns that alaska.run() left here
    import alaska
    p=W+'ak_cols.npz'
    if not os.path.exists(p):return alaska.grid(),{}
    from scipy.ndimage import map_coordinates
    m=alaska.grid();z=np.load(p);TH=int(z['TH']);L=m.L;y,x=np.mgrid[0:m.NY,0:m.NX]/2.;up=lambda a:map_coordinates(a.astype(np.float32),[y,x],order=1,mode='nearest');c,e=np.cos(m.ROT),np.sin(m.ROT);g=up(z['z'])
    def one(n):
        a=np.load(p)['c%d'%n].astype(np.float32);a[0]*=10;u,v=(np.stack([up(b) for b in a[5+q*L:5+(q+1)*L]]) for q in(1,2));return {'ps':up(a[0]),'T':np.stack([up(b) for b in a[5:5+L]]),'u':u*c+v*e,'v':-u*e+v*c,'q':np.stack([up(np.exp(b)) for b in a[5+3*L:]]),'z':g}
    return m,{TH+3*n:(lambda n=n:one(n)) for n in range(int(z['n']))}
def save_alaska(f,TH,L): # as small numbers: pressure in tens of pascals, moisture as a logarithm
    o={}
    for n,a in enumerate(f['columns']):a=a.astype(np.float32).copy();a[0]/=10;a[5+3*L:]=np.log(np.maximum(a[5+3*L:],1e-8));o['c%d'%n]=a.astype(np.float16)
    np.savez(W+'ak_cols.npz',TH=TH,n=len(o),z=f['z'][::2,::2].astype(np.float32),**o)
def rapid48(T0,now,log=print,share=(.35,.2,.15,.12,.1),waits=(240,1200,1200,1500,1500)): # for the world run: the days at 3 miles of the Rapid run of the hour before, fetched when the forecast gets there. The first day is there from the start, the others come about 25 minutes apart
    import us,rapid;T=int(os.environ.get('T48') or rapid.before(now));P={};X=set()
    def g(h,s):
        t=T0+h;k=1 if t<=T+25 else int(-(-(t-T)//24))
        if t<=T-2 or t>T+rapid.LAST or k>5 or any(x<=k for x in X):return None # a day that is missing ends the guidance: the days build on each other
        if k not in P:
            P.clear() # the day before is not needed any more
            if not rapid.take(k,T,wait=waits[k-1],log=log,every=30):X.add(k);return None
            P[k]=rapid.day_pictures(us,kind='day' if k==1 else 'day%d'%k);log('guidance from the 3-mile maps of',rapid.iso(T),'day',k,'at hours',' '.join(str(x-T0) for x in sorted(P[k])),flush=True)
        if t not in P[k]:return None
        w_,D_=us.into(s,P[k][t](),share=share[k-1],log=lambda *x:t%12==0 and log('hour %d'%h,*x,flush=True),flat=True);return {'k':w_,**D_}
    return g
def guide(T0,share=.35,log=print,use='ra'): # T0: hour since 1970 of the run's map number 0. -> (function, last hour with something to say)
    S=[]
    for k,fn in(('r',rapid_pics),('a',alaska_pics)):
        if k in use:
            try:
                m,p=fn();p={t-T0:x for t,x in p.items() if t>T0}
                if p:S.append((k,m,p))
                log('guidance from',{'r':'Rapid','a':'Alaska'}[k],'at hours',sorted(p) or 'none')
            except Exception as e:log('NOTE no guidance from',k,repr(e)[:160])
    def g(h,s):
        o=None
        for k,m,p in S:
            if h in p:
                a=m.into(s,p[h](),share=share,log=lambda *x:h%12==0 and log('hour %d'%h,k,*x));d={n:a[n]-s[n] for n in('u','v','T','q')};o=d if o is None else {n:o[n]+d[n] for n in d}
        return None if o is None else {**o,'lnps':s['lnps']*0,'ts':s['ts']*0}
    return g,max((max(p) for _,_,p in S),default=0)
