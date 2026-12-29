"""Lessons by season. What OLF learns fades within weeks, because a habit of December is often wrong in July. The almanac keeps it for the same time of the next year: for each month the mean of what had been learned,
over the years. A year later it is held against new reports together with the fresh lessons, in five mixes from "only fresh" to "only last year's", and the mix that would have missed least is used. If last year does not help, its share is zero.
A(d).put(day, {name: array}, {name: step}) every run; A.old(day) -> {name: array} for this time of the year, or None in the first year; A.tell(k, misses) and A.w(k): which mix is best for lesson k."""
import numpy as np,base64,zlib,datetime as dt
MIX=(0.,.25,.5,.75,1.)
def enc(a,st):a=np.clip(np.rint(np.asarray(a,float)/st),-32000,32000).astype(np.int16);t=np.int8 if a.size and np.abs(a).max()<128 else np.int16;return [list(a.shape),st,'b' if t is np.int8 else 'h',base64.b64encode(zlib.compress(a.astype(t).tobytes(),9)).decode()]
def dec(x):return np.frombuffer(zlib.decompress(base64.b64decode(x[3])),np.int8 if x[2]=='b' else np.int16).reshape(x[0]).astype(float)*x[1]
class A:
    def __init__(s,d=None):d=d or {};s.m=d.get('m',{});s.e=d.get('e',{})
    def dump(s):return {'m':s.m,'e':s.e}
    def put(s,day,D,step): # D: what is known now. The first run of a month in a new year moves last year's into the mean of the years
        k='%02d'%day.month;o=s.m.get(k)
        if o and o['y']!=day.year:
            n=min(o.get('ny',0),3);P=o.get('old') or {};N={}
            for v,x in o['now'].items():a=dec(x);b=dec(P[v]) if v in P and list(P[v][0])==list(x[0]) else None;N[v]=enc(a if b is None else (b*n+a)/(n+1),x[1])
            o={'y':day.year,'n':0,'now':{},'old':N,'ny':n+1}
        o=o or {'y':day.year,'n':0,'now':{}};n=min(o['n'],240)
        for v,a in D.items():
            a=np.asarray(a,float);x=o['now'].get(v);o['now'][v]=enc(a if x is None or list(x[0])!=list(a.shape) else dec(x)+(a-dec(x))/(n+1),step[v]) if n<60 or o['n']%6==0 else x # later in the month a run changes the mean less than the rounding: then only every sixth counts
        o['n']+=1;s.m[k]=o
    def old(s,day): # the two nearest months, each counted at its middle; only what is from an earlier year
        x=day.month-1+(day.day-15.5)/30.4;i=int(np.floor(x));w=x-i;R={}
        for j,q in((i,1-w),(i+1,w)):
            y=day.year+(j//12);o=s.m.get('%02d'%(j%12+1))
            if not o or q<.02:continue
            D=o.get('old') if o['y']>=y else o['now']
            for v,z in (D or {}).items():
                a=dec(z);r=R.get(v)
                if r is None or r[0].shape==a.shape:R[v]=[(0 if r is None else r[0])+q*a,(0 if r is None else r[1])+q]
        return {v:a/n for v,(a,n) in R.items() if n>.3} or None
    def tell(s,k,misses):e=s.e.get(k) or [0.]*len(MIX)+[0.];s.e[k]=[round(.97*a+float(b),4) for a,b in zip(e,list(misses)+[1.])]
    def w(s,k): # share of last year's lesson
        e=s.e.get(k)
        if not e or e[-1]<4:return .25
        i=int(np.argmin(e[:-1]));return MIX[i] if e[i]<e[0]*.995 else 0.
