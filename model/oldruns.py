"""What the runs about 6 and 12 hours older said for the same hours, kept as broad maps (30 miles, every third hour) with what had been learned in them. mos.py takes the difference against the newest run as one more input:
successive runs miss partly different things, so a part of that difference is best taken over (1 Jan 2027: temperature 2 to 5 % better at 6 to 12 hours, also where no station is). Only the broad difference counts, the detail is that of the newest run."""
import base64,lzma,numpy as np,cv2
K=10;STEP=(.25,.25,.25);KEEPH=16;AGE=((3,8,6),(9,15,12)) # K: cells of 3 miles in one of the broad maps; AGE: youngest, oldest, best age in hours
td=lambda t,rh:(lambda q:243.5*q/(17.67-q))(np.log(np.clip(rh,2,100)/100)+17.67*t/(t+243.5))
def squeeze(X):
    o=b''
    for x,s in zip(X,STEP):
        q=np.rint(x/s).astype(np.int16)
        for ax in(0,1,2):q=np.diff(q,axis=ax,prepend=np.int16(0))
        z=((q<<1)^(q>>15)).view(np.uint16);o+=(z&255).astype(np.uint8).tobytes()+(z>>8).astype(np.uint8).tobytes()
    return base64.b85encode(lzma.compress(o,preset=9)).decode()
def unsqueeze(s,sh):
    b=np.frombuffer(lzma.decompress(base64.b85decode(s)),np.uint8).reshape(3,2,-1).astype(np.uint16);o=[]
    for (l,h),st in zip(b,STEP):
        z=l|(h<<8);q=((z>>1)^(-(z&1).astype(np.int16)).view(np.uint16)).view(np.int16).reshape(sh)
        for ax in(2,1,0):q=np.cumsum(q,axis=ax,dtype=np.int16)
        o.append(q.astype(np.float32)*st)
    return np.stack(o)
class Old:
    def __init__(s,m=None):s.runs=list((m or {}).get('runs',[]));s.X=None
    def out(s):return {'runs':s.runs}
    def coarse(s,T,ff): # hours of the clock that can be divided by 3
        nh=len(ff['T2']);H=[l for l in range(nh) if (T+l)%3==0];h,w=ff['T2'].shape[1]//K,ff['T2'].shape[2]//K;r=lambda a:np.stack([cv2.resize(np.asarray(x,np.float32),(w,h),interpolation=cv2.INTER_AREA) for x in a]);t=ff['T2'][H];return T+H[0],np.stack([r(t),r(td(t,ff['RH2'][H])),r(np.hypot(ff['U10'][H],ff['V10'][H]))])
    def start(s,T,ff): # ff: this run as the model made it, hour 0 first. Differences of the older runs against it
        v0,C=s.coarse(T,ff);s.v0,s.T,s.nh=v0,T,len(ff['T2']);s.sh=C.shape;s.full=ff['T2'].shape[1:];s.X=[];s.age=[]
        for a,b,c in AGE:
            q=[r for r in s.runs if a<=T-r['T']<=b and tuple(r['sh'][1:])==C.shape[2:]];q.sort(key=lambda r:abs(T-r['T']-c));D=np.full(C.shape,np.nan,np.float32)
            if q:
                O=unsqueeze(q[0]['d'],q[0]['sh'])
                for i in range(C.shape[1]):
                    j=(v0+3*i-q[0]['v0'])//3
                    if 0<=j<O.shape[1]:D[:,i]=O[:,j]-C[:,i]
            s.X.append(D);s.age.append(T-q[0]['T'] if q else None)
        return 'older runs to compare with: %s hours old; they differ from this one by %s'%(s.age,'; '.join('%.2f C, %.2f C, %.2f m/s'%tuple(np.nanmean(np.abs(D),(1,2,3))) if np.isfinite(D).any() else 'none' for D in s.X))
    def at(s,k,l): # -> [3, rows, columns] broad difference at hour l, nan: none
        q=(s.T+l-s.v0)/3;n=s.sh[1];i=int(np.floor(q));w=q-i;a=s.X[k][:,min(max(i,0),n-1)];b=s.X[k][:,min(i+1,n-1)]
        if i<0 or w==0:return b if i<0 else a
        return np.where(np.isfinite(a)&np.isfinite(b),np.nan_to_num(a)*(1-w)+np.nan_to_num(b)*w,np.where(np.isfinite(a),a,b))
    def points(s,k,l,y,x): # at rows y and columns x of the strip
        from scipy.ndimage import map_coordinates
        D=s.at(k,l)
        if not np.isfinite(D).any():return np.zeros((3,len(y)),np.float32)
        h,w=D.shape[1:];return np.stack([map_coordinates(np.nan_to_num(d),[(np.asarray(y)+.5)*h/s.full[0]-.5,(np.asarray(x)+.5)*w/s.full[1]-.5],order=1,mode='nearest') for d in D]).astype(np.float32)
    def keep(s,T,ff): # this run with all that was learned in it
        if T%3 and any(T-3<r['T']<=T for r in s.runs) and s.runs:s.runs=[r for r in s.runs if T-KEEPH<=r['T']<=T];return
        v0,C=s.coarse(T,ff);s.runs=[r for r in s.runs if T-KEEPH<=r['T']<T]+[{'T':int(T),'v0':int(v0),'sh':list(C.shape[1:]),'d':squeeze(C)}]
