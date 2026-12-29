"""Why was the forecast off? The search for causes, after every run.
Every cause leaves its own mark: too much mixing at night warms calm clear nights over land, too much cloud shade cools sunny afternoons, and so on. This part starts again from Opus's own
map of about 17 hours ago, runs up to now once as the model is and once for each possible cause with that piece of the physics changed a little, and lays these marks beside the real misses:
stations, balloons and US radar that came in since. The mix of marks that explains the misses best says which pieces are wrong and by how much. One day proves little, so the evidence is
added up from run to run, on top of 32 past days from all seasons (why_lab.json; days from the same time of year count most). The pieces then move a small step toward what the evidence says.
Every run also checks the changes against the model without them, and trusts them less when they do not help.
dump(): called by step.py. env(): the settings for the model, used by every part that runs it. python3 why.py: the search (OCRES=85). Kept in state.json, "why"."""
import json,os,sys,math,time,subprocess,numpy as np
W=os.path.dirname(os.path.abspath(__file__))+'/'
# name, setting in core.c, usual value on the 90-mile grid, size of one step (as a factor: exp), limits in steps, direction of the trial, what it is, wrong one way, wrong the other way
from causes import K
N=len(K);LIM=np.array([k[4] for k in K],float);USUAL={85:{},170:{'K8':5.4,'RHC':.95},255:{'K8':5.4,'TCV':4630.,'RHC':.9615}};FADE=.985;STEP=.15;NE=10
def usual(k,res):return USUAL[res].get(k[1],k[2])
def env(x,res): # steps for each cause -> settings for core.c
    return {k[1]:'%.6g'%(usual(k,res)*math.exp(k[3]*min(max(v,k[4][0]),k[4][1]))) for k,v in zip(K,x) if abs(v)>1e-6}
def state(s):
    w=s.get('why') or {};n=[k[0] for k in K]
    if w.get('names')!=n: # a changed list of causes: keep what still fits
        o=w;ix=[o['names'].index(a) if a in o.get('names',[]) else None for a in n];x=None
        if o.get('x'):q=solve(*past(time.gmtime().tm_yday));x=[o['x'][i] if i is not None else round(float(q[j]),3) for j,i in enumerate(ix)] # new causes start from what the past days say
        A=np.zeros((N,N));b=np.zeros(N)
        if o.get('A'):
            B=full(o['A'],len(o['names']))
            for i,a in enumerate(ix):
                if a is None:continue
                b[i]=o['b'][a]
                for j,c in enumerate(ix):
                    if c is not None:A[i,j]=B[a,c]
        w={'names':n,'x':x if x else [round(float(q),3) for q in solve(*past(time.gmtime().tm_yday))],'A':tri(A),'b':[float(q) for q in b],'R':[[0.]*N for _ in ICE],'r':[0.]*len(ICE),'n':o.get('n',0),'trust':o.get('trust',1.),'won':o.get('won',0),'lost':o.get('lost',0),'log':o.get('log',[])}
    return w
def settings(s,res): # what the model should use now
    if os.environ.get('NOWHY'):return {} # a second try after a run broke off uses the usual settings
    try:w=state(s);return env([v*w['trust'] for v in w['x']],res)
    except Exception as e:print('NOTE causes not used:',repr(e)[:150]);return {}
def lab():return json.load(open(W+'why_lab.json'))
tri=lambda A:[float('%.4g'%A[i,j]) for i in range(len(A)) for j in range(i+1)]
def full(t,n=N):
    A=np.zeros((n,n));A[np.tril_indices(n)]=t;return A+np.tril(A,-1).T
ICE=[i for i,k in enumerate(K) if k[0][:4]=='ice_'];MAIN=[i for i in range(N) if i not in ICE] # the sea ice causes learn from evidence in which the polar regions count several times (R, r: only their rows), so that the poles get more weight without a cost elsewhere
def inner(A,b,L):
    from scipy.optimize import lsq_linear
    M=A*NE+np.eye(len(b));w,V=np.linalg.eigh(M);w=np.maximum(w,1e-9);return lsq_linear((V*np.sqrt(w))@V.T,(V/np.sqrt(w))@V.T@(b*NE),bounds=(L[:,0],L[:,1])).x
def solve(A,b,R,r):
    x=np.zeros(N);m,c=np.array(MAIN),np.array(ICE)
    for _ in range(12):x[m]=inner(A[np.ix_(m,m)],b[m]-A[np.ix_(m,c)]@x[c],LIM[m]);x[c]=inner((R[:,c]+R[:,c].T)/2,r-R[:,m]@x[m],LIM[c])
    return x
polar=lambda la:1+(POLE-1)*(lambda q:q*q*(3-2*q))(np.clip((np.abs(la)-56)/12,0,1));POLE=5.
def past(day): # evidence of the past days, by closeness in the year
    L=lab();A=np.zeros((N,N));b=np.zeros(N);R=np.zeros((len(ICE),N));p=np.zeros(len(ICE));sw=0
    for c in L['cases']:d=abs((c['day']-day+182.6)%365.25-182.6);w=L['floor']+(1-L['floor'])*math.exp(-.5*(d/L['width'])**2);A+=w*full(c['A']);b+=w*np.array(c['b']);R+=w*np.array(c['R']);p+=w*np.array(c['r']);sw+=w
    return tuple(q*L['weight']/sw for q in(A,b,R,p))
def almanac_(w,TH,A1,b1,R1,r1,*p): # the evidence of these weeks is kept for the same weeks of next year, where it counts half as much as fresh evidence
    try:
        import almanac,datetime as dt;d=dt.datetime(1970,1,1)+dt.timedelta(hours=TH);a=almanac.A(w.get('alm'));o=a.old(d);il=np.tril_indices(N);sc=lambda x:max(float(np.abs(x).max())/30000,1e-12)
        D={'A':A1[il],'b':b1,'R':R1,'r':r1};a.put(d,D,{k:sc(v) for k,v in D.items()});w['alm']=a.dump()
        if o and all(k in o for k in D) and o['b'].shape==b1.shape:
            q=.5;print('ALMANAC evidence of this time of last year used');return p[0]+q*full(o['A']),p[1]+q*o['b'],p[2]+q*o['R'],p[3]+q*o['r']
    except Exception as e:print('NOTE almanac of causes:',repr(e)[:160])
    return p
def dump(C,t,TH,tab,bal,rad,an,oc,eh): # everything the search needs, from step.py
    S={('s_'+k):np.asarray(C[k],np.float32) for k in('u','v','T','q','lnps','ts','t2') if k in C};O={}
    for h,q in tab.items():
        if t+5<h<=TH and h%3==0 and len(q)>800:O['sf_%d'%h]=q[q[:,7]<=45].astype(np.int16)
    for h,q in bal.items():
        if t+5<h<=TH and len(q)>60:O['bl_%d'%h]=np.array([[x[1],x[2]]+[float('nan') if y is None else y for l in x[4] for y in l] for x in q],np.float32)
    R=[(h,np.frombuffer(__import__('base64').b64decode(d),np.uint8)) for h,d in rad if t+1.5<h<=TH]
    np.savez(W+'why_in.npz',t=t,TH=TH,eh=eh,rh=np.array([h for h,_ in R]),rd=np.array([d for _,d in R]) if R else np.zeros((0,1),np.uint8),**S,**O)
CARE=dict(t2=2.,p=2.,t850=1.5,t500=3.,t300=3.,w850=1.5,w300=1.,h850=.8,h700=.7,h500=.6,rain=1.5);SC=dict(t2=3.2,p=1.8,t850=1.3,t500=.8,t300=1.2,w850=2.2,w300=3.2,h850=14,h700=13,h500=14,rain=.75)
def main():
    t0=time.time();import datetime as dt,oc;from oc import S,G,LA,LO,LAT,NLAT,NLON,SF,ZH,onp,slp,qsat,tohalf,half,run,load
    from scipy.ndimage import map_coordinates
    s=json.load(open(W+'out/state.json'));w=state(s);z=np.load(W+'why_in.npz');t,TH,eh=float(z['t']),int(z['TH']),float(z['eh']);C={k[2:]:z[k].astype(float) for k in z.files if k[:2]=='s_'};C=oc.regrid(C)
    zm=tohalf(S['zs'])/G;pt=lambda la,lo:[np.interp(-la,-LAT,np.arange(NLAT)),(lo%360)/360*NLON];wrap=lambda a:np.concatenate([a,a[:,:1]],1)
    def cells(la,lo,d=3.):k=np.floor((la+90)/d).astype(int);n=np.maximum(np.rint(360*np.cos(np.radians((k+.5)*d-90))/d),1);return k*1000+np.floor((lo%360)/360*n).astype(int)
    P=[] # (variable, hour, places, measured, cell of each place)
    hs=sorted(int(k[3:]) for k in z.files if k[:3]=='sf_');hb=sorted(int(k[3:]) for k in z.files if k[:3]=='bl_');LVi={850:2,500:4,300:6,700:3}
    for h in hs:
        q=z['sf_%d'%h].astype(float);la,lo=q[:,0]/100,q[:,1]/100;sea=q[:,6]==0;el=np.where(q[:,5]>-9000,q[:,5],9999);m=(q[:,2]>-9000)&(sea|(el<500));P.append(('p',h,(la[m],lo[m],None),q[m,2]/10));m=(q[:,3]>-9000)&~sea&(el<2500);P.append(('t2',h,(la[m],lo[m],el[m]),q[m,3]/10))
    for h in hb:
        q=z['bl_%d'%h].astype(float);la,lo=q[:,0],q[:,1];Q=q[:,2:].reshape(len(q),5,13);es=lambda T:np.where(T>=258,611.2*np.exp(17.67*(T-273.15)/(T-29.65)),611.2*np.exp(22.46*(T-273.15)/(T-.55)))
        for l,i in LVi.items():
            f=lambda y,n:(lambda m:P.append((n,h,(la[m],lo[m],None),y[m])))(np.isfinite(y))
            if l!=700:f(Q[:,1,i],'t%d'%l)
            if l in(850,300):f(Q[:,3,i],'u%d'%l);f(Q[:,4,i],'v%d'%l)
            if l!=300:
                with np.errstate(all='ignore'):f(np.clip(100*es(Q[:,1,i]-np.maximum(Q[:,2,i],0))/es(Q[:,1,i]),0,100),'h%d'%l)
    rh=z['rh']
    if len(rh)>=8 and TH-rh.min()>=8: # US radar, mean of the hours there are, on a one-degree grid
        a=z['rd'];r=np.mean([np.where((c:=np.stack([x>>4,x&15],1).reshape(150,300).astype(float))>0,.085*400**((c-1)/14),0) for x in a],0).reshape(30,5,60,5).mean((1,3));la,lo=np.meshgrid(51.5-np.arange(30),-127.5+np.arange(60),indexing='ij');m=(la>27)&(la<48)&(lo>-121)&(lo<-74);P.append(('rain',TH,(la[m],lo[m],None),np.log1p(2*24*r[m])))
    B=[] # sorted into cells of 3 degrees so that crowded regions do not count more
    for v,h,(la,lo,el),y in P:
        if len(y)<20:continue
        u,i=np.unique(cells(la,lo),return_inverse=True);B.append((v,h,pt(la,lo),(la,lo,el),y,i,np.bincount(i)))
    kind=lambda v:'w'+v[1:] if v[0] in'uv' else v;t2k=lambda T,la,lo,el:half(T,la,lo)-(el-half(zm*1.,la,lo))*.0062
    def fields(o0,x,h): # model values at the places of one hour
        o={};L=x['lnps']
        for j,(v,hh,ij,(la,lo,el),y,i,n) in enumerate(B):
            if hh!=h:continue
            f=lambda a:map_coordinates(wrap(a),ij,order=1,mode='nearest')
            if v=='p':q=f(slp(x))
            elif v=='t2':q=t2k(tohalf(x['t2']-273.15),la,lo,el)
            elif v=='rain':q=np.log1p(2*24*np.maximum(f(x['rain']),0)/max(h-t-0,1))
            elif v[0]=='t':q=f(onp(x['T'],L,int(v[1:]),v=='t850'))
            elif v[0] in'uv':q=f(onp(x[v[0]],L,int(v[1:])))
            else:l=int(v[1:]);q=100*np.clip(f(onp(x['q'],L,l)/qsat(onp(x['T'],L,l),l*100.)),0,1)
            o0[j]=np.bincount(i,q)/n
    H=sorted({b[1] for b in B})
    if len(H)<2 or len(B)<8:print('NOTE why: too few reports, nothing learned');return
    def job(e,tag):
        out={};fn=W+'in_'+tag+'.bin';oc.save(C,oc.TCL,fn);r=subprocess.run([oc.CORE,fn,W+tag,str(eh),str(TH-t+.01),'3','20'],env={**{k:v for k,v in os.environ.items() if k not in CLEAN},**e,'DTMIC':'600','OFF':'1.5','OMP_NUM_THREADS':'1'},capture_output=True,text=True);os.remove(fn)
        for h in H:
            f=W+'%s_%03d.bin'%(tag,int(round(h-t-1.5)))
            if r.returncode==0:fields(out,load(f),h)
        for f in __import__('glob').glob(W+tag+'_*.bin'):os.remove(f)
        if r.returncode:raise RuntimeError(r.stderr[-200:])
        return [out[j] for j in range(len(B))]
    CLEAN={k[1] for k in K};x0=np.array(w['x'])*w['trust'];from concurrent.futures import ThreadPoolExecutor
    todo=[x0,x0*0]+[np.where(np.arange(N)==i,np.clip(x0+k[5]*np.where((x0+k[5]>k[4][1])|(x0+k[5]<k[4][0]),-1,1),LIM[:,0],LIM[:,1]),x0) for i,k in enumerate(K)]
    with ThreadPoolExecutor(2) as ex:R=list(ex.map(lambda q:job(env(q[1],85),'wy%d'%q[0]),enumerate(todo)))
    Y=[np.bincount(b[5],b[4])/b[6] for b in B];nv={}
    for b in B:nv[kind(b[0])]=nv.get(kind(b[0]),0)+len(b[6])
    A=np.zeros((N,N));bb=np.zeros(N);RR=np.zeros((len(ICE),N));rr=np.zeros(len(ICE));c0=c1=0.;by={}
    for j,b in enumerate(B):
        v=kind(b[0]);wt=CARE[v]/nv[v];d=Y[j]-R[0][j];med=np.median(d);ok=np.abs(d-med)<6*SC[v];y=d[ok]/SC[v];y1=(Y[j]-R[1][j])[ok]/SC[v];X=np.stack([(R[2+i][j]-R[0][j])[ok]/(todo[2+i][i]-x0[i]) for i in range(N)])/SC[v]
        A+=wt*X@X.T;bb+=wt*X@(y+x0@X);pw=polar(np.bincount(b[5],b[3][0])/b[6])[ok]*wt;RR+=(X[ICE]*pw)@X.T;rr+=(X[ICE]*pw)@(y+x0@X);c0+=wt*(y*y).sum();c1+=wt*(y1*y1).sum();q=by.setdefault(v,[0,0,0.,0.]);q[0]+=(d[ok]**2).sum();q[1]+=((Y[j]-R[1][j])[ok]**2).sum();q[2]+=ok.sum();q[3]+=d[ok].sum()
    # one case gets the weight of one past day
    day=(dt.datetime(1970,1,1)+dt.timedelta(hours=TH)).timetuple().tm_yday;A1,b1=full(w['A'])*FADE+A,np.array(w['b'])*FADE+bb;R1,r1=np.array(w['R'])*FADE+RR,np.array(w['r'])*FADE+rr;pA,pb,pR,pr=past(day);pA,pb,pR,pr=almanac_(w,TH,A1,b1,R1,r1,pA,pb,pR,pr);xs=solve(pA+A1,pb+b1,pR+R1,pr+r1);x=np.array(w['x']);move=np.clip(xs-x,-STEP,STEP);x2=np.clip(x+move,LIM[:,0],LIM[:,1])
    if np.abs(x0).max()>.02:
        if c0<c1:w['won']+=1;w['trust']=round(min(1.,w['trust']*1.06),3)
        else:w['lost']+=1;w['trust']=round(max(.2,w['trust']*.9),3)
    one=np.array([2*bb[i]*1.-0 for i in range(N)]);one=np.array([(lambda u:(2*u*(bb[i]-A[i]@x0)-u*u*A[i,i])/c0)(np.clip((bb[i]-A[i]@x0)/(A[i,i]+1/NE),-1.5,1.5)) for i in range(N)]);u=bb-A@x0;top=[i for i in np.argsort(-one)[:3] if one[i]>.004]
    say=lambda i,sg:K[i][7] if sg<0 else K[i][8];txt=[say(i,u[i])+' (%.0f%%)'%(100*one[i]) for i in top]
    w.update(R=[[float('%.4g'%q) for q in v] for v in R1],r=[float('%.4g'%q) for q in r1],A=tri(A1),b=[float('%.4g'%q) for q in b1],x=[round(float(q),3) for q in x2],n=w['n']+1);w['log']=(w['log']+[{'at':(dt.datetime(1970,1,1)+dt.timedelta(hours=TH)).strftime('%Y-%m-%dT%H:%M:%SZ'),'why':[[K[i][0],1 if u[i]>0 else -1,round(float(one[i]),3)] for i in top],'gain':round(1-c0/c1,4),'trust':w['trust']}])[-60:]
    s['why']=w;json.dump(s,open(W+'out/state.json','w'),separators=(',',':'))
    print('WHY this forecast was off, share of the miss each cause explains alone:','; '.join(txt) if txt else 'no single cause stands out');print('WHY check: with what was learned the misses are %.1f%% smaller than without (squared), trust %.2f, helped %d times, hurt %d'%(100*(1-c0/c1),w['trust'],w['won'],w['lost']))
    print('  typical miss, now | without the lessons | mean:',' '.join('%s %.2f|%.2f|%+.2f'%(v,(q[0]/q[2])**.5,(q[1]/q[2])**.5,q[3]/q[2]) for v,q in by.items()));print('  settings now:',' '.join('%s %+.2f'%(k[0],v) for k,v in zip(K,x2) if abs(v)>.05),'| %.0f s'%(time.time()-t0),flush=True)
if __name__=='__main__':main()
