"""Opus Core's memory: what it got wrong before, kept from run to run and used to do better.
1. maps: average miss by place for each lead time (temperature also by time of day), taken off the next forecasts
2. rain: how much too wet or dry it is against US radar
3. phys: the steady nudge that observations keep giving the model's temperatures, fed back into its physics during the forecast
Each part is trusted little at first, more with every check, and less again if the checks show it does not help."""
import numpy as np,base64,zlib,math,datetime as dt
from scipy.ndimage import map_coordinates
import oc,da
from oc import NLAT,NLON,L,LA,LO,CO,S,sm,half,LAT,LON,SF,gauss,GRIDS
TRF=1. # factor on the relaxation times, the same as in core.c
LEADS=(12,24,48,72);STEP={'t':.1,'p':.12,'u':.1}
def enc(a,st):return base64.b64encode(zlib.compress(np.clip(np.round(a/st),-127,127).astype(np.int8).tobytes(),9)).decode()
def dec(s,sh,st):return np.frombuffer(zlib.decompress(base64.b64decode(s)),np.int8).reshape(sh).astype(float)*st
LL=gauss(128);S15=np.array(oc.OLDL[15]);S15=(S15[1:]+S15[:-1])/2 # lessons are kept on every 2nd or 4th point of the 90-mile grid and on its 15 layers, whatever the model's grid is
def up(a,k): # coarse map (every k-th point of the 90-mile grid) back to the model grid
    b=np.concatenate([a,a[...,:1]],-1);J,I=np.meshgrid(np.interp(-LAT,-LL[::k],np.arange(128//k)),LON/360*(256//k),indexing='ij');f=lambda x:map_coordinates(x,[J,I],order=1,mode='nearest');return np.stack([f(x) for x in b]) if a.ndim==3 else f(b)
def down(F,k): # model grid -> every k-th point of the 90-mile grid
    J,I=np.meshgrid(np.interp(-LL[::k],-LAT,np.arange(NLAT)),np.arange(0,256,k)/256*NLON,indexing='ij');return map_coordinates(np.concatenate([F,F[:,:1]],1),[J,I],order=1,mode='nearest')
def layers(X,s0,s1):i=np.clip(np.searchsorted(s0,s1),1,len(s0)-1);w=np.clip((s1-s0[i-1])/(s0[i]-s0[i-1]),0,1)[:,None,None];return X[i-1]*(1-w)+X[i]*w # from one set of layers to another
C2=(64,128);C4=(15,32,64);down2=lambda a:a.reshape(32,2,64,2).mean((1,3))
TR=np.where(SF<.07,10.8,np.where(SF<.2,21.7,np.where(SF<.61,79.,57.)))*TRF # days: the relaxation times in core.c
class Memory:
    def __init__(s,d=None):
        d=d or {};s.maps=d.get('maps',{});s.rain=d.get('rain',{'lr':0.,'n':0});s.phys=d.get('phys',{'n':0,'gain':1.,'inc':None,'won':0,'lost':0});s.days=d.get('days',{});s.runs=d.get('runs',0);s.gate=d.get('gate',{'t':1.,'p':1.,'u':1.});s.last=None
        try: # the same lessons of this time of last year
            import almanac;s.alm=almanac.A(d.get('alm'));s.last=s.alm.old(dt.datetime.now(dt.timezone.utc))
        except Exception as e:s.alm=None;print('NOTE almanac not read:',repr(e)[:120])
        if d and not d.get('blk'): # 1 Jan 2027: mountains inside a cell hold the wind back (core.c, gwave): what was learned about the pressure before belongs to the old model and counts half
            for k,m in s.maps.items():
                if k[0]=='p':m['n']=max(1,int(m['n']*.5))
        if d and (d.get('grid') or 0)>=1170<=oc.GID: # the 45-mile and the 32-mile version share layers and physics: lessons carry over, a little less trusted
            if d['grid']!=oc.GID:
                for m in s.maps.values():m['n']=max(1,int(m['n']*.7))
        elif d and d.get('grid')!=oc.GID: # lessons learned on another version of the model count little until this one has made its own
            for m in s.maps.values():m['n']=min(m['n'],1)
            s.phys={'n':0,'gain':1.,'inc':None,'won':0,'lost':0}
    def dump(s):return {'grid':oc.GID,'blk':1,'maps':s.maps,'rain':s.rain,'phys':s.phys,'days':s.days,'runs':s.runs,'gate':s.gate,**({'alm':s.alm.dump()} if s.alm else {})}
    def shelf(s): # once a run: what is known now goes into the almanac
        if not s.alm:return
        try:s.shelf_()
        except Exception as e:print('NOTE almanac not written:',repr(e)[:160])
    def shelf_(s):
        D={};st={}
        for k,m in s.maps.items():D[k]=down2(dec(m['q'],C2,STEP[k[0]]))*m['n']/(m['n']+5.);st[k]=.1
        D['rain']=np.array([s.rain['lr']*s.rain['n']/(s.rain['n']+5.)]);st['rain']=.002
        if s.phys['inc']:D['phys']=dec(s.phys['inc'],C4,.05);st['phys']=.1
        s.alm.put(dt.datetime.now(dt.timezone.utc),D,st)
    def ly(s,k,w=None): # last year's map for this lesson, on this grid, and its share
        if not s.last or k not in s.last or s.last[k].shape!=(32,64):return None,0.
        return up(s.last[k],4),s.alm.w(k[0]) if w is None else w
    # ---- 1. maps of the average miss ----
    def key(s,v,lead,hh):return '%s_%d_%02d'%(v,lead,hh) if v=='t' else '%s_%d'%(v,lead)
    def note(s,v,lead,hh,la,lo,miss): # miss = measured minus raw forecast at points
        miss=np.asarray(miss,float);med=np.median(miss);ok=np.abs(miss-med)<{'t':14,'p':18,'u':14}[v];lim={'t':9,'p':12,'u':8}[v];P=np.stack([np.asarray(la)[ok],np.asarray(lo)[ok],np.ones(ok.sum())],1)
        F=np.clip(da.pointfield(P,np.clip(miss[ok],-lim,lim),((900,.8),(500,.6),(300,.6)) if v=='t' else((1100,.8),(700,.6))),-lim,lim);k=s.key(v,lead,hh);m=s.maps.get(k);n=m['n'] if m else 0;a=max(1/(n+1),.06);old=up(dec(m['q'],C2,STEP[v]),2) if m else 0.
        if s.last and m: # which share of last year's lesson would have been best here
            y,_=s.ly(k)
            if y is not None:c=old*n/(n+5.);pt=lambda a:a[np.clip(np.rint(np.interp(-P[:,0],-LAT,np.arange(NLAT))).astype(int),0,NLAT-1),np.rint((P[:,1]%360)/360*NLON).astype(int)%NLON];a_,b_=pt(c),pt(y);s.alm.tell(v,[np.abs(miss[ok]-(1-q)*a_-q*b_).mean() for q in(0,.25,.5,.75,1.)])
        s.maps[k]={'n':n+1,'q':enc(down((1-a)*old+a*F,2),STEP[v])}
    def one(s,v,lead,hh):
        m=s.maps.get(s.key(v,lead,hh))
        y,w=s.ly(s.key(v,lead,hh))
        if not m:return None if y is None else y*w
        x=up(dec(m['q'],C2,STEP[v]),2)*m['n']/(m['n']+5.);return x if y is None else (1-w)*x+w*y
    def at(s,v,lead,hh): # correction to add to a forecast this many hours ahead, valid at hour hh UTC
        def L1(l):
            if v!='t':x=s.one(v,l,0);return 0. if x is None else x
            r=hh%24/6;i=int(r);w=r-i;M=[s.one(v,l,h) for h in(0,6,12,18)];have=[m for m in M if m is not None]
            if not have:return 0.
            mean=sum(have)/len(have);g=lambda k:M[k%4] if M[k%4] is not None else mean*(.5 if len(have)<3 else .8)
            return g(i)*(1-w)+g(i+1)*w
        if lead<=0:return np.zeros(LA.shape)
        if lead<=12:r=L1(12)*lead/12.
        elif lead>=72:r=L1(72) 
        else:
            i=[k for k in range(3) if LEADS[k]<=lead][-1];f=(lead-LEADS[i])/(LEADS[i+1]-LEADS[i]);r=L1(LEADS[i])*(1-f)+L1(LEADS[i+1])*f
        return np.zeros(LA.shape)+r*s.gate[v]
    def regate(s,log): # do the corrections help? compare the corrected with the raw misses of the last checks
        for v,k in(('t','t2'),('p','slp'),('u','t850')):
            q=[(r[k],r[k+'r']) for r in log if k in r and k+'r' in r and r.get('c')][-24:]
            if len(q)>=6:s.gate[v]=round(float(np.clip(s.gate[v]*(1.15 if sum(a for a,b in q)<=sum(b for a,b in q) else .7),.1,1)),3)
    # ---- 2. rain ----
    def rainnote(s,fc,radar):
        m=(LA>28)&(LA<47)&(LO>262)&(LO<288)&(S['land']>.5);a,b=float((radar*CO)[m].sum()/CO[m].sum()),float((fc*CO)[m].sum()/CO[m].sum())
        if a<.015 and b<.015:return None
        x=float(np.clip(math.log((a+.01)/(b+.01)),-1,1));n=s.rain['n'];g=max(1/(n+1),.04);s.rain={'lr':round(s.rain['lr']*(1-g)+x*g,4),'n':n+1};return round((a+.01)/(b+.01),2)
    def rainfac(s):
        a=np.abs(LA);w=np.clip((a-18)/10,0,1)*np.clip((72-a)/8,0,1);near=np.clip((LO-215)/12,0,1)*np.clip((312-LO)/12,0,1)*(LA>0);return np.exp(s.rain['lr']*s.rain['n']/(s.rain['n']+5.)*w*(.4+.6*near))
    # ---- 3. physics ----
    def physnote(s,inc): # inc: sum of what observations added to the temperatures over the last 12 hours
        x=np.clip(np.stack([down(sm(np.clip(k,-8,8),600),4) for k in layers(inc,SF,S15)])*2,-6,6);n=s.phys['n'];g=max(1/(n+1),.04);old=dec(s.phys['inc'],C4,.05) if s.phys['inc'] else 0.;s.phys['inc']=enc((1-g)*old+g*x,.05);s.phys['n']=n+1
    def nudge(s): # K per day
        if not s.phys['inc']:return np.zeros((L,NLAT,NLON))
        n=s.phys['n'];return np.clip(up(layers(dec(s.phys['inc'],C4,.05),S15,SF),4)*.4*n/(n+5.)*s.phys['gain'],-1.2,1.2)
    def climate(s,TCL):return TCL+s.nudge()*TR[:,None,None]
    def judge(s,wth,wo): # the same start with and without the nudge, both checked against today's measurements
        k=[x for x in('t2','slp','t850') if x in wth and x in wo]
        if not k:return
        r=float(np.mean([wth[x]/max(wo[x],.1) for x in k]))
        if r<1:s.phys['gain']=round(min(1.6,s.phys['gain']*1.08),3);s.phys['won']+=1
        else:s.phys['gain']=round(max(.1,s.phys['gain']*.82),3);s.phys['lost']+=1
        return round(r,4)
    def day(s,date,e):
        d=s.days.setdefault(date,{})
        for k in('t2','slp','t2r','slpr'):
            if k in e:q=d.setdefault(k,[0,0.]);q[0]+=1;q[1]=round(q[1]+e[k],3)
    def summary(s):
        m=s.at('t',24,0);land=(S['land']>.5)&(np.abs(LA)<70);P=s.nudge();D=sorted(s.days.items())[-90:]
        return {'runs':s.runs,'t':round(float(np.average(np.abs(m)[land],weights=CO[land])),2),'maps':sum(x['n'] for x in s.maps.values()),'rain':round(math.exp(s.rain['lr']*s.rain['n']/(s.rain['n']+5.)),3),'rn':s.rain['n'],'phys':{'n':s.phys['n'],'gain':s.phys['gain'],'max':round(float(np.abs(P).max()),2),'won':s.phys['won'],'lost':s.phys['lost']},'gate':s.gate,'days':[[k]+[round(v[x][1]/v[x][0],2) if x in v else None for x in('t2','slp','t2r','slpr')] for k,v in D]}
