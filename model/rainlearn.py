"""OLF-Rapid learns how much rain falls: its hourly amounts of the last days against the radar (with gauges), on blocks of 12 miles. Where the model has the same area wet but too much in the
heavy band, the amounts are brought to what the radar measured for the same share of the area, strength by strength. The place of the rain is never changed. It counts only while it helps."""
import numpy as np,base64,lzma
K=4;ED=.1*(400**(np.arange(25)/24.)) # strengths: 0.1 to 40 mm an hour
LG=lambda l:0 if l<=3 else 1;MAXL=12;BR=5
def blocks(a,k=None): # means over 4 x 4 cells; -1 where less than 70 % is known
    h,w=a.shape[0]//K*K,a.shape[1]//K*K;k=np.ones(a.shape,bool) if k is None else k;s=k[:h,:w].reshape(h//K,K,w//K,K).sum((1,3));v=np.where(k,a,0)[:h,:w].reshape(h//K,K,w//K,K).sum((1,3))/np.maximum(s,1);o=np.where(s>=.7*K*K,v,-1);o[:BR]=o[-BR:]=-1;o[:,:BR]=o[:,-BR:]=-1;return o
z_=lambda x:np.where(x>.02,1+np.rint(np.log(np.maximum(x,.02)/.02)*30),0).clip(0,255).astype(np.uint8);x_=lambda b:np.where(b>0,.02*np.exp((b.astype(float)-1)/30),0)
class Rain:
    def __init__(s,m=None):
        m=m or {};s.p=m.get('p',[]);s.hm=np.array(m.get('hm',np.zeros((2,24))),float);s.ho=np.array(m.get('ho',np.zeros((2,24))),float);s.n=list(m.get('n',[0,0]));s.trust=float(m.get('trust',.6));s.e=list(m.get('e',[0,0,0]));s.done=m.get('done',{});s.ly=None
    def table(s,g): # strengths ED -> factor
        if s.ly is not None and s.n[g]<30 and s.ly[0][g].sum()>60:k_=(30-s.n[g])/30;HM,HO=s.hm[g]+k_*s.ly[0][g],s.ho[g]+k_*s.ly[1][g] # the same weeks of last year, until this year has seen as much
        else:HM,HO=s.hm[g],s.ho[g]
        if (s.n[g]<2.5 and s.ly is None) or HM[8:].sum()<60 or HO[8:].sum()<60:return None
        c=lambda h:np.r_[np.cumsum(h[::-1])[::-1],0];a,b=c(HM),c(HO);f=np.ones(25)
        for i,x in enumerate(ED):
            if x<.4 or a[i]<12:f[i]=np.nan;continue # too few cells this strong: as for the strength below
            y=np.interp(-a[i],-b,ED);w=a[i]/(a[i]+40);f[i]=np.clip(1+w*(y/x-1),.55,1.5)
        k=np.isfinite(f);q=np.where(k)[0]
        if not len(q):return None
        f[:q[0]]=1;f[q[-1]+1:]=f[q[-1]];f=np.convolve(np.r_[f[:1],f,f[-1:]],[.25,.5,.25],'valid');y=np.maximum.accumulate(ED*f);return y/ED
    def factor(s,l):
        t=s.table(LG(l));t=t if t is not None else s.table(1-LG(l));return None if t is None else 1+s.trust*(t-1)
    def check(s,T,radar): # radar: function hour since 1970 -> map (mm, -1 unknown) or None
        R={};m=0
        for p in s.p:
            F=None
            for i in range(p['s'][0]):
                h=p['t']+i+1;k='%d_%d'%(p['t'],i+1)
                if h>T or k in s.done or h<T-3:continue
                if h not in R:
                    try:o=radar(h);R[h]=None if o is None else blocks(o,o>=0)
                    except Exception as e:R[h]=None;s.why=repr(e)[:110]
                o=R[h]
                if o is None:continue
                F=x_(np.frombuffer(lzma.decompress(base64.b64decode(p['b'])),np.uint8).reshape(p['s'])) if F is None else F;x=F[i];w=o>=0;s.done[k]=int(T);g=LG(i+1);m+=1
                s.hm[g]=s.hm[g]*.985+np.histogram(x[w],ED)[0];s.ho[g]=s.ho[g]*.985+np.histogram(o[w],ED)[0];s.n[g]=round(s.n[g]*.985+1,2)
                if p.get('f') and p['f'][g]:
                    y=x*np.interp(np.log(np.maximum(x,.05)),np.log(ED),p['f'][g]);q=w&((x>.3)|(o>.3))
                    if q.sum()>30:s.e=[round(float(a),3) for a in(.97*s.e[0]+np.sqrt(((x-o)[q]**2).mean()),.97*s.e[1]+np.sqrt(((y-o)[q]**2).mean()),.97*s.e[2]+1)]
        s.done={k:v for k,v in s.done.items() if v>=T-30}
        if m and s.e[2]>2:s.trust=float(np.clip(s.trust+(.05 if s.e[1]<=s.e[0] else -.1),0,1))
        t=s.table(1);return 'RAIN AMOUNTS %d hours compared, trust %.2f'%(m,s.trust)+('; NOTE no radar for an hour: '+s.why if getattr(s,'why',None) else '')+('' if t is None else '; 1, 3, 10 mm an hour times %s'%' '.join('%.2f'%np.interp(np.log(v),np.log(ED),t) for v in(1,3,10)))+('; typical miss without and with it %.2f %.2f mm'%(s.e[0]/s.e[2],s.e[1]/s.e[2]) if s.e[2]>0 else '')
    def add(s,T,rain): # rain: [hour from the start, row, column] sums since the start, before any correction
        n=min(len(rain)-1,MAXL);B=np.stack([np.maximum(blocks(rain[i+1]-rain[i]),0) for i in range(n)]);t=[s.factor(1),s.factor(6)];s.p=[p for p in s.p if p['t']!=T and p['t']>=T-MAXL-1]+[{'t':int(T),'s':list(B.shape),'b':base64.b64encode(lzma.compress(z_(B).tobytes(),preset=9)).decode(),'f':[None if x is None else [round(float(v),3) for v in x] for x in t]}]
    def apply(s,rain): # -> the same sums with amounts as learned; the strength is that of the blocks around, so that the pattern inside them stays
        import cv2;o=np.zeros_like(rain)
        for i in range(1,len(rain)):
            x=np.maximum(rain[i]-rain[i-1],0);t=s.factor(i)
            if t is not None:b=cv2.blur(x.astype(np.float32),(K+1,K+1));x=x*np.interp(np.log(np.maximum(b,.05)),np.log(ED),t)
            o[i]=o[i-1]+x
        return o
    def out(s):return {'p':s.p[-13:],'hm':np.round(s.hm,1).tolist(),'ho':np.round(s.ho,1).tolist(),'n':s.n,'trust':round(s.trust,2),'e':s.e,'done':s.done}
