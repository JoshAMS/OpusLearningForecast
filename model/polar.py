"""Satellite soundings for the start of the forecast, from NOAA's public observation files. Polar satellites: the warmth of the air in deep layers from the microwave sounders (AMSU-A on five satellites),
day and night, through clouds, over both poles. GPS satellites: how the air bends their signals as they set behind the horizon, a thermometer for heights of 7 to 35 km that needs no correction."""
import os,ctypes,numpy as np,datetime as dt,winds as wn
W=os.path.dirname(os.path.abspath(__file__))+'/';H0=dt.datetime(1970,1,1)
def lib():
    if not hasattr(lib,'x'):
        import subprocess
        if not os.path.exists(W+'ev.so') or os.path.getmtime(W+'ev.so')<os.path.getmtime(W+'ev.c'):subprocess.run(['gcc','-O3','-fsigned-char','-shared','-fPIC',W+'ev.c','-o',W+'ev.so','-lm'],check=True)
        lib.x=ctypes.CDLL(W+'ev.so');lib.x.ev.restype=ctypes.c_long
    return lib.x
def stream(b,types,slots,cap):
    A,B,D=wn.tables(b);P=[];st=np.zeros(256,np.int32);en=np.zeros(256,np.int32);root={v[0]:k for k,v in D.items()}
    def seq(L):
        i=0;ds=dw=d7=0
        while i<len(L):
            f=L[i]
            if f[0]=='2':
                y=int(f[3:])
                if f[:3]=='201':dw=y-128 if y else 0
                elif f[:3]=='202':ds=y-128 if y else 0
                elif f[:3]=='207':d7=y
                else:raise ValueError(f)
                i+=1
            elif f in D and D[f][0][:3]=='DRP':w={'DRPSTAK':8,'DRP8BIT':8,'DRP1BIT':1,'DRP16BIT':16}[D[f][0]];k=len(P);P.append(None);seq([L[i+1]]);P[k]=(1,w,0,len(P)-k-1,0,0);i+=2
            elif f[0]=='1':n=int(f[1:3]);k=len(P);P.append(None);seq(L[i+1:i+1+n]);P[k]=(2,int(f[3:]),0,len(P)-k-1,0,0);i+=1+n
            elif f in D:seq(D[f][1]);i+=1
            else:
                n,u,sc,rf,w=B[f];i+=1
                if 'CCITT' in u or n not in slots and True and w>32:P.append((3,w,-1,0,0,0));continue
                if 'TABLE' not in u:sc+=ds+d7;w+=dw+((10*d7+2)//3 if d7 else 0);rf*=10**d7
                P.append((0,w,slots.get(n,-1),0,rf,10.**-sc))
    for a,v in A.items():
        n=v.split()[0]
        if n in types and n in root:k=int(n[-3:]);st[k]=len(P);seq(D[root[n]][1]);en[k]=len(P)
    P=np.array(P,wn.OP);o=np.empty((cap,2));p=lambda a:a.ctypes.data_as(ctypes.c_void_p);n=lib().ev(b,ctypes.c_long(len(b)),p(P),p(st),p(en),p(o),ctypes.c_long(cap));return o[:n]
TM={'YEAR':0,'MNTH':1,'DAYS':2,'HOUR':3,'MINU':4}
def when(v):return np.array([(dt.datetime(int(a),int(b),int(c),int(d) if d<24 else 0,int(e) if e<60 else 0)-H0).total_seconds()/3600 if a<2100 else np.nan for a,b,c,d,e in v])
def amsu(b): # -> hour, lat, lon, satellite, spot (1 to 30), land/sea, 15 channel temperatures
    s={**TM,'CLAT':5,'CLON':6,'SAID':7,'FOVN':8,'LSQL':9,'CHNM':10,'TMBR':11};o=stream(b,('NC021023',),s,40000000);k=np.append(np.flatnonzero(o[:,0]==-2),len(o));R=[]
    for a,e in zip(k[:-1],k[1:]):
        n=int(o[a,1]);q=o[a+1:e]
        if len(q)%n:continue
        q=q.reshape(-1,n,2);i=q[:,0,0].astype(int);v=q[:,:,1];R.append(np.concatenate([v[[int(np.flatnonzero(i==c)[0]) for c in range(10)]],v[np.flatnonzero(i==11)[:15]]]).T)
    X=np.concatenate(R);X[X>1e29]=np.nan;X=X[np.isfinite(X[:,:10]).all(1)];return np.column_stack([when(X[:,:5]),X[:,5:10],X[:,10:]])
def atms(b): # the temperature channels of ATMS (NOAA-20, NOAA-21: afternoon orbit), in the same columns as amsu(): its channels 6 to 12 have the frequencies of AMSU-A 5 to 11. Spot: counted in spots of AMSU-A (the same angle); land or sea is put in later
    s={**TM,'CLATH':5,'CLONH':6,'SAID':7,'FOVN':8,'CHNM':11,'TMANT':12};o=stream(b,('NC021203',),s,60000000);k=np.append(np.flatnonzero((o[:,0]==-2)|(o[:,0]==-1)),len(o));R=[]
    for a,e in zip(k[:-1],k[1:]):
        q=o[a+1:e];n=int(o[a,1]) if o[a,0]==-2 else 1
        if len(q)==0 or len(q)%n:continue
        q=q.reshape(-1,n,2);i=(q[:,0,0]%100).astype(int);v=q[:,:,1].T;j=[np.flatnonzero(i==c) for c in range(9)];T=np.flatnonzero(i==12)
        if len(T)<22 or any(len(x)==0 for x in j):continue
        h=v[:,[x[0] for x in j]];x=np.full((n,26),np.nan);x[:,:8]=h[:,:8];x[:,8]=15.5+(h[:,8]-48.5)/3;x[:,9]=0;x[:,14:21]=v[:,T[5:12]];R.append(x)
    X=np.concatenate(R);X[X>1e29]=np.nan;X=X[np.isfinite(X[:,:10]).all(1)];return np.column_stack([when(X[:,:5]),X[:,5:10],X[:,10:25]])
def few(u,share,piece=600000): # a part of a big file: many small pieces at even distances, so that every orbit is seen in stripes and no region is left out (2.5 MB pieces left holes of 3,000 miles)
    import urllib.request,concurrent.futures as cf
    n=int(urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=60).headers['Content-Length']);m=max(2,int(np.ceil(n*share/piece)))
    if m*piece>=n:return wn.rd(u,t=200)
    P=np.linspace(0,n-piece,m).astype(int)
    with cf.ThreadPoolExecutor(6) as ex:return b''.join(ex.map(lambda a:wn.rd(u,'%d-%d'%(a,a+piece-1),t=120),P))
def ro(b): # -> hour, lat, lon, satellite, then refractivity at fixed heights (km above the sea) RZ
    s={**TM,'CLATH':5,'CLONH':6,'SAID':7,'HEIT':8,'ARFR':9,'QFRO':10};o=stream(b,('NC003010',),s,60000000);k=np.append(np.flatnonzero(o[:,0]==-1),len(o));R=[]
    for a,e in zip(k[:-1],k[1:]):
        q=o[a+1:e];i,v=q[:,0],q[:,1];t=[v[i==j] for j in range(5)]
        if any(len(x)==0 for x in t):continue
        la,lo,sa=v[i==5],v[i==6],v[i==7];z=v[i==8];n=v[i==9][::2][:len(z)]
        if len(z)<30 or len(n)!=len(z) or len(la)==0:continue
        ok=(z<6e4)&(n<500)&(n>0)&(z>0);z,n=z[ok],n[ok]
        if len(z)<30:continue
        j=np.argsort(z);z,n=z[j]/1000,np.log(n[j]);w=np.where((RZ>=z[0]-.05)&(RZ<=z[-1]),np.interp(RZ,z,n),np.nan)
        # the mean over about a kilometre, as the model's layers see it
        R.append([*[x[0] for x in t],la[0],lo[0],sa[0],*w])
    R=np.array(R);h=when(R[:,:5]);return np.column_stack([h,R[:,5:]])
RZ=np.arange(5,36,1.)
NOM='https://nomads.ncep.noaa.gov/pub/data/nccf/com/obsproc/prod/'
def fetch(t0,t1,cache,log=print): # the soundings taken between two times: {'a': amsu table, 'r': ro table}. Files cover 6 hours each and come about 3 hours (gfs) or 6 hours (gdas) late
    os.makedirs(cache,exist_ok=True);A=[];Q=[];got=[]
    for c in range(int(t0+3)//6*6,int(t1+3)//6*6+1,6):
        for kind,fn,name in(('a','1bamua.tm00.bufr_d',amsu),('r','gpsro.tm00.bufr_d.nr',ro)):
            for src in('gdas','gfs'):
                t=H0+dt.timedelta(hours=c);f='%s/%s_%s_%s.npy'%(cache,kind,src,t.strftime('%Y%m%d%H'))
                if not os.path.exists(f):
                    try:b=wn.rd(NOM+'%s.%s/%s.t%02dz.%s'%(src,t.strftime('%Y%m%d'),src,t.hour,fn),t=120);x=name(b);np.save(f,x.astype(np.float32 if 0 else np.float64))
                    except Exception as e:
                        if src=='gfs':log('no satellite soundings (%s) for %s: %s'%(kind,t.strftime('%d %Hz'),repr(e)[:60]))
                        continue
                x=np.load(f);(A if kind=='a' else Q).append(x);got.append(kind+t.strftime('%H'));break
    E=[]
    if os.environ.get('ATMS')!='off': # read every time since 1 Jan 2027, but only to learn what its instruments read too high or too low (add()); used with ATMS=1. Tested on one map (30 Dec 18 UTC) it read the map worse: its offsets need several days of readings first
        for c in range(int(t0+3)//6*6,int(t1+3)//6*6+1,6):
            for src in('gdas','gfs'):
                t=H0+dt.timedelta(hours=c);f='%s/t_%s_%s.npy'%(cache,src,t.strftime('%Y%m%d%H'))
                if not os.path.exists(f):
                    try:np.save(f,atms(few(NOM+'%s.%s/%s.t%02dz.atms.tm00.bufr_d'%(src,t.strftime('%Y%m%d'),src,t.hour),float(os.environ.get('ATMS_SHARE','.4' if os.environ.get('ATMS')=='1' else '.2')))))
                    except Exception as e:
                        if src=='gfs':log('no ATMS for %s: %s'%(t.strftime('%d %Hz'),repr(e)[:60]))
                        continue
                E.append(np.load(f));got.append('t'+t.strftime('%H'));break
    a0=np.concatenate(A) if A else np.zeros((0,21));last={q:a0[a0[:,3]==q,0].max() for q in np.unique(a0[:,3])} # the collected files end an hour or more before the newest map: NOAA's hourly files of the RAP model's reports (north of 7 N, an hour late) have the newest passes
    for c in range(int(min(last.values(),default=t0))+bool(last),int(t1)+2) if not os.environ.get('NORAP') else []:
        t=H0+dt.timedelta(hours=c)
        try:x=amsu(wn.rd(NOM+'rap.%s/rap.t%02dz.1bamua.tm00.bufr_d'%(t.strftime('%Y%m%d'),t.hour),t=60,tries=1));A.append(x[x[:,0]>np.array([last.get(q,t0) for q in x[:,3]])]);got.append('hourly'+t.strftime('%H'))
        except Exception as e:log('no hourly soundings for %s: %s'%(t.strftime('%d %Hz'),repr(e)[:50]))
    if A:A=[np.concatenate(A)];_,i=np.unique(np.round(A[0][:,[0,1,2,3,4]],3),axis=0,return_index=True);A=[A[0][np.sort(i)]]
    cut=lambda L:np.concatenate(L)[lambda x:0] if 0 else (lambda x:x[(x[:,0]>=t0)&(x[:,0]<t1)])(np.concatenate(L)) if L else None
    log('satellite soundings read:',' '.join(got));return {'a':cut(A),'r':cut(Q),'t':cut(E)}
def _wt(): # share of each analysis layer in what a channel sees
    import json;return json.load(open(W+'amsu.json'))
def add(o,bg,oc,at,LV,t,S,bias,wide=1.): # o: the list of reports of oi.py. Every sounding becomes a statement about the thickness of the layers it sees. Returns text
    LP=np.log(LV);NL=len(LV);G=9.80665;R=287.04;msg=[];AT=[];eye=np.eye(NL);J=_wt();lev=np.array(J['lev'],float);TL=np.stack([oc.onp(bg['T'],bg['lnps'],p,True) for p in lev])
    lay=(eye[1:]-eye[:-1])*(G/R)/(LP[:-1]-LP[1:])[:,None];mid=(LP[1:]+LP[:-1])/2 # layer mean temperature from heights
    if 'top' not in bias:[bias.pop(k) for k in list(bias) if k.split('_')[1] in('9','10','11')];bias['top']=1 # learned while the layers above 30 hPa could not be corrected
    if 'v3' not in bias: # until 30 Dec 2026 a cold model was taken for a drift of the instruments: 0.7 K had piled up, and the satellites cooled the air above 6 km all over the world. The offsets of the training were right within 0.2 K
        for k in list(bias):bias.pop(k)
        bias['top']=bias['v3']=1
    tab=S.get('a');newt=S.get('t')
    if newt is not None and len(newt):newt=newt.copy();newt[:,5]=np.where(at(oc.S['land']*1.,newt[:,1],newt[:,2])<.02,1,0);tab=np.concatenate([tab,newt]) if tab is not None else newt
    if tab is not None:
        x=tab[np.abs(tab[:,0]-t)<=1.5]
        if len(x)>500:
            la,lo,sa,sp,sea=x[:,1],x[:,2],x[:,3].astype(int),x[:,4],x[:,5]==1;g=np.minimum((np.abs(sp-15.5)/3.75).astype(int),3);P=np.stack([at(a,la,lo) for a in TL],1)
            n=int(round(np.pi*6371/240));j=np.clip(((la+90)/180*n).astype(int),0,n-1);m=np.maximum(np.round(2*n*np.cos(np.radians((j+.5)*180/n-90))),3);box=j*10000+((lo%360)/360*m).astype(int)
            for c,lim,err in((5,2.5,.55),(6,2,.4),(7,2,.4),(8,2.5,.5),(9,2.5,.45),(10,3,.5),(11,4,2.)):
                w=J['w'][str(c)];W_=np.array([w[min(k,len(w)-1)]['w'] for k in range(4)]);lw=np.stack([np.interp(-lev,-LV,np.eye(NL)[i]*0+0) if 0 else 0*lev for i in range(1)]);y=x[:,5+c];hx=(P*W_[g]).sum(1)
                B_={(s,k):w[min(k,len(w)-1)]['b'].get(str(s),np.nan)+bias.get('%d_%d_%d'%(s,c,k),0.) for s in np.unique(sa) for k in range(4)};r0=y-hx;fine=np.isfinite(r0)&(y>150)&(y<300)&(sea|(c>6))
                for s in np.unique(sa[sa>200]): # ATMS: its offset is set so that it agrees in the mean with the calibrated AMSU-A of the same hours, seen through the model's map (30 degrees of latitude at a time); remembered and renewed slowly
                    for k in range(4):
                        q=fine&(sa==s)&(g==k);z='t%d_%d_%d'%(s,c,k);v=[]
                        for l in range(-90,90,30):
                            i=q&(la>=l)&(la<l+30);j=fine&(sa<200)&(la>=l)&(la<l+30)
                            if i.sum()>60 and j.sum()>200:v.append((np.median(r0[i])-np.median(r0[j]-np.array([B_[a,b_] for a,b_ in zip(sa[j],g[j])])),min(i.sum(),2000)))
                        if v:v=np.array(v);new=float(np.average(v[:,0],weights=v[:,1]));bias[z]=round(new if z not in bias else .8*bias[z]+.2*new,3)
                        B_[s,k]=bias.get(z,np.nan)
                b=np.array([B_[s,k] for s,k in zip(sa,g)]);d=r0-b
                if not os.environ.get('NOSCAN'): # the four groups of viewing angles are coarse: inside one group the readings still differ by up to 1.5 K from spot to spot, and left from right. What each spot reads more than all spots together, over the whole globe, is taken off (remembered and renewed slowly)
                    sp_=np.clip(np.rint(sp).astype(int),1,30);mid_=np.abs(la)<70
                    for s in np.unique(sa):
                        q=fine&(sa==s)&mid_&np.isfinite(d)&(np.abs(d)<8);n_=np.bincount(sp_[q],minlength=31)
                        if q.sum()<1500:m_=np.full(31,np.nan)
                        else:m_=np.array([np.median(d[q&(sp_==i)]) if n_[i]>40 else np.nan for i in range(31)]);m_-=np.nanmean(m_)
                        for i in range(1,31):
                            z='s%d_%d_%d'%(s,c,i);x_=np.clip(m_[i],-5,5)
                            if x_==x_:bias[z]=round(float(x_ if z not in bias else .8*bias[z]+.2*x_),3)
                        d=d-np.where(sa==s,np.array([0.]+[bias.get('s%d_%d_%d'%(s,c,i),0.) for i in range(1,31)])[sp_],0)
                b=r0-d;ok=np.isfinite(d)&(y>150)&(y<300)&(sea|(c>6))&(np.abs(d)<lim*1.8*wide)
                if os.environ.get('ATMS')!='1':
                    q_=ok&(sa>200)&(np.abs(d)<lim*1.8);ok&=sa<200;AT.append('%d %d %.2f/%.2fK'%(c,q_.sum(),np.sqrt(np.mean(d[q_]**2)),np.sqrt(np.mean(d[ok]**2)))) if q_.sum()>200 else None # only learning: how far its readings are off beside those of AMSU-A
                if c==6:ok&=at(np.exp(bg['lnps']),la,lo)>8e4
                if ok.sum()<200:continue
                for s in np.unique(sa[ok&(sa<200)]): # the instruments drift slowly: a little of what is left over is learned each time, never much, for it may be the model that is off
                    for k in range(4):
                        q=ok&(sa==s)&(g==k)
                        if q.sum()>150:z='%d_%d_%d'%(s,c,k);bias[z]=round(float(np.clip(.97*bias.get(z,0.)+.03*np.clip(np.median(d[q]),-.5,.5),-.15,.15)),4)
                u,i=np.unique(box[ok],return_inverse=True);cnt=np.bincount(i);av=lambda v:np.bincount(i,v[ok])/cnt;r=np.radians(lo);la1=av(la);lo1=np.degrees(np.arctan2(av(np.sin(r)),av(np.cos(r))));d1=av(d);gm=np.bincount(i,g[ok])/cnt;w1=W_[np.clip(np.rint(gm).astype(int),0,3)]
                # weights on the levels of the training -> weights on our layers; what lies above the top stays as the forecast has it
                M=np.zeros((len(lev),NL-1));
                for a,p in enumerate(np.log(lev)):
                    if p<LP[-1]-.05:continue
                    k=int(np.clip(np.searchsorted(-mid,-p),1,NL-2)) if p<mid[0] else 0
                    if k==0:M[a,0]=1
                    else:f=np.clip((p-mid[k-1])/(mid[k]-mid[k-1]),0,1);M[a,k-1]=1-f;M[a,k]=f
                WL=w1@M;V=WL@lay;in_=WL.sum(1)/np.maximum(w1.sum(1),.1);k=in_>.6;e=err*np.sqrt(1+3/np.minimum(cnt,9))+(4. if c>9 else 1.2)*(1-in_) # part of what the highest channels see lies above our levels, where the model is rough
                o.add(la1[k],lo1[k],0,V[k],d1[k],e[k],2.5);msg.append('ch%d %d %.2fK'%(c,k.sum(),np.sqrt(np.mean(d1[k]**2))))
    if AT:msg.append('| ATMS, learning only: '+' '.join(AT))
    tab=S.get('r')
    if tab is not None:
        x=tab[np.abs(tab[:,0]-t)<=1.5]
        if len(x)>50:
            la,lo=x[:,1],x[:,2];N=x[:,4:];ph=oc.phi(bg)/G;tv=bg['T'];pl=np.log(oc.SFH)[:,None,None]+bg['lnps'][None];zz=np.stack([at(a,la,lo) for a in ph]);tt=np.stack([at(a,la,lo) for a in bg['T']]);qq=np.stack([at(a,la,lo) for a in bg['q']]);pp=np.stack([at(a,la,lo) for a in pl]);n_=0;ss=[]
            sn=np.sin(np.radians(la))**2;g0=9.780325*(1+.00193185*sn)/np.sqrt(1-.00669435*sn);re=6378137/(1+.00669435+.00344978644-.013*sn)if 0 else 6378137/(1+.003352811+.003449787-2*.003352811*sn)
            for i_,h in enumerate(RZ):
                if h<8 or h>30 or i_%2:continue
                # refractivity with the constants of Rueger 2002, as EUMETSAT's ROM SAF advises: .115 % more than with 77.6, which made the measured air look .25 K too cold
                z=h*1000.;H_=g0/G*re*z/(re+z) # measured height -> the model's height
                k=np.clip((zz>H_).sum(0),1,len(zz)-1);r=np.arange(len(la));f=np.clip((H_-zz[k,r])/(zz[k-1,r]-zz[k,r]),0,1);T=tt[k,r]*(1-f)+tt[k-1,r]*f;p=pp[k,r]*(1-f)+pp[k-1,r]*f;q=np.exp(np.log(qq[k,r]+1e-9)*(1-f)+np.log(qq[k-1,r]+1e-9)*f);P=np.exp(p);e=q*P/(.622+.378*q);nm=np.log(.776*P/T+3730*e/T**2) if os.environ.get('OLDN') else np.log(.77689*(P-e)/T+.712952*e/T+3754.63*e/T**2);d=(N[:,i_]-nm);lim=.05 if h>11 else .03;ok=np.isfinite(d)&(np.abs(d)<lim*wide)&(p<np.log(4e4))&(p>LP[-1]+np.log(100.)+.05)
                if ok.sum()<25:continue
                y=p[ok]-np.log(100.);a=np.clip(np.searchsorted(-LP,-y),1,NL-1);w=(y-LP[a-1])/(LP[a]-LP[a-1]);V=np.zeros((ok.sum(),NL));m=np.arange(ok.sum());V[m,a-1]=1-w;V[m,a]=w;s=1/(LP[a]-LP[a-1]);V[m,a]+=s;V[m,a-1]-=s # change of density at a height: thickness below and temperature there
                u=R*T[ok]/G;er={True:.0045,False:.007}[h>=10]*(1 if h<=24 else 1.5);o.add(la[ok],lo[ok],0,V,d[ok]*u,er*u,2.5);n_+=ok.sum();ss.append('%dkm %.2f%%'%(h,100*np.sqrt(np.mean(d[ok]**2))))
            msg.append('gps %d (%s)'%(n_,' '.join(ss[::2])))
    return ' '.join(msg)
if __name__=='__main__':
    import time;t=time.time();a=amsu(open('ob/1bamua.tm00.bufr_d','rb').read());print(a.shape,'%.1f s'%(time.time()-t));print(np.round(a[::20000],2)[:4]);print({int(s):int((a[:,3]==s).sum()) for s in np.unique(a[:,3])},'poleward of 60:',(np.abs(a[:,1])>60).mean(),'hours',np.nanmin(a[:,0])%24,np.nanmax(a[:,0])%24)
    print('mean of channels',np.round(np.nanmean(a[:,6:],0),1),'missing',np.round(np.isnan(a[:,6:]).mean(0),2));t=time.time();r=ro(open('ob/gpsro.tm00.bufr_d.nr','rb').read());print(r.shape,'%.1f s'%(time.time()-t));print({int(s):int((r[:,3]==s).sum()) for s in np.unique(r[:,3])});print(np.round(np.exp(np.nanmean(r[:,4:],0)),1))
    np.savez('ob/dec.npz',a=a,r=r)
