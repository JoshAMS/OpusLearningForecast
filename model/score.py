"""The scorecard: every model's forecast is kept at 860 fixed weather stations and compared with what these stations later report.
python3 score.py   (after step.py, models.py and archive.py; reads and rewrites out/state.json, writes out/score.json for the pages)
Kept from run to run in state.json, "score": pend = forecasts still waiting for their hour, sum = misses so far by model, temperature or pressure, region and hours ahead.
Opus Core itself never reads this: it only tells the pages which model to trust where."""
import json,os,re,base64,datetime as dt,numpy as np
W=os.path.dirname(os.path.abspath(__file__))+'/';H0=dt.datetime(1970,1,1);LEAD=[12,24,48,72,96,120];REG=['East','West','North','Tropics','South'];FADE=.97;DAYM=('us','opus','core','gfs','euro')
hr=lambda s:(dt.datetime.strptime(s[:16],'%Y-%m-%dT%H:%M')-H0).total_seconds()/3600
def region(a,o):return np.where((a>24.4)&(a<50)&(o>-126)&(o<-66),np.where(o>-100,0,1),np.where(np.abs(a)<=20,3,np.where(a>0,2,4)))
def picture(u):
    import cv2
    return cv2.imdecode(np.frombuffer(base64.b64decode(u.split(',',1)[1]),np.uint8),0).astype(float)
class Points:
    def __init__(s):
        s.p=np.array(json.load(open(W+'points.json')),float);s.la,s.lo,s.el=s.p.T;s.reg=region(s.la,s.lo);s.key={(int(round(a*100)),int(round(o*100))):i for i,(a,o,_) in enumerate(s.p)};z=json.load(open(W+'constants.json'));s.zh=s.at(picture(z['elev'])/255*6000)
    def at(s,a,box=(-180,-90,180,90)): # a map with cells between the edges of box, top row in the north
        from scipy.ndimage import map_coordinates
        h,w=a.shape;b=np.concatenate([a[:,-2:],a,a[:,:2]],1) if box[2]-box[0]>359 else np.pad(a,((0,0),(2,2)),'edge');y=(box[3]-s.la)/(box[3]-box[1])*h-.5;x=(s.lo-box[0])/(box[2]-box[0])*w-.5+2;return map_coordinates(b,[y,x],order=1,mode='nearest')
    def pack(s,t,p): # half degrees and half millibars
        f=lambda x,m:np.where(np.isfinite(x),np.clip(np.rint((np.nan_to_num(x)-m)*2),-126,126),127).astype(np.int8).tobytes();return base64.b64encode(f(t,0)+f(p,1000)).decode()
    def unpack(s,b):a=np.frombuffer(base64.b64decode(b),np.int8).astype(float);a=np.where(a==127,np.nan,a/2);n=len(s.la);return a[:n],a[n:]+1000
def forecasts(P): # {model: (run hour, {valid hour: (temperature, pressure) at the stations})}
    o={};lt=lambda a:a/255*108-60;lp=lambda a:a/255*130+935;up=lambda t:t+(P.zh-P.el)*.0062;no=np.full(len(P.la),np.nan)
    def grid(D,r0,start,hours):
        q={}
        for h in hours:
            k=(r0+h-start)/6
            if k==int(k) and 0<=k<len(D['T']) and D['T'][int(k)]:k=int(k);q[r0+h]=(up(P.at(lt(picture(D['T'][k])))),P.at(lp(picture(D['P'][k]))) if D.get('P') and D['P'][k] else no)
        return q
    for n in('gfs','euro','icon'):
        f=W+'models/%s.js'%n
        if os.path.exists(f):s=open(f).read();D=json.loads(s[s.index('window.OD_'):].split('=',1)[1].rstrip().rstrip(';'));r=hr(D['run']);o[n]=(r,grid(D,r,hr(D['start']),LEAD))
    m=json.load(open(W+'out/meta.json'));D=json.loads(''.join(json.load(open(W+'out/part%d.json'%i))['s'] for i in range(m['parts'])));r=hr(D['run']);o['core']=(r,grid(D,r,r-12,LEAD[:5]+[108]))
    if os.path.exists(W+'out/arch.json'):m=json.load(open(W+'out/arch.json'));D=json.loads(''.join(json.load(open(W+'out/arch%d.json'%i))['s'] for i in range(m['parts'])));o['opus']=(r,grid(D,r,D['start']/36e5,LEAD[:5]+[108]))
    if os.path.exists(W+'out/us.json'):
        D=json.load(open(W+'out/us.json'));a=hr(D['an']);b=D['box'];IN=(P.la>b[1]+1.5)&(P.la<b[3]-1.5)&(P.lo>b[0]+1.5)&(P.lo<b[2]-1.5)&(P.reg<2);z=P.at(picture(D['elev'])/255*4000,b);q={}
        for h in LEAD:
            k=int(r+h-a)
            if 0<k<len(D['T']) and D['T'][k] and k%3==0 and D['P'][k]:q[r+h]=(np.where(IN,P.at(lt(picture(D['T'][k])),b)+(z-P.el)*.0062,np.nan),np.where(IN,P.at(lp(picture(D['P'][k])),b),np.nan))
        o['us']=(r,q)
    return o
def reports(P,v): # table of reports -> measured temperature and pressure at the stations
    t=np.full(len(P.la),np.nan);p=t.copy();late=t.copy()+999
    for r in v:
        i=P.key.get((int(r[0]),int(r[1])))
        if i is None or r[7]>45 or r[7]>late[i]:continue
        late[i]=r[7]
        if r[3]>-9000:t[i]=r[3]/10
        if r[2]>-9000 and P.el[i]<500:p[i]=r[2]/10
    return t,p
def types(P,t,q): # which kinds of weather the stations see at this hour, and the stations that lie in it
    B=lambda a,b,c,d:(P.la>a)&(P.la<b)&(P.lo>c)&(P.lo<d);m=lambda x,k:float(np.nanmean(x[k])) if np.isfinite(x[k]).sum()>=3 else np.nan;low=P.el<450;o={}
    w,west,sea=B(33.8,38.2,-82.6,-77.6)&low,B(33.8,38.2,-91,-84.4)&low,B(33.5,38.5,-77.4,-74.5)&low
    if m(t,w)<min(m(t,west),m(t,sea))-1.5 and m(q,w)>(m(q,west)+m(q,sea))/2+1 and m(t,w)<14:o['damming']=w
    # cold air against the east side of the Rockies: the high plains are normally 7 to 10 C warmer than the towns a kilometre higher in the mountains. When shallow Canadian or upslope air fills the slope, most of that is gone
    f,h=B(36.5,44,-105.4,-101.5)&(P.el>900)&(P.el<1950),B(36.5,44,-109,-105.3)&(P.el>1950)&(P.el<3400)
    if m(t,f)<m(t,h)+3.5:o['rockies']=f
    c=B(33,46.5,-80,-64);x=q[c&np.isfinite(q)]
    if len(x)>=6 and np.sort(x)[:3].mean()<1000:o['coastal']=c
    lk=B(41.3,48,-89,-75)
    if m(t,lk)<-4 and m(q,B(38,48,-97,-90))-m(q,B(40,47,-76,-68))>6:o['lake']=lk
    c=B(37,50,-106,-70)
    if m(t,B(40,49.5,-104,-80))<-11:o['polar']=c
    return o
def day(P,S,V,m,ld,dt_,dq): # the quick score: the misses of this one hour, not blended with older ones. [stations, mean miss of T, stations, mean miss of the pressure] in the Lower 48, then on the whole globe
    if m not in DAYM:return
    o=[]
    for a in(P.reg<2,P.reg>=0):
        for d,big in((dt_,25),(dq,30)):e=np.abs(d[a&np.isfinite(d)]);e=e[e<big];o+=[len(e),round(float(e.mean()),3) if len(e) else 0]
    S.setdefault('day',{}).setdefault(str(V),{}).setdefault(m,{})[str(ld)]=o
def quick(S,keep=14): # for the page: {area: {hours ahead: [[hour measured, OLF's miss in T, GFS's, the Euro's, the same three for the pressure], ...]}}, only hours that all three forecast
    D=S.get('day') or {}
    if os.path.exists(W+'longquick0.json'): # the days before the quick score began
        for V,x in json.load(open(W+'longquick0.json')).items():
            for m,y in x.items():
                for l,z in y.items():D.setdefault(V,{}).setdefault(m,{}).setdefault(l,z)
    if not D:return {}
    top=max(map(int,D))
    for V in [V for V in D if int(V)<top-24*keep]:D.pop(V)
    S['day']=D;o={}
    for a,me,i,least in(('us','us',0,80),('world','opus',4,500)):
        for l in LEAD[1:]:
            R=[]
            for V in sorted(D,key=int):
                c=[D[V].get(m,{}).get(str(l)) for m in(me,'gfs','euro')]
                if int(V)>top-24*5 and all(c) and min(x[i] for x in c)>=least and min(x[i+2] for x in c)>=least/2:R.append([int(V)]+[round(x[i+1],2) for x in c]+[round(x[i+3],2) for x in c])
            if R:o.setdefault(a,{})[str(l)]=R
    return o
def verify(P,S,tab,upto,say=print):
    k=0;TY={V:types(P,*x) for V,x in tab.items()}
    for f in S['pend']:
        for v in list(f['f']):
            V=int(v)
            if V>upto:continue
            b=f['f'].pop(v)
            if V not in tab:continue
            T,Q=P.unpack(b);t,q=tab[V];ld=min(LEAD,key=lambda l:abs(l-(V-f['r'])));k+=1;abs(ld-V+f['r'])<4 and day(P,S,V,f['m'],ld,T-t,Q-q)
            for n,x,y,big in(('T',T,t,25),('P',Q,q,30)):
                d=x-y;ok=np.isfinite(d)&(np.abs(d)<big)
                for w,mk in TY[V].items(): # the casebook: the same misses by kind of weather
                    e=d[ok&mk]
                    if len(e)>=5:c=S.setdefault('type',{}).setdefault(w,{}).setdefault(f['m'],{}).setdefault(n,{});a=c.get(str(ld),[0,0,0]);c[str(ld)]=[round(a[0]*.97+1,3),round(a[1]*.97+float(np.abs(e).mean()),3),round(a[2]*.97+float(e.mean()),3)]
                for g in range(5):
                    e=d[ok&(P.reg==g)]
                    if len(e)<12:continue
                    c=S['sum'].setdefault(f['m'],{}).setdefault(n,{}).setdefault(str(g),{});a=c.get(str(ld),[0,0,0]);c[str(ld)]=[round(a[0]*FADE+1,3),round(a[1]*FADE+float(np.abs(e).mean()),3),round(a[2]*FADE+float(e.mean()),3)]
    S['pend']=[f for f in S['pend'] if f['f']];S['checks']=S.get('checks',0)+k;return k
def table(S): # what the pages read: average miss and average error with its sign, and how many checks stand behind it
    o={'reg':REG,'lead':LEAD,'checks':S.get('checks',0),'since':S.get('since'),'m':{}}
    for m,V in S['sum'].items():
        for n,G in V.items():
            z=lambda f:[[f(G[str(g)][str(l)]) if str(l) in G.get(str(g),{}) else None for l in LEAD] for g in range(5)];o['m'].setdefault(m,{})[n]={'e':z(lambda a:round(a[1]/a[0],2)),'b':z(lambda a:round(a[2]/a[0],2)),'n':z(lambda a:round(a[0],1))}
    return o
def main():
    import obs
    F=W+'out/state.json';s=json.load(open(F));P=Points();old=json.load(open(W+'state.json')).get('score') or {};S={'pend':old.get('pend',[]),'sum':old.get('sum',{}),'checks':old.get('checks',0),'since':old.get('since') or s['ta'],**({'type':old['type']} if old.get('type') else {}),'got':old.get('got',[]),'day':old.get('day') or {}};tab={}
    if os.path.exists(W+'us_mem.json'): # forecasts of the US machine that wait to be checked
        for f in json.load(open(W+'us_mem.json')):
            f.pop('s',None);f.pop('d2',None)
            if f['r'] not in S['got']:S['got']=(S['got']+[f['r']])[-40:];S['pend'].append(f)
    for k,v in s['surf'].items():
        if int(k)%6==0:x=reports(P,obs.unpack(v));tab.update({int(k):x} if np.isfinite(x[0]).sum()>250 else {})
    k=verify(P,S,tab,round(hr(s['ta']))-2);have={(f['m'],f['r']) for f in S['pend']};new=[]
    for m,(r,q) in forecasts(P).items():
        q={int(v):P.pack(*x) for v,x in q.items() if v>hr(s['ta'])-2}
        if q and (m,int(r)) not in have:S['pend'].append({'m':m,'r':int(r),'f':q});new.append(m)
    try:q_=quick(S)
    except Exception as e:q_={};print('NOTE no quick score:',repr(e)[:200])
    s['score']=S;json.dump(s,open(F,'w'),separators=(',',':'));T=table(S);json.dump({**T,'quick':q_,'made':json.load(open(W+'out/meta.json'))['made']},open(W+'out/score.json','w'));print('OK scorecard:',k,'forecasts checked, new:',' '.join(new),'| waiting',len(S['pend']),'(%d KB)'%(len(json.dumps(S))//1024))
    for a in q_:
        for l,R in q_[a].items():
            z=lambda R:np.mean(R,0) if R else None;n,b=[z([x for x in R if R[-1][0]-24*(i+1)<x[0]<=R[-1][0]-24*i]) for i in(0,1)];print('LONG QUICK SCORE',a,int(l)//24,'days ahead: T %.2f against %.2f C, pressure %.2f against %.2f mb'%(n[1],n[2:4].mean(),n[4],n[5:].mean()),'' if b is None else '| day before T %.2f/%.2f, pressure %.2f/%.2f'%(b[1],b[2:4].mean(),b[4],b[5:].mean()))
    for m in T['m']:print('  ',m,'T',T['m'][m].get('T',{}).get('e'),'P',T['m'][m].get('P',{}).get('e'))
if __name__=='__main__':main()
