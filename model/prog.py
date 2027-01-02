"""How far a run is: every minute the scripts write prog_PART.json (which part, which forecast hour, how much is done, when it should be through), and every few minutes it goes to GitHub, branch prog_PART, for the page there.
The page of the artifact gets the same file from the session that looks after the run. start(part) is called once by all.py, rapid.py, stormbox.py; note(...) says what a script is doing when no forecast hour can tell."""
import os,sys,json,time,threading,subprocess
W=os.path.dirname(os.path.abspath(__file__))+'/';F=lambda:W+'prog_%s.json'%S['part'];HF=lambda:W+'hour_%s.txt'%S['part'];S={}
# part: (name, minutes before the forecast, minutes of the forecast, minutes after it, first hour, last hour, hours that a program of that part must cover at least to count as the forecast)
T={'w':(4,24,5,0,24,20),'m':(4,24,5,0,24,20),'e':(4,24,5,0,24,20),'w5':(1,112,4,24,120,40),'m5':(1,118,4,24,120,40),'e5':(1,105,4,24,120,40),'world':(17,105,30,0,168,100),'us':(3,150,8,0,336,60),'ak':(7,22,5,0,48,40),'ak5':(1,36,4,48,120,100),'box':(4,28,4,0,6,5),'sup':(1,24,4,2,4,3)}
def keep(name,o): # what is finished so far, for a run that is started again
    import pickle;pickle.dump(o,open(W+name+'.part','wb'),4);os.replace(W+name+'.part',W+name)
def kept(name):
    import pickle
    try:return pickle.load(open(W+name,'rb')) if os.environ.get('GOON_AFTER') else None
    except Exception:return None
def note(txt,f=None,h=None):S.update(txt=txt);f is not None and S.update(f=f);h is not None and S.update(h=h)
def hour(): # the forecast hour that us.c or core.c has reached: (hour, last hour, width of the grid)
    try:a=open(HF()).read().split();return float(a[0]),float(a[1]),int(a[2]),os.path.getmtime(HF())
    except Exception:return None
def now():
    a,b,c,h0,h1,least=T.get(S['part'],T['w']);t=time.time();el=(t-S['t'])/60;h=S.get('h');q=hour();all_=a+b+c
    if S['part']=='us': # mostly waiting for the days of Rapid and of the world run, so the clock tells how far it is
        d=1
        while d<5 and all(os.path.exists(W+'rday%d_%s.json'%(d+1,x)) for x in'wme'):d+=1
        h=336-(q[1]-q[0]) if q and q[3]>S['t0'] and q[1]>=150 and q[2]>=700 else 24*d;S['h_']=max(h,S.get('h_',0))
        o={'part':'us','s':int(S['t']*1000),'u':int(t*1000),'f':round(min(el/all_,.98),3),'eta':int(max(S['t']+all_*60,t+120)*1000),'n':S.get('n',0),'h':round(S['h_']),'of':336}
        if S.get('end'):o.update(end=S['end'],f=1,eta=int(t*1000))
        return o
    if h is None and q and q[3]>S['t0'] and (q[1]>=least or S['part'] in('w5','m5','e5')) and not(S['part']=='world' and q[2]<1000 and q[1]<167.5) and not(S['part'][:2]=='ak' and q[2]>700):
        x=max(min(q[0],h1),h0);h=x
        if S.get('x')!=x:S['x']=x;S.setdefault('P',[]).append((x,q[3]))
    # the share that is done goes by what these minutes usually are; the end by the pace of this run
    P=[p for p in S.get('P',[]) if p[0]>h0];left=None
    if h is None:f=min(el/max(a,.1),1)*a/all_*.98;left=max(a-el,1)+b+c
    else:
        r=(h-h0)/(h1-h0);f=(a+b*r)/all_;pace=b/(h1-h0)
        if len(P)>=3 and P[-1][0]-P[0][0]>=3:pace=(P[-1][1]-P[0][1])/60/(P[-1][0]-P[0][0])
        left=max(pace*(h1-h)-(t-S['P'][-1][1])/60 if S.get('P') else pace*(h1-h),0)+c
        if r>=1:
            S.setdefault('tend',t);e=(t-S['tend'])/60;f=(a+b+c*min(e/max(c,.1),.97))/all_;left=max(c-e,1)
    if 'f' in S:f=S['f']
    o={'part':S['part'],'s':int(S['t']*1000),'u':int(t*1000),'f':round(float(min(f,.99)),3),'eta':int((t+left*60)*1000),'n':S.get('n',0)}
    if h is not None:o.update(h=round(float(h)),of=h1,v=round(pace,3)) # v: minutes for one hour of forecast
    if h is not None and h>=h1 and S.get('txt') is None:o['txt']='saving'
    if S.get('txt'):o['txt']=S['txt']
    if S.get('end'):o.update(end=S['end'],f=1,eta=int(t*1000))
    return o
def write():
    o=now();json.dump(o,open(F()+'.part','w'),separators=(',',':'));os.replace(F()+'.part',F());return o
def push(): # a place of its own, so that it never stands in the way of the other uses of git
    G=W+'ghp';g=lambda *a,inp=None:subprocess.run(['git','-c','gc.auto=0','-c','user.name=OLF','-c','user.email=noreply@anthropic.com','-c','commit.gpgsign=false','-C',G,*a],input=inp,capture_output=True,text=True,timeout=60,check=True,env={**os.environ,'GIT_TERMINAL_PROMPT':'0'}).stdout.strip()
    if not os.path.isdir(G+'/.git'):os.makedirs(G,exist_ok=True);g('init','-q');g('remote','add','origin',os.environ.get('GHURL','https://github.com/JoshAMS/OpusLearningForecast'))
    b=g('hash-object','-w','--no-filters',F());c=g('commit-tree',g('mktree',inp='100644 blob %s\tprog.json\n'%b),'-m','progress');g('push','-q','--force','origin',c+':refs/heads/prog_'+S['part'])
def loop():
    k=0
    while not S.get('stop'):
        try:
            write()
            if k%4==1 and not os.environ.get('NOHAND') and not S.get('mute'):push()
        except Exception as e:S['err']=S.get('err',0)+1;S['err']>3 and S.update(mute=1)
        k+=1
        for _ in range(60):
            if S.get('stop'):return
            time.sleep(1)
def start(part,t=None,n=0): # t: when the run began, if it was restarted
    import atexit
    S.update(part=part,t=t or time.time(),t0=time.time()-1,n=n);running(part);os.environ.update(PROGF=HF(),CKON='1');os.path.exists(HF()) and os.remove(HF());threading.Thread(target=loop,daemon=True).start();atexit.register(lambda:(over(part),end()))
def running(part): # what to start again when the machine was restarted: read by wait.sh through "prog.py again"
    import __main__
    if os.environ.get('NORUNNING'):return
    log=os.environ.get('LOG') or {'w5':'on.log','m5':'on.log','e5':'on.log','ak5':'on.log','sup':'super.log'}.get(part,'run.log');json.dump({'part':part,'pid':os.getpid(),'cmd':[sys.executable,'-W','ignore',os.path.abspath(__main__.__file__),*sys.argv[1:]],'env':{k:os.environ[k] for k in('PART','AREA') if k in os.environ},'log':log},open(W+'running.json','w'))
def again(): # starts what was under way once more, in the same folder: it goes on as the same run
    try:o=json.load(open(W+'running.json'));A=json.load(open(W+ALIVE(o['part'])))
    except Exception as e:return print('GONE, nothing known to go on with',repr(e)[:80])
    if A.get('done') or A['n']>=2 or time.time()-A['t']>3.3*3600:return print('GONE, not started again (%s)'%('it was through' if A.get('done') else 'twice already' if A['n']>=2 else 'too late'))
    L=W+o['log'];os.path.exists(L) and os.replace(L,L+'.%d'%A['n'])
    subprocess.Popen(o['cmd'],stdout=open(L,'w'),stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True,cwd=W,env={**os.environ,**o['env']});print('The machine was restarted: the run (%s) was started again and goes on from its last kept state.'%o['part'])
ALIVE=lambda part:'alive_%s.json'%part
def end(): # this program is through, well or badly. When the machine is restarted nothing of this happens
    S.update(end=1,stop=1)
    try:write();os.environ.get('NOHAND') or push()
    except Exception:pass
def alive(part,most=2,hours=3.3): # was this run already under way in this folder when the machine was restarted? -> (time it began, how often restarted, time of its clock or None)
    A=W+ALIVE(part);t=time.time();o=None
    try:o=json.load(open(A))
    except Exception:pass
    if o and o['part']==part and not o.get('done') and t-o['t']<hours*3600 and o['n']<most:o['n']+=1;os.environ['GOON_AFTER']='1'
    else:
        o={'part':part,'t':t,'n':0,'now':os.environ.get('NOW') or time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime(t))}
        if os.environ.get('NOWLIVE'):o['now']=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.strptime(os.environ['NOWLIVE'],'%Y%m%d%H%M'))
    json.dump(o,open(A,'w'));return o['t'],o['n'],o['now']
def over(part): # through: a start in the same folder after this is a new run
    try:o=json.load(open(W+ALIVE(part)));o['done']=1;json.dump(o,open(W+ALIVE(part),'w'))
    except Exception:pass
if __name__=='__main__':
    import glob
    if sys.argv[1:]==['again']:again()
    elif sys.argv[1:]==['alive']: # does the program that wrote running.json still work?
        try:o=json.load(open(W+'running.json'));ok=os.path.basename(o['cmd'][3]) in open('/proc/%d/cmdline'%o['pid']).read()
        except Exception:ok=False
        sys.exit(0 if ok else 1)
    else:
        for f in sorted(glob.glob(W+'prog_*.json'),key=os.path.getmtime)[-1:]:print(os.path.basename(f),open(f).read())
