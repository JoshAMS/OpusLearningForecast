"""The runs also on GitHub: branch "runs" of the user's repository holds the same as the page's database and the maps beside the page, as plain files, with a copy of the page that reads them.
python3 github.py PART (world, us, long, alaska, w, m, e), after "writes": sends the files that "writes" listed. What is deleted here is deleted there too.
Nothing is downloaded but names; the branch keeps one commit, so that files that were deleted do not go on taking up room."""
import json,os,re,subprocess,sys,time,random,datetime as dt
W=os.path.dirname(os.path.abspath(__file__))+'/';URL=os.environ.get('GHURL','https://github.com/JoshAMS/OpusLearningForecast');BR='runs';G=os.environ.get('GHDIR',W+'gh');note_=lambda c:W+'out/gh_%s.json'%c # each kind of "writes" has a list of its own: the US machine lists two runs before it sends them
SEEN_={'set':{},'rm':[]}
def tee(*a,**k): # stands in for print while "writes" lists its files, and notes them down
    print(*a,**k);t=' '.join(str(x) for x in a)
    try:
        if t.startswith('PAGE FILES'):
            m=re.match(r'PAGE FILES files: (\[.*\]) remove: (\[.*\])$',t);SEEN_['set'].update({x['as']:x['path'] for x in json.loads(m[1]) if not x['as'].startswith('old/x_')});SEEN_['rm']+=json.loads(m[2])
        elif re.match(r'(CALL \d+|LAST CALL|THEN)',t) and '[' in t:
            for x in json.loads(t[t.index('['):]):
                p='data/'+x['path']+'.json'
                if x['op']=='set':SEEN_['set'][p]=x['file_path']
                elif x['op']=='delete':SEEN_['rm'].append(p)
        else:return
        json.dump(SEEN_,open(note_(sys.argv[1]),'w'))
    except Exception as e:print('NOTE not noted for GitHub:',repr(e)[:120])
def start(): # an empty copy that knows where the files are
    if not os.path.isdir(G+'/.git'):
        os.makedirs(G,exist_ok=True);git('init','-q');git('remote','add','origin',URL);git('config','remote.origin.promisor','true');git('config','remote.origin.partialclonefilter','blob:none');git('config','user.name','OLF');git('config','user.email','noreply@anthropic.com')
def one(name,to,branch=BR): # one file of the branch with the runs, or of another
    start();git('fetch','-q','--depth','1','--filter=blob:none','origin','+refs/heads/%s:refs/remotes/origin/%s'%(branch,branch),t=90);t=git('cat-file','blob','refs/remotes/origin/%s:%s'%(branch,name),t=90);open(to,'w').write(t);return len(t)
def put(name,file,branch): # one file on a branch of its own, one commit that is replaced
    start();b=git('hash-object','-w','--no-filters',os.path.abspath(file));t=git('mktree',inp='100644 blob %s\t%s\n'%(b,name));c=git('commit-tree',t,'-m',name+' '+dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M UTC'));git('push','-q','--force','origin','%s:refs/heads/%s'%(c,branch));return c
def git(*a,inp=None,t=600,env=None):
    for i in range(3): # no clean-up by git itself in the background: it rewrote .git/shallow while a fetch was reading it (1 Jan 2027). A fetch is tried again
        r=subprocess.run(['git','-c','gc.auto=0','-c','maintenance.auto=false','-C',G,*a],input=inp,capture_output=True,text=True,timeout=t,env={**os.environ,'GIT_TERMINAL_PROMPT':'0',**(env or {})})
        if not r.returncode or a[0]!='fetch':break
        if i<2:time.sleep(3)
    if r.returncode:raise RuntimeError('git %s: %s'%(a[0],r.stderr.strip()[-300:]))
    return r.stdout.strip()
RDAYS=3 # OLF-Rapid's maps stay here this long (also when the page drops them: until 2 Jan 2027 they were deleted here at the same moment), the hourly runs and the 48-hour ones; on the page of the artifact only the last twelve hours, there is no room for more
young=lambda i:time.time()-int(re.search(r'_(\d{9,11})',i)[1])<RDAYS*86400
def rarch(names,rd): # the list of all Rapid runs whose maps are still here, for the page on GitHub: {strip: runs}
    old=rd('data/us/rarch.json') or {};S=set(names);o={}
    for a in'wme':
        for q in('','2'):
            H={}
            for h in ((rd('data/us/rmeta%s_%s.json'%(q,a)) or {}).get('hist') or [])+(old.get(a+q) or []):
                if h.get('id') and young(h['id']) and h['t0'] not in H and all('data/arch/%s_%d.json'%(h['id'],i) in S for i in range(h['parts'])):H[h['t0']]={k:h[k] for k in('id','t0','made','parts','to') if k in h}
            o[a+q]=sorted(H.values(),key=lambda h:h['t0'],reverse=True)
    return o
def prune(names,rd): # files of runs that the lists no longer name. rd: reads one record
    ok=set();L=lambda p,k:(rd('data/'+p+'.json') or {}).get(k) or []
    R,LR,S,U=L('core/runs','runs'),L('core/lruns','runs'),L('core/lruns','seen'),L('us/uruns','runs');sn=rd('data/us/snd.json') or {}
    for X,a,b in((R,'','old/run_%s.json'),(LR,'L','old/L_%s.json')):ok|={n for r in X for n in ([b%r['id']] if r.get('f') else ['data/arch/%s%s_%d.json'%(a,r['id'],i) for i in range(r['parts'])])} # a run that is only looked back at is one file beside the page (f), older ones lie in pieces
    ok|={'data/arch/S'+v[:13].translate(str.maketrans('','','-T'))+'.json' for v in S};ok|={'old/us_%s.json'%u['id'] for u in U}|{'old/r_%s.json'%u['id'] for u in U if u.get('r')}
    A=L('us/ak','runs');ok|={'old/ak_%s.json'%x['id'] for x in A}
    for q in(sn,sn.get('prev') or {}):ok|={'data/arch/P%s_%d.json'%(q['id'],i) for i in range(q['hours'])} if q.get('id') else set()
    ok|={'data/arch/%s_%d.json'%(h['id'],i) for a in'wme' for q in('','2') for h in L('us/rmeta%s_%s'%(q,a),'hist') for i in range(h['parts'])} # Rapid's runs of the last hours
    ok|={n for n in names if re.match(r'data/arch/R[wme]2?_\d{9,11}_\d+\.json$',n) and young(n)}
    have=lambda n:n not in ok and bool(L('us/rmeta'+('2' if n[12:13]=='2' else '')+'_'+n[11:12],'hist')) if n.startswith('data/arch/R') else R if re.match(r'data/arch/\d',n) else LR if n.startswith('data/arch/L') else S if n.startswith('data/arch/S') else sn if n.startswith('data/arch/P') else A if n.startswith('old/ak_') else R if n.startswith('old/run_') else LR if n.startswith('old/L_') else U
    return [n for n in names if re.match(r'(data/arch/|old/)',n) and n not in ok and have(n)]
def readme(rd,names,rap):
    E=lambda s:(dt.datetime.strptime(s[:19],'%Y-%m-%dT%H:%M:%S')).replace(tzinfo=dt.timezone.utc)
    try:
        from zoneinfo import ZoneInfo;Z=ZoneInfo('America/New_York');n=lambda s:E(s).astimezone(Z).strftime('%a %b %-d, %-I:%M %p ET')
        n('2026-01-01T00:00:00')
    except Exception:n=lambda s:E(s).strftime('%a %b %-d, %H:%M UTC')
    R=(rd('data/core/runs.json') or {}).get('runs') or [];L={r['id'] for r in (rd('data/core/lruns.json') or {}).get('runs') or []};U=(rd('data/us/uruns.json') or {}).get('runs') or [];near=lambda r,X:next((x for x in X if abs((E(x['made'])-E(r['made'])).total_seconds())<900),None);LR=(rd('data/core/lruns.json') or {}).get('runs') or []
    T=['# OLF runs','','The forecasts of OpusLearningForecast, saved by the runs themselves. The newest long run was made **%s**%s.'%(n(max(r['made'] for r in R)) if R else '?','; OLF-Rapid last ran for **%s**'%n(max(rap)) if rap else ''),'','To see them as maps, open `index.html` of this branch through a web server (GitHub Pages, or `python3 -m http.server` in a downloaded copy), then choose a run above the map.','','| Run made | Five days, world | US maps in detail | Two weeks |','|---|---|---|---|']
    for r in sorted(R,key=lambda r:r['made'],reverse=True):
        u,l=near(r,U),near(r,LR);T.append('| %s | [files](%s) | %s | %s |'%(n(r['made']),('old/run_%s.json' if r.get('f') else 'data/arch/%s_0.json')%r['id'],('[6 miles](old/us_%s.json)'%u['id']+(', [3 miles](old/r_%s.json)'%u['id'] if u.get('r') else '')) if u else '',('[files](%s)'%(('old/L_%s.json' if l.get('f') else 'data/arch/L%s_0.json')%l['id'])) if l else ''))
    return '\n'.join(T+['','Runs that are deleted from the page are deleted here too, only the maps of OLF-Rapid stay longer here: every run for 3 days, listed in `data/us/rarch.json`. This branch always holds one commit with everything that is kept; the code is on the branch `main`.',''])
def send(sets,rm=(),what='',tries=8,models=None,daily=None): # sets: {name there: file here}
    start()
    for k in range(tries):
        old=''
        if git('ls-remote','origin','refs/heads/'+BR):git('fetch','-q','--depth','1','--filter=blob:none','origin','+refs/heads/%s:refs/remotes/origin/%s'%(BR,BR));old=git('rev-parse','refs/remotes/origin/'+BR)
        ix={'GIT_INDEX_FILE':G+'/.git/olf_index'}
        if os.path.exists(ix['GIT_INDEX_FILE']):os.remove(ix['GIT_INDEX_FILE'])
        if old:git('read-tree',old,env=ix)
        B={};add=lambda n,sha:git('update-index','--add','--cacheinfo','100644,%s,%s'%(sha,n),env=ix);S=dict(sets);was={}
        def rd(n):
            try:return json.loads(open(S[n]).read() if n in S else git('cat-file','blob',old+':'+n)) if n in S or old else None
            except Exception:return None
        was=(rd('data/index.json') or {}).get('_') or {};day=dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d')
        for tag,F in(('models',models or {}),('daily',daily or {})): # big files that need not come six times a day
            for n,f in F.items():
                if os.path.exists(f) and was.get(n)!=day:S[n]=f;was[n]=day
        shas=git('hash-object','-w','--no-filters','--stdin-paths',inp='\n'.join(os.path.abspath(f) for f in S.values())+'\n').split() if S else []
        git('update-index','--add','--index-info',inp=''.join('100644 %s\t%s\n'%(h,n) for n,h in zip(S,shas)),env=ix) if S else None
        gone=lambda L:git('update-index','--force-remove','--stdin',inp='\n'.join(L)+'\n',env=ix) if L else None;ls=lambda:git('ls-files',env=ix).split('\n')
        names=ls();dead={n for n in set(rm)&set(names)-set(S) if not(re.match(r'data/arch/R[wme]2?_\d{9,11}_\d+\.json$',n) and young(n))};dead|=set(prune([n for n in names if n not in dead],rd));gone(sorted(dead));names=[n for n in names if n not in dead]
        xr=json.dumps(rarch(names,rd),separators=(',',':'));names=sorted({*names,'data/us/rarch.json'});I={}
        for n in names:
            m=re.match(r'data/(\w+)/(\w+)\.json$',n)
            if m:I.setdefault(m[1],[]).append(m[2])
        rap=[(rd('data/us/rmeta_%s.json'%a) or {}).get('t0') for a in'wme'];rap=[x for x in rap if x]
        for n,t in(('data/index.json',json.dumps({**I,'_':was},separators=(',',':'))),('README.md',readme(rd,names,rap)),('data/us/rarch.json',xr),('.nojekyll','')):add(n,git('hash-object','-w','--stdin',inp=t))
        tree=git('write-tree','--missing-ok',env=ix);c=git('commit-tree',tree,'-m','OLF %s, %s UTC'%(what or 'runs',dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M')))
        try:git('push','-q','--force-with-lease=refs/heads/%s:%s'%(BR,old),'origin','%s:refs/heads/%s'%(c,BR));print('DONE GitHub: %d files sent, %d deleted, %d there now'%(len(S),len(dead),len(names)));return c
        except RuntimeError as e:
            if k==tries-1:raise
            print('again:',str(e)[-160:]);time.sleep(random.uniform(2,9))
AR='archive';ADAYS=32
def full(P): # everything that a run gave, in full: {name there: file here}
    m=json.load(open(W+'out/'+{'world':'meta.json','long':'longmeta.json','us':'us.json','alaska':'ak.json'}[P]));made=m['made'];t=made[:13].replace('-','').replace('T','_');D='full/%s/'%t;O={};j=lambda n,k:''.join(json.load(open(W+'out/%s%d.json'%(n,i)))['s'] for i in range(k))
    def put(n,text):f=W+'out/full_'+n;open(f,'w').write(text);O[D+n]=f
    if P=='world':put('world.json',j('part',m['parts']))
    elif P=='us':put('us.json',open(W+'out/us.json').read())
    elif P=='alaska':put('alaska.json',open(W+'out/ak.json').read())
    else:put('twoweeks.json',j('long',m['parts']));put('twoweeks_maps.json',j('longmap',m['mparts']))
    return O
def archive(P,tries=8): # the full runs of the last month, on a branch of their own: too much for the website, and the page does not need them. Made for learning from them later
    S=full(P);L=None
    if P=='long': # what the last month of full runs teaches about 1 to 14 days ahead
        try:
            import archlearn;L=archlearn.learn()
            if L:json.dump(L,open(W+'out/learned.json','w'));S['learned.json']=W+'out/learned.json'
        except Exception as e:print('NOTE nothing learned from the archive:',repr(e)[:200])
    for k in range(tries):
        old='';ref='refs/remotes/origin/'+AR;ix={'GIT_INDEX_FILE':G+'/.git/olf_index_a'}
        if git('ls-remote','origin','refs/heads/'+AR):git('fetch','-q','--depth','1','--filter=blob:none','origin','+refs/heads/%s:%s'%(AR,ref));old=git('rev-parse',ref)
        if os.path.exists(ix['GIT_INDEX_FILE']):os.remove(ix['GIT_INDEX_FILE'])
        if old:git('read-tree',old,env=ix)
        sh=git('hash-object','-w','--no-filters','--stdin-paths',inp='\n'.join(os.path.abspath(f) for f in S.values())+'\n').split();git('update-index','--add','--index-info',inp=''.join('100644 %s\t%s\n'%(h,n) for n,h in zip(S,sh)),env=ix)
        N=[n for n in git('ls-files',env=ix).split('\n') if n.startswith('full/')];cut=(dt.datetime.now(dt.timezone.utc)-dt.timedelta(days=ADAYS)).strftime('%Y%m%d_%H');dead=[n for n in N if n.split('/')[1]<cut]
        if dead:git('update-index','--force-remove','--stdin',inp='\n'.join(dead)+'\n',env=ix);N=[n for n in N if n not in dead]
        R=sorted({n.split('/')[1] for n in N},reverse=True);t=['# Full OLF runs','','Every long run of OLF in full, kept for %d days so that the model can be checked against what really happened and learn from it. Folders are named after the hour (UTC) a run was made.'%ADAYS,'','`world.json` five days, `us.json` 48 hours over the United States, `alaska.json` 48 hours over Alaska, `twoweeks.json` and `twoweeks_maps.json` the two weeks.','','%d runs, the newest %s UTC, the oldest %s UTC:'%(len(R),R[0].replace('_',' ')+':00',R[-1].replace('_',' ')+':00'),'']+['- [%s:00](full/%s): %s'%(r.replace('_',' '),r,', '.join(n.split('/')[2][:-5].replace('_',' ') for n in N if n.split('/')[1]==r)) for r in R]
        try:
            import archlearn;t+=archlearn.text(L or (json.loads(git('cat-file','blob',old+':learned.json')) if 'learned.json' in git('ls-files',env=ix).split('\n') else None))
        except Exception as e:print('NOTE no table of the checks:',repr(e)[:120])
        git('update-index','--add','--cacheinfo','100644,%s,README.md'%git('hash-object','-w','--stdin',inp='\n'.join(t)+'\n'),env=ix);c=git('commit-tree',git('write-tree','--missing-ok',env=ix),'-m','OLF full %s run %s UTC'%(P,dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M')))
        try:git('push','-q','--force-with-lease=refs/heads/%s:%s'%(AR,old),'origin','%s:refs/heads/%s'%(c,AR));print('DONE full run kept: %d files, %d runs there, %d files let go'%(len(S),len(R),len(dead)));return c
        except RuntimeError as e:
            if k==tries-1:raise
            time.sleep(random.uniform(2,9))
LB='reports' # a library of measured weather, for tests on past days: nothing in it is ever deleted by a run
LREAD="""# Measured weather, day by day

What stations measured, kept by the runs of OpusLearningForecast to test changes of the model on past days. Days are UTC.

* `stations/YYYY-MM-DD.xz`: about 3,400 airport stations in and around the United States, every hour (from NOAA's public observation files).
* `page/YYYY-MM-DD.xz`: the hourly reports and radar pictures that were on the forecast page, one JSON record a line.
* `forecasts/rapid`: what every OLF-Rapid run said at these stations (temperature, dew point, wind, pressure, rain, snow, cloud, warmth of the ground and a mile up, and what learned corrections added), one record for each strip, named after the day the run started. `atstations.unpack(record)` opens one.
* `forecasts/world`, `forecasts/twoweeks`: the long runs at 860 places of the world.
* `storms`: the storm boxes. `said` what each box forecast, `seen` what the radar network then saw on the same grid (`stormcheck.unpk` opens both), `checks` the comparison hour by hour, `full` boxes with strong storms with every detail, `reports` the storm reports of the Storm Prediction Center and whether a box was running there, `picks` what each hour chose and why (quiet hours too), `where` strong storms of the whole country hour by hour, in a box or not.
* `checks`: for each day the misses of OLF-Rapid, sorted by region, part of the day, hours ahead and situation (calm, windy, ridge, valley, snow, clear, cloudy, inversion, wet). `atstations.load`, `atstations.patterns`.

Both are xz files. To read them in Python: `from library import stations, page`, then `stations('2026-12-28')` gives {hour: table} with the columns lat, lon, height (m), temperature, dew point (C), wind to the east and north (m/s), sea-level pressure, altimeter (mb), rain in the hour before (mm), weather code, minutes from the hour; missing values are nan.
"""
LPY="""import lzma,json,numpy as np
SC=np.array([100,100,1,10,10,10,10,10,10,10,1,1])
def stations(day,folder='stations'):return unpack_stations(open('%s/%s.xz'%(folder,day),'rb').read())
def unpack_stations(b):
    b=lzma.decompress(b);n=int.from_bytes(b[:4],'little');H=json.loads(b[4:4+n]);p=4+n;o={}
    for h,k in H:a=np.frombuffer(b,'<i2',12*k,p).reshape(12,k).T.astype(float);p+=24*k;o[h]=np.where(a==-32768,np.nan,a/SC)
    return o
def page(day,folder='page'):return [json.loads(l) for l in lzma.open('%s/%s.xz'%(folder,day),'rt')]
"""
def pack_stations(T): # {hour of the day: table as metar.fetch gives it} -> bytes
    import lzma,numpy as np
    SC=np.array([100,100,1,10,10,10,10,10,10,10,1,1]);H=json.dumps([[int(h),len(T[h])] for h in sorted(T)]).encode();b=len(H).to_bytes(4,'little')+H
    for h in sorted(T):a=np.asarray(T[h],float)*SC;b+=np.where(np.isfinite(a),np.clip(np.rint(np.nan_to_num(a)),-32767,32767),-32768).astype('<i2').T.tobytes()
    return lzma.compress(b,preset=9)
def library(rows=(),tables=None,more=None,tries=8,raw=None): # adds to the library. rows: records of the page's reports {id, data}; tables: {day: {hour: table}}; more: {folder: [records with an id that starts with YYYYMMDD]}; raw: {name: bytes}. -> ids of the page's reports that are safely there now
    import lzma
    start();D={};put=lambda F,r:D.setdefault('%s/%s-%s-%s.xz'%(F,r['id'][:4],r['id'][4:6],r['id'][6:8]),{}).__setitem__(r['id'],r)
    for r in rows:put('page',{'id':r['id'],**r['data']})
    for F,L in (more or {}).items():
        for r in L:put(F if '/' in F else 'forecasts/'+F,r)
    R='refs/remotes/origin/'+LB;lines=lambda b:{x['id']:x for x in map(json.loads,lzma.decompress(b).decode().splitlines())}
    for k in range(tries):
        old=libref()
        ix={'GIT_INDEX_FILE':G+'/.git/olf_lib'}
        if os.path.exists(ix['GIT_INDEX_FILE']):os.remove(ix['GIT_INDEX_FILE'])
        if old:git('read-tree',old,env=ix)
        had=set(git('ls-files',env=ix).split()) if old else set();new={}
        for n,q in D.items():
            if n in had:
                b=libget(n)
                if not b:raise RuntimeError('a day of the library could not be read: '+n)
                was=lines(b)
                if all(i in was and (was[i]==q[i] or n.startswith('page/')) for i in q):continue
                q={**was,**q} if not n.startswith('page/') else {**q,**was}
            new[n]=lzma.compress('\n'.join(json.dumps(q[i],separators=(',',':')) for i in sorted(q)).encode(),preset=9)
        for d,T in (tables or {}).items():
            n='stations/%s.xz'%d
            if n not in had:new[n]=pack_stations(T)
        new.update({n:b for n,b in (raw or {}).items() if b})
        if new:
            new.update({'README.md':LREAD.encode(),'library.py':LPY.encode()})
            
            for n in('atstations.py','stormcheck.py'):
                if os.path.exists(W+n):new[n]=open(W+n,'rb').read()
            for n,b in new.items():f=G+'/.git/olf_one';open(f,'wb').write(b);git('update-index','--add','--cacheinfo','100644,%s,%s'%(git('hash-object','-w','--no-filters',f),n),env=ix)
            names=set(git('ls-files',env=ix).split());assert had<=names,'the library would lose files'
            c=git('commit-tree',git('write-tree','--missing-ok',env=ix),'-m','Measured weather and what OLF said, up to '+max(re.search(r'\d{4}-\d\d-\d\d',n)[0] for n in names if n.endswith('.xz')))
            try:git('push','-q','--force-with-lease=refs/heads/%s:%s'%(LB,old),'origin','%s:refs/heads/%s'%(c,LB))
            except RuntimeError as e:
                if k==tries-1:raise
                time.sleep(random.uniform(2,10));continue
        safe=set()
        if rows:
            libref()
            for n in D:
                if n.startswith('page/'):b=libget(n);safe|=set(lines(b)) if b else set()
        A_=had|set(new);print('LIBRARY %d files written; days there: %s'%(len([n for n in new if n.endswith('.xz')]),', '.join('%s %d'%(F,sum(n.startswith(F+'/') for n in A_)) for F in('stations','page','forecasts/rapid','forecasts/world','forecasts/twoweeks','checks','storms/checks'))));return safe
def libref(): # the newest state of the library, names only
    if not git('ls-remote','origin','refs/heads/'+LB):return ''
    git('fetch','-q','--depth','1','--filter=blob:none','origin','+refs/heads/%s:refs/remotes/origin/%s'%(LB,LB));return git('rev-parse','refs/remotes/origin/'+LB)
def libget(n):return subprocess.run(['git','-C',G,'cat-file','blob','refs/remotes/origin/%s:%s'%(LB,n)],capture_output=True,timeout=120).stdout
def days(): # the full station tables of yesterday and the day before, if the library lacks them (NOAA keeps them for a few days only), and the check of what Rapid had said for them
    import metar,lzma
    start();H0=dt.datetime(1970,1,1);have=set(git('ls-tree','-r','--name-only',libref()).split()) if libref() else set();T={};now=dt.datetime.now(dt.timezone.utc).replace(tzinfo=None);Y=[dt.datetime(now.year,now.month,now.day)-dt.timedelta(days=b) for b in(1,2)];N=lambda d:d.strftime('%Y-%m-%d')
    for b,d in enumerate(Y):
        if 'stations/%s.xz'%N(d) in have:continue
        h=int((d-H0).total_seconds()//3600);M=metar.fetch(h,h+23,W+'dl/metar')
        for _ in range(3):
            for k in range(h,h+24):
                if k not in M:M.update(metar.fetch(k,k,W+'dl/metar'))
        if len(M)>=(20 if b==0 else 6):T[N(d)]={k-h:v for k,v in M.items()}
    if T:library((),T)
    import atstations as at;ns={};exec(LPY.split('def page')[0],ns);have=set(git('ls-tree','-r','--name-only',libref()).split());raw={}
    for d in Y:
        n='checks/%s.xz'%N(d)
        if n in have or 'stations/%s.xz'%N(d) not in have:continue
        R=[x for b in range(6) for m in['forecasts/rapid/%s.xz'%N(d-dt.timedelta(days=b))] if m in have for x in map(json.loads,lzma.decompress(libget(m)).decode().splitlines())]
        if not R:continue
        S,u=at.day(N(d),ns['unpack_stations'](libget('stations/%s.xz'%N(d))),R);print('CHECK of %s: %d hours of forecasts against the stations'%(N(d),u))
        if u:raw[n]=at.save(S)
    if raw:library(raw=raw)
    C=sorted(n for n in have|set(raw) if n.startswith('checks/'))[-60:];D=[at.load(raw.get(n) or libget(n)) for n in C]
    if len(D)>=3:
        for t in at.patterns(D):print('PATTERN',t)
def main():
    P=sys.argv[1];x=json.load(open(note_({'us':'uswrites','long':'longwrites','alaska':'akwrites'}.get(P,'writes'))));S={n:f for n,f in x['set'].items() if os.path.exists(f)}
    for n in {'us':['us_mem.json'],'alaska':['ak_hand.json','ak_twin.json'],'long':['long_mem.json'],'w':['rmem_w.json'],'m':['rmem_m.json'],'e':['rmem_e.json']}.get(P,[]):
        if os.path.exists(W+'out/'+n):S['learned/'+n]=W+'out/'+n
    try:send(S,x['rm'],{'world':'world run','us':'US run','long':'two-week run','alaska':'Alaska run','box':'storm box','super':'super storm box'}.get(P,'Rapid '+P),models=None,daily={'learned/state.json':W+'out/state.json'} if P=='world' else None)
    except Exception as e:print('NOTE GitHub did not take the run:',repr(e)[:400])
if __name__=='__main__':
    main()
    if sys.argv[1] in('world','us','long','alaska'):
        try:archive(sys.argv[1])
        except Exception as e:print('NOTE the full run was not kept on GitHub:',repr(e)[:300])
    if sys.argv[1] in('w','m','e','world','long'):
        try:
            import atstations;q=atstations.records(sys.argv[1],W)
            if any(q.values()):library(more=q)
        except Exception as e:print('NOTE station forecasts not put into the library:',repr(e)[:300])
    if sys.argv[1] in('box','super'):
        try:
            import stormcheck;q=stormcheck.keep(W,sys.argv[1])
            if q:library(raw=q,more={'storms/picks':stormcheck.picked(W)} if sys.argv[1]=='box' else None)
        except Exception as e:print('NOTE the storm box was not put into the library:',repr(e)[:300])
    if sys.argv[1]=='world':
        try:days()
        except Exception as e:print('NOTE the library of measured weather got nothing new:',repr(e)[:300])
        try: # the storm boxes afterwards
            import stormcheck as sc,lzma;sc.verify(sys.modules['__main__'],W);sc.missed(sys.modules['__main__'],W);sc.reports(sys.modules['__main__'],W);C=[json.loads(l) for n in sorted(x for x in git('ls-tree','-r','--name-only',libref()).split() if x.startswith('storms/checks/'))[-45:] for l in lzma.decompress(libget(n)).decode().splitlines()]
            if len(C)>=5:[print('STORMS',t) for t in sc.summary(C)]
        except Exception as e:print('NOTE storm boxes not checked:',repr(e)[:300])
