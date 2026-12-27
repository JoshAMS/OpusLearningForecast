"""The hurricane grid: the 6-mile model in a box of about 1,300 miles around a storm, anywhere in the world, for its next 48 hours. The global forecast feeds it at the edges.
run(TS, tracks, states, TH, cache, say) -> {storm id: record}. A record holds, every 3 hours: lat, lon, strongest wind (kt), lowest pressure (mb), and small pictures of rain, wind and pressure."""
import numpy as np,os,sys,importlib.util,base64,cv2,time
W=os.path.dirname(os.path.abspath(__file__))+'/'
def grid(la,lo,name):
    os.environ['BOXC']='%.2f,%.2f'%(la,lo)
    try:sp=importlib.util.spec_from_file_location(name,W+'us.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);m.binary()
    finally:os.environ.pop('BOXC')
    return m
def one(q,T,states,TH,cache,say,hours=48): # q: report; T: {hour: (lat,lon)} of the global forecast
    hs=[h for h in sorted(T) if h<=TH+hours+.1];la=[T[h][0] for h in hs];lo=np.unwrap([T[h][1] for h in hs],period=360);c=((max(la)+min(la))/2,(lo.max()+lo.min())/2);m=grid(c[0],(c[1]+180)%360-180,'us_'+q['id']);t=time.time()
    f=m.run(states,TH,{},hours=hours,balloons=None,warm=0,cache=cache+'/box',log=lambda *a:None,nudge=False);H=f['hours'];R=[];P=[];sp=np.hypot(f['U10'],f['V10']);y0=x0=None
    from scipy.ndimage import gaussian_filter
    for n,h in enumerate(H):
        if h%3:continue
        k=min(hs,key=lambda a:abs(a-TH-h));y,x=m.ll2ij(*T[k]);
        if y0 is not None:y,x=(y+2*y0)/3,(x+2*x0)/3
        s=gaussian_filter(f['SLP'][n],1.2);j,i=np.ogrid[:m.NY,:m.NX];r=np.hypot(j-y,i-x);g=np.where(r<(26 if y0 is None else 18),s+(r/14)**2*.6,9e9);y0,x0=[float(v) for v in np.unravel_index(g.argmin(),g.shape)];r=np.hypot(j-y0,i-x0);inn=r<32;e=min(y0,x0,m.NY-1-y0,m.NX-1-x0)
        jj,ii=int(y0),int(x0);R.append([int(h),round(float(m.LA[jj,ii]),2),round(float((m.LO[jj,ii]+180)%360-180),2),round(float(sp[n][inn].max())*1.944),round(float(f['SLP'][n][r<8].min())),round(float(r.flat[np.where(inn,sp[n],0).argmax()])*m.DX/1609)])
        if e<14:break # too near the edge of the box
        a=lambda z,q_:'data:image/jpeg;base64,'+base64.b64encode(cv2.imencode('.jpg',np.clip(np.rint(z),0,255).astype(np.uint8),[cv2.IMWRITE_JPEG_QUALITY,q_])[1]).decode()
        rr=np.maximum(f['rain'][n]-f['rain'][max(n-3,0)],0)/3 if n else f['rain'][0]*0;P.append({'r':a(np.where(rr>.036,np.maximum(8,255*np.log(np.maximum(rr,.036)/.036)/np.log(3000)),0),62),'w':a(sp[n]*3,68),'p':a((f['SLP'][n]-900)*2,78)})
    say('storm box %s: %.0f s%s |'%(q['id'],time.time()-t,' stopped' if f['stopped'] else ''),' '.join('%dh %d kt %d mb'%(a[0],a[3],a[4]) for a in R if a[0]%12==0))
    return {'id':q['id'],'c':[round(float(c[0]),2),round(float((c[1]+180)%360-180),2)],'n':m.NX,'dx':m.DX,'g':{'n':float(m._n),'F':float(m._F),'r0':float(m._r0)},'track':R,'pic':P,'land':'data:image/png;base64,'+base64.b64encode(cv2.imencode('.png',((f['land']>.5)*255).astype(np.uint8))[1]).decode()}
def run(TS,T,states,TH,cache,say=print,most=2,least=15.):
    near=lambda q:0 if (0<q['la']<45 and -105<q['lo']<-35) or (10<q['la']<30 and -165<q['lo']<-150) else 1 # storms that may matter to the US first, then the strongest
    o={}
    for q in sorted([q for q in TS if q['v']>=least and q['id'] in T],key=lambda q:(near(q),-q['v']))[:most]:
        try:o[q['id']]=one(q,T[q['id']],states,TH,cache,say)
        except Exception as e:say('NOTE storm box %s: %s'%(q['id'],repr(e)[:200]))
    return o
