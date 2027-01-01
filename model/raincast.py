"""The rain that was just measured goes on into the first hours of the forecast of OLF-Rapid. Radar and gauges say where it rains now; for an hour or three that, carried on, is better than any run.
Half of it is carried on with the movement of the rain of the last three hours, half stays where it is (rain on slopes does not move). It counts nine tenths in the first hour and fades with a time
scale of three hours; where no radar looks, and where the carried map would come from there, the run alone counts.
Tried on all 13 runs of 1 Jan 2027 (03 to 15 UTC), 12-mile blocks, California: typical miss of an hour's rain at 1, 2-3, 4-6 hours .72 .84 1.09 -> .54 .71 .98 mm (HRRR .50 .82 1.11), in the East .013 .014 .022 -> .010 .012 .020. Measurements only."""
import numpy as np,os
from scipy.ndimage import gaussian_filter as G,map_coordinates
K=4;W0=.9;TAU=3.;LAST=9
def blocks(a):h,w=a.shape[0]//K*K,a.shape[1]//K*K;return a[:h,:w].reshape(h//K,K,w//K,K).mean((1,3))
def motion(a,b): # from two hourly maps (blocks of 12 miles): cells an hour, smooth
    import cv2
    f=lambda p:np.clip(G(np.log1p(np.maximum(p,0)*10),1)*50,0,255).astype(np.uint8);A,B=f(a),f(b);o=cv2.DISOpticalFlow_create(cv2.DISOPTICAL_FLOW_PRESET_MEDIUM);o.setFinestScale(0);v=o.calc(A,B,None);w=(np.minimum(A,B)>20)*(np.hypot(v[...,0],v[...,1])<8)*1.;e=.003
    return np.stack([(G(v[...,q]*w,10)+e*(v[...,q]*w).sum()/max(w.sum(),1))/(G(w,10)+e) for q in(0,1)],-1)
def carry(f,V,h):J,I=np.mgrid[:f.shape[0],:f.shape[1]].astype(np.float32);return map_coordinates(f,[J-V[...,1]*h,I-V[...,0]*h],order=1,cval=0)
def ahead(R,T,log=print): # R: {hour: map, -1 unknown} -> {lead: (rain of that hour, weight)}
    import cv2
    if any(h not in R for h in(T,T-1,T-2)):return {}
    b=[blocks(np.maximum(R[h],0)) for h in(T-2,T-1,T)];V=(motion(b[0],b[1])+2*motion(b[1],b[2]))/3;sh=R[T].shape;V=np.stack([cv2.resize(V[...,q].astype(np.float32),(sh[1],sh[0]),interpolation=cv2.INTER_LINEAR) for q in(0,1)],-1)*K
    r=np.maximum(R[T],0).astype(np.float32);ok=(R[T]>=0).astype(np.float32);wet=r>.2;log('rain carried on: moves %.0f mph (typical), from %.0f %% of the area'%(np.median(np.hypot(V[...,0],V[...,1])[wet])*3 if wet.any() else 0,100*ok.mean()));o={}
    for l in range(1,LAST+1):o[l]=.5*G(carry(r,V,l),l*K*.25)+.5*G(r,l*K*.25),np.clip(W0*np.exp(-(l-1)/TAU)*np.minimum(G(carry(ok,V,l),2),ok),0,1)
    return o
def blend(rain,R,T,snow=None,t2=None,log=print): # rain: [hour from the start, row, column] sums; snow the same -> both with the measured rain in them
    A=ahead(R,T,log)
    if not A:log('NOTE rain not carried on: a measured hour is missing');return rain,snow
    o=rain.copy();s=None if snow is None else snow.copy();txt=[]
    for i in range(1,len(rain)):
        x=np.maximum(rain[i]-rain[i-1],0);y=x
        if i in A:e,w=A[i];y=w*e+(1-w)*x;y=np.where(y<.02,0,y);txt.append('%.2f>%.2f'%(x.mean(),y.mean())) if i<7 else 0
        o[i]=o[i-1]+y
        if s is not None: # as much of it is snow as the run says, and by the temperature where the run has nothing
            d=np.maximum(snow[i]-snow[i-1],0);f=np.where(x>.05,np.clip(d/np.maximum(x,.05),0,1),np.clip((1.5-t2[i])/2,0,1) if t2 is not None else 0);s[i]=s[i-1]+(y*f if i in A else d)
    log('rain of the first hours, run > with what was measured (mm): '+' '.join(txt));return o,s
