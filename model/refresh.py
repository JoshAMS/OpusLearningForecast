def systems(P,el):
    """highs and lows per frame: [type, lat, lon, pressure, size km, prominence, id kept from frame to frame]"""
    import numpy as np,cv2
    H,W=360,720
    RAD=np.pi/180;la=90-(np.arange(H)+.5)*.5;lo=-180+(np.arange(W)+.5)*.5
    def sm(a,s): 
        p=np.concatenate([a[:,-40:],a,a[:,:40]],1);return cv2.GaussianBlur(p,(0,0),s,borderType=cv2.BORDER_REPLICATE)[:,40:-40]
    def dist(a,b,A,B): return 6371*np.arccos(np.clip(np.sin(a*RAD)*np.sin(A*RAD)+np.cos(a*RAD)*np.cos(A*RAD)*np.cos((b-B)*RAD),-1,1))
    LA,LO=np.meshgrid(la,lo,indexing='ij');memo={}
    def row(j):# distance of every cell from the cell in row j, column 0
        if j not in memo:memo[j]=dist(la[j],lo[0],LA,LO).astype(np.float32)
        return memo[j]
    def find(p,el):
        q=sm(p.astype(np.float32),1.6);out=[]
        for sg,t in ((-1,'L'),(1,'H')):
            f=q*sg;pad=np.concatenate([f[:,-8:],f,f[:,:8]],1);mx=cv2.dilate(pad,np.ones((9,15)))[:,8:-8]
            c=np.argwhere((f>=mx-1e-6)&(np.abs(LA)<86)&(el<1.9)); c=sorted(c,key=lambda x:-f[x[0],x[1]]);keep=[]
            for j,i in c:
                D=np.roll(row(j),i,1);ring=(D>700)&(D<1000);prom=sg*(q[j,i]-np.median(q[ring]));
                if prom<(2.2 if t=='L' else 2.8): continue
                if any(D[y,x]<(600 if t=='L' else 1300) for y,x in keep): continue
                keep.append((j,i))
                # radius where the anomaly has fallen to 57 percent (gaussian width)
                rs=np.arange(150,1500,75);pr=np.array([np.median(q[(D>r-60)&(D<r+60)]) for r in rs]);rel=(pr-np.median(q[(D>1100)&(D<1500)]))/(q[j,i]-np.median(q[(D>1100)&(D<1500)])+1e-6);r=rs[np.argmax(rel<.57)] if (rel<.57).any() else 700
                v=p[max(0,j-1):j+2,max(0,i-1):i+2]; pc=float(v.min() if t=='L' else v.max())
                out.append([t,round(float(la[j]),1),round(float(lo[i]),1),round(pc),int(np.clip(r,220,1100)),round(float(prom),1)])
        return out
    def run(P,el):
        fr=[find(P[k],el) for k in range(21)];nid=0
        for k,f in enumerate(fr):
            used=set()
            for s in sorted(f,key=lambda s:-s[5]):
                best=None
                if k:
                    for o in fr[k-1]:
                        if o[0]!=s[0] or o[6] in used: continue
                        x=dist(s[1],s[2],o[1],o[2])
                        if x<(1000 if s[0]=='L' else 1300) and (best is None or x<best[0]): best=(x,o[6])
                if best: s.append(best[1]);used.add(best[1])
                else: s.append(nid);nid+=1
        return fr
    return run(P,el)

