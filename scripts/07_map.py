"""24 x 36 in wall map. DPI=80 python scripts/07_map.py for a preview; DPI=300 for the print file."""
import os,sys,time,shapely,numpy as np,geopandas as gpd,pandas as pd,matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt,matplotlib.patheffects as pe
from matplotlib.patches import Rectangle,PathPatch,Polygon as MP,FancyBboxPatch
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
from pathlib import Path
from shapely.geometry import Point,LineString,box,Polygon
from shapely.ops import unary_union,linemerge,substring
from shapely import affinity
from shapely.strtree import STRtree
from pyproj import Transformer
from scipy.ndimage import gaussian_filter1d
R=Path(__file__).resolve().parents[1];sys.path[:0]=[str(R/'scripts')]
from style import *;from fonts import fp
P=R/'data'/'proc';DPI=int(os.environ.get('DPI',80));SH_W,SH_H=24,36
X0,Y0,X1,Y1=551000,4140500,636200,4216000;MW=22.1;MPI=(X1-X0)/MW;MH=(Y1-Y0)/MPI;PT=MPI/72   # about 1:151,800
MX,MY=0.95,32.65-MH
tr=Transformer.from_crs(4326,26910,always_xy=True)
fig=plt.figure(figsize=(SH_W,SH_H),dpi=DPI,facecolor=PAPER)
bg=fig.add_axes([0,0,1,1]);bg.set_xlim(0,SH_W);bg.set_ylim(0,SH_H);bg.axis('off')
g=np.random.default_rng(3).standard_normal((900,600));bg.imshow(g,cmap='gray',alpha=.035,extent=[0,SH_W,0,SH_H],aspect='auto',interpolation='bicubic',zorder=0)
for o,lw in ((.45,2.4),(.58,.7)): bg.add_patch(Rectangle((o,o),SH_W-2*o,SH_H-2*o,fc='none',ec=INK,lw=lw))
ax=fig.add_axes([MX/SH_W,MY/SH_H,MW/SH_W,MH/SH_H]);ax.set_xlim(X0,X1);ax.set_ylim(Y0,Y1);ax.set_xticks([]);ax.set_yticks([])
for s in ax.spines.values(): s.set_color(INK);s.set_linewidth(1.6)
base=np.load(P/'base.npy',mmap_mode='r');c0=int((X0-546000)/12.5);r0=int((4220000-Y1)/12.5);nc=int((X1-X0)/12.5);nr=int((Y1-Y0)/12.5)
ax.imshow(np.asarray(base[r0:r0+nr,c0:c0+nc]),extent=[X0,X1,Y0,Y1],interpolation='lanczos',zorder=1,aspect='auto')
frame=box(X0,Y0,X1,Y1)
# --- data ---------------------------------------------------------------------------------------
flow=gpd.read_parquet(P/'flow.parquet');ws=gpd.read_parquet(P/'watersheds.parquet');co=gpd.read_parquet(P/'counties.parquet')
rc=gpd.read_parquet(P/'reaches.parquet');rd=gpd.read_parquet(P/'roads.parquet');wb=gpd.read_parquet(P/'waterbody.parquet')
two=co[co.name.isin(['Alameda','Contra Costa'])];study=unary_union(list(two.geometry)+list(ws.geometry))
study=study.simplify(20).buffer(0);shapely.prepare(study);T0=time.time();tick=lambda n:print(f'{time.time()-T0:6.1f}s {n}',flush=True)
flow=flow[flow.intersects(study)&flow.intersects(frame)];named=flow[flow.GNIS_Name.notna()]
def lines(gs,**k):
    from matplotlib.collections import LineCollection
    S=[np.asarray(l.coords)[:,:2] for q in gs for l in (q.geoms if hasattr(q,'geoms') else [q]) if l.geom_type=='LineString']
    ax.add_collection(LineCollection(S,capstyle='round',joinstyle='round',**k))
fl=flow[flow.FType.isin([460,558])&(flow.StreamOrde>=2)]
lake=unary_union(wb[(wb.geometry.area>8e4)].geometry.buffer(0));
allwb=fl.geometry
for o,lw,a in ((2,.28,.45),(3,.45,.6),(4,.75,.75),(5,1.05,.85),(6,1.35,.9)):
    q=fl[(fl.StreamOrde==o)|((o==6)&(fl.StreamOrde>6))]
    q=q.geometry.difference(lake);q=q[~q.is_empty]
    lines(q,color=WATER,lw=lw,alpha=a,zorder=3)
hw=rd[(rd.tnmfrc==1)&rd.intersects(study)].geometry;lines(hw,color=HALO,lw=1.5,alpha=.55,zorder=4);lines(hw,color='#7A6450',lw=.7,alpha=.75,zorder=4)
cl=linemerge(unary_union([q.simplify(8).boundary for q in two.geometry]))
for e in cl.geoms:
    if e.length>1500: ax.plot(*e.xy,color='#3B3527',lw=1.0,dashes=(7,2.4,1.4,2.4),alpha=.75,zorder=5)
vis=lambda st:[linemerge(k) if k.geom_type!='LineString' else k for k in rc[rc.status==st].geometry]
ps,pr,rp,un=vis('passage'),vis('present'),vis('reported'),vis('unmeasured')
lines(ps+pr,color=HALO,lw=4.6,alpha=.85,zorder=6);lines(rp,color=HALO,lw=3.8,alpha=.8,zorder=6)
lines(un,color=HALO,lw=3.6,alpha=.8,zorder=6)
for l in un:
    for k in (l.geoms if hasattr(l,'geoms') else [l]): ax.plot(*k.xy,color=TROUT,lw=2.0,ls=(0,(.01,1.75)),dash_capstyle='round',zorder=8)
lines(ps,color=TROUT,lw=1.1,zorder=7)
lines(pr,color=TROUT_D,lw=3.0,zorder=7);lines(pr,color=TROUT,lw=2.3,zorder=8)
for l in rp: ax.plot(*l.xy,color=TROUT,lw=1.9,dashes=(2.6,1.5),dash_capstyle='butt',zorder=8)
# --- labels -------------------------------------------------------------------------------------
placed=[];INNER=frame.buffer(-500);troutbuf=unary_union([l.simplify(15).buffer(110) for l in ps+pr+rp+un]);shapely.prepare(troutbuf);tick('lines');log=[]
def free(poly,trout=True):
    return INNER.contains(poly) and not any(poly.intersects(q) for q in placed) and not(trout and poly.intersects(troutbuf))
halo=lambda w=2,a=.75:[pe.withStroke(linewidth=w,foreground=HALO,alpha=a)]
def twidth(s,font,size,track=0): 
    b=TextPath((0,0),s,size=size,prop=font).get_extents();return b.width*PT+track*PT*(len(s)-1),b.height*PT
import map_qa
Z=lambda s:min(round(s*1.17,1),14)   # one type scale for every map label
def pathlabel(name,line,font,size,color,track=.35,prefer=.5,alpha=1,z=12,lo=0,hi=1,must=True,offs=None):
    """glyphs along the line, set just beside it"""
    size=Z(size)
    if line.geom_type!='LineString':line=max(line.geoms,key=lambda q:q.length)
    n=int(max(line.length/40,8));p=shapely.get_coordinates(shapely.line_interpolate_point(line,np.linspace(0,1,n),normalized=True))
    adv=[];x=0
    for i,ch in enumerate(name):
        w=TextPath((0,0),name[:i+1]+'|',size=size,prop=font).get_extents().x1-TextPath((0,0),'|',size=size,prop=font).get_extents().x1
        adv.append((x,w));x=w
    tot=(adv[-1][1]+track*len(name))*PT;best=None
    for sg in (18,34,60,95):
        sm=LineString(gaussian_filter1d(p,sg,axis=0,mode='nearest'))
        if sm.length<tot*1.02: continue
        for t in np.arange(lo*sm.length,min(hi*sm.length,sm.length-tot)+1,250):
            xy=shapely.get_coordinates(shapely.line_interpolate_point(sm,t+np.linspace(0,tot,24)));d=np.diff(xy,axis=0);an=np.unwrap(np.arctan2(d[:,1],d[:,0]))
            turn=an.max()-an.min();step=np.abs(np.diff(an)).max()
            if turn>1.0 or step>.2: continue
            rev=np.cos(np.arctan2(xy[-1,1]-xy[0,1],xy[-1,0]-xy[0,0]))<0;q=xy[::-1] if rev else xy
            for off in (offs or (3.2,-size*.72-3.2,5.5,-size*.72-5.5,8.5,-size*.72-8.5)):
                cost=turn*1.2+abs((t+tot/2)/sm.length-prefer)*1.6+(abs(off+size*.35)/30)+sg/120
                if best is not None and cost>=best[0]:continue
                L=LineString(q);a=off*PT;b=(off+size*.70)*PT
                try: up,dn=L.offset_curve(b),L.offset_curve(a)
                except Exception: continue
                if up.is_empty or dn.is_empty or up.geom_type!='LineString' or dn.geom_type!='LineString':continue
                body=Polygon(list(up.coords)+list(dn.coords)[::-1]).buffer(1.2*PT)
                if not free(body):continue
                best=(cost,L,a,body)
    if best is None:
        if must:log.append(name)
        return False
    _,L,a,body=best;placed.append(body);base_=L.offset_curve(a)
    k=base_.length/tot
    for (u0,u1),ch,i in zip(adv,name,range(len(name))):
        if ch==' ':continue
        mid=((u0+u1)/2+track*i)*PT*k;e=60
        A,B=base_.interpolate(max(mid-e,0)),base_.interpolate(min(mid+e,base_.length));c=base_.interpolate(mid);ang=np.arctan2(B.y-A.y,B.x-A.x)
        tp=TextPath((0,0),ch,size=size,prop=font);w=u1-u0
        T=Affine2D().translate(-w/2,0).scale(PT).rotate(ang).translate(c.x,c.y)
        q=PathPatch(T.transform_path(tp),fc=color,ec='none',alpha=alpha,zorder=z);h=PathPatch(T.transform_path(tp),fc=HALO,ec=HALO,lw=2.0,alpha=.7,zorder=z-.5,joinstyle='round')
        ax.add_patch(h);ax.add_patch(q);map_qa.add_path_label(q,name+f'@{len(placed)}',size)
    return True
def textbox(x,y,w,h,ha,va):
    x0=x-(w if ha=='right' else w/2 if ha=='center' else 0);y0=y-(h if va=='top' else h/2 if va=='center' else 0);return box(x0,y0,x0+w,y0+h).buffer(1.6*PT)
CAND=[(1,0,'left','center'),(-1,0,'right','center'),(0,1,'center','bottom'),(0,-1,'center','top'),(.75,.75,'left','bottom'),(-.75,.75,'right','bottom'),(.75,-.75,'left','top'),(-.75,-.75,'right','top')]
def point(x,y,rows,gap=5,color=INK,z=13,al=1,force=None):
    """rows: [(text,font,size,color)], stacked"""
    rows=[(t,f,Z(s),c) for t,f,s,c in rows];ms=[twidth(t,f,s) for t,f,s,_ in rows];W=max(m[0] for m in ms);lead=[s*1.2*PT for _,_,s,_ in rows];H=sum(lead)
    for k in (1,1.7,2.6,4,5.5,7):
        for dx,dy,ha,va in ([CAND[i] for i in force] if force else CAND):
            X,Y=x+dx*gap*k*PT,y+dy*gap*k*PT;b=textbox(X,Y,W,H,ha,va)
            if not free(b):continue
            bx=b.buffer(-1.6*PT).bounds;top=bx[3]
            if k>2.6:
                px,py=min(max(x,bx[0]),bx[2]),min(max(y,bx[1]),bx[3]);d=np.hypot(px-x,py-y);u=((px-x)/d,(py-y)/d)
                ld_=LineString([(x+u[0]*4*PT,y+u[1]*4*PT),(px-u[0]*2*PT,py-u[1]*2*PT)])
                if any(ld_.intersects(q) for q in placed) :continue
                ax.plot(*ld_.xy,color=color,lw=.5,alpha=.8,zorder=z,gid='leader');placed.append(ld_.buffer(PT))
            placed.append(b)
            for (t,f,s,c),ld in zip(rows,lead):
                ax.text(X,top-ld*.78,t,fontproperties=f,fontsize=s,color=c,ha=ha,va='baseline',zorder=z,alpha=al,path_effects=halo(2.4,.9));top-=ld
            return True
    log.append(rows[0][0]);return False
ll=lambda lon,lat:tr.transform(lon,lat)
# reserve symbols first
PEAKS=[('Mount Diablo',37.8818,-121.9142,3849,1),('North Peak',37.8933,-121.9004,3541,2),('Copernicus Peak',37.3468,-121.6301,4360,2),('Mount Hamilton',37.3415,-121.6428,4218,1),('Mount Isabel',37.3262,-121.6206,4230,2),
 ('Black Mountain',37.4373,-121.7009,3951,2),('Eylar Mountain',37.4775,-121.5560,4086,2),('Rose Peak',37.5112,-121.7248,3817,1),('Discovery Peak',37.5124,-121.6995,3844,2),('Cedar Mountain',37.5601,-121.6064,3687,2),
 ('Mission Peak',37.5126,-121.8809,2517,1),('Monument Peak',37.4847,-121.8653,2594,2),('Mount Allison',37.4990,-121.8714,2658,2),('Las Trampas Peak',37.8334,-122.0646,1827,2),('Rocky Ridge',37.8151,-122.0616,2024,2),
 ('Vollmer Peak',37.8836,-122.2219,1905,1),('Round Top',37.8502,-122.1928,1763,2),('Redwood Peak',37.8180,-122.1765,1617,2),('Brushy Peak',37.7675,-121.7032,1702,2),('Sunol Peak',37.6201,-121.9224,2191,2),
 ('Eagle Peak',37.9020,-121.9383,2385,2),('Wiedemann Hill',37.7384,-121.9949,1851,2),('Mount Lewis',37.4806,-121.6807,3770,2)]
for n,la,lo,e,t in PEAKS:
    x,y=ll(lo,la);ax.plot([x],[y],marker='^',ms=7.6 if t==1 else 6.2,mfc='#4A3A26',mec=HALO,mew=.6,ls='None',zorder=11);placed.append(Point(x,y).buffer(3.2*PT))
PEAKS=[p for p in PEAKS if frame.contains(Point(*ll(p[2],p[1])))]
CITY=[('Oakland',37.8044,-122.2712,3),('Berkeley',37.8690,-122.2750,2),('Richmond',37.9358,-122.3478,2),('Fremont',37.5485,-121.9886,3),('Hayward',37.6600,-122.0880,2),('Livermore',37.6819,-121.7680,2),('Pleasanton',37.6624,-121.8747,2),('Dublin',37.7022,-121.9200,1),
 ('San Ramon',37.7600,-121.9500,1),('Danville',37.8216,-121.9999,1),('Walnut Creek',37.9063,-122.0550,2),('Concord',37.9780,-122.0311,2),('Martinez',38.0110,-122.1200,1),('Pittsburg',38.0160,-121.8847,1),('Antioch',37.9950,-121.8000,2),('Brentwood',37.9319,-121.6958,1),
 ('Pinole',38.0044,-122.2889,1),('Orinda',37.8771,-122.1797,1),('Moraga',37.8349,-122.1297,1),('Lafayette',37.8858,-122.1180,1),('Sunol',37.5944,-121.8886,1),('San Leandro',37.7249,-122.1561,1),('Union City',37.5934,-122.0438,1),('Castro Valley',37.7000,-122.0830,1),('Alameda',37.7652,-122.2416,1),('Clayton',37.9410,-121.9358,1)]
SEMI=fp('cor',600);MED=fp('cor',500);ITA=fp('ita',600);ITM=fp('ita',500);CIN=fp('cin',500);CINB=fp('cin',700)
# 1. trout creeks
FIRST=('Mount Hamilton','Copernicus Peak','Rocky Ridge')
def peaks(sel):
    for n,la,lo,e,t in PEAKS:
        if (n in FIRST)!=sel:continue
        x,y=ll(lo,la);s=11 if t==1 else 9;point(x,y,[(n,SEMI,s,'#3A2D1B'),(f'{e:,} ft',ITA,s-.7,'#3F301D')],gap=5.4)
peaks(True)
def joined(names,near=None,status=None):
    q=rc[rc.creek.isin(names)&(rc.status.isin(status) if status else True)]
    u=unary_union(list(q.geometry));m=u if u.geom_type=='LineString' else linemerge(u);return m if m.geom_type=='LineString' else max(m.geoms,key=lambda k:k.length)
T=[('Alameda Creek','Upper Alameda Creek',['Alameda Creek'],['present'],12,.62),('Arroyo Hondo',)*2+(['Arroyo Hondo'],None,11,.5),('Pinole Creek',)*2+(['Pinole Creek'],None,11,.45),('Wildcat Creek',)*2+(['Wildcat Creek'],None,11,.6),
 ('San Leandro Creek',)*2+(['San Leandro Creek'],None,9.4,.5),('Redwood Creek',)*2+(['Redwood Creek'],None,9.4,.5),('Moraga Creek',)*2+(['Moraga Creek'],None,8,.5),('Smith Creek',)*2+(['Smith Creek'],None,10,.5),('Isabel Creek',)*2+(['Isabel Creek'],None,9,.5),
 ('San Antonio Creek',)*2+(['San Antonio Creek'],None,9.4,.5),('Indian Creek',)*2+(['Indian Creek'],None,9,.5),('Stonybrook Creek',)*2+(['Stonybrook Creek'],None,9.4,.5),('Sausal Creek',)*2+(['Sausal Creek','Palo Seco Creek'],None,9,.5),('Arroyo Mocho',)*2+(['Arroyo Mocho'],None,9.4,.5),
 ('Bollinger Canyon Creek',)*2+(['Bollinger Canyon Creek'],None,8.6,.5),
 ('Walnut Creek',)*2+(['Walnut Creek'],None,11,.5),('Pine Creek',)*2+(['Pine Creek'],None,9.4,.5),('Pacheco Creek',)*2+(['Pacheco Creek'],None,8.6,.5),('Grayson Creek',)*2+(['Grayson Creek'],None,9,.5),('Arroyo Valle',)*2+(['Arroyo Valle'],None,10.5,.4),('Buckhorn Creek',)*2+(['Buckhorn Creek'],None,8,.5),('Rimer Creek',)*2+(['Rimer Creek'],None,8,.5)]
pending=[]
for n,_,cs,st,sz,pf in T:
    L=joined(cs,status=st)
    for s in (sz,sz-1,sz-1.8):
        if s>=7.4 and pathlabel(n,L,ITA,s,TROUT_D,prefer=pf,must=False):break
    else: pending.append((n,L,max(sz-1,7.8)))
def nearline(n,L,s,c,f=ITA):
    """short creeks: horizontal label beside the line at whichever vertex has room"""
    s=Z(s)
    for gap in (5,9,15,24):
        for t in (.5,.35,.65,.2,.8,0,1):
            q=L.interpolate(t,normalized=True)
            w,h=twidth(n,f,s)
            for dx,dy,ha,va in CAND:
                X,Y=q.x+dx*gap*PT,q.y+dy*gap*PT;b=textbox(X,Y,w,s*.8*PT,ha,va)
                if free(b):
                    placed.append(b);bb=b.buffer(-1.6*PT).bounds
                    ax.text(X,bb[1]+s*.18*PT,n,fontproperties=f,fontsize=s,color=c,ha=ha,va='baseline',zorder=13,path_effects=halo())
                    if gap>9:
                        px=min(max(q.x,bb[0]),bb[2]);py=min(max(q.y,bb[1]),bb[3]);ax.plot([q.x,px],[q.y,py],color=c,lw=.5,zorder=12,gid='leader');placed.append(LineString([(q.x,q.y),(px,py)]).buffer(PT))
                    return
    log.append(n)
for n,L,s in pending: nearline(n,L,s,TROUT_D)
for n,s in [('Codornices Creek',9),('Kaiser Creek',8),('La Costa Creek',8.4),('Indian Joe Creek',8),('Calaveras Creek',8),('Indian Creek (Moraga)',8),('Lion Creek',8),('Sulphur Creek (Santa Clara)',8),('Crow Creek',8.4),('San Lorenzo Creek',8.6),('San Pablo Creek',9),('Alhambra Creek',9)]:
    nearline(n.split(' (')[0],joined([n]),s,TROUT_D)
tick('trout labels')
# 2. peaks
peaks(False)
# 3. reservoirs and bays
for n,lo,la,s in [('Calaveras Reservoir',-121.815,37.470,8.6),('San Antonio Reservoir',-121.836,37.581,8.6),('Lake Del Valle',-121.722,37.598,8.6),('Briones Reservoir',-122.195,37.920,8.6),('San Pablo Reservoir',-122.250,37.930,8.6),('Upper San Leandro Reservoir',-122.108,37.775,8.6),('Lake Chabot',-122.115,37.727,8.6),('Los Vaqueros Reservoir',-121.735,37.825,8.6)]:
    x,y=ll(lo,la);k=n.rsplit(' ',1) if n.count(' ')>1 else [n];point(x,y,[(q,ITM,s,WATER_T) for q in k],gap=9)
for n,lo,la,s,rot in [('San Francisco Bay',-122.285,37.655,17,0),('San Pablo Bay',-122.3265,38.040,15,0),('Suisun Bay',-122.035,38.068,10.5,0)]:
    x,y=ll(lo,la);w,h=twidth(n,ITM,s,1.5);b=box(x-w/2,y-s*PT*.6,x+w/2,y+s*PT*.6);placed.append(b)
    ax.text(x,y,n,fontproperties=ITM,fontsize=s,color=WATER_T,alpha=.85,ha='center',va='center',zorder=12,gid='area')
# 4. cities
for n,la,lo,t in sorted(CITY,key=lambda q:-q[3]):
    x,y=ll(lo,la);s={3:14,2:12,1:10.4}[t]
    for dx,dy in [(0,0)]+[(r*np.cos(a),r*np.sin(a)) for r in (700,1400,2200,3000) for a in np.arange(0,6.3,.785)]:
        w,h=twidth(n,MED,s);b=textbox(x+dx,y+dy,w,s*.8*PT,'center','center')
        if free(b):placed.append(b);ax.text(x+dx,b.bounds[1]+(1.6+s*.18)*PT,n,fontproperties=MED,fontsize=s,color='#2C2418',ha='center',va='baseline',zorder=13,path_effects=halo());break
    else:log.append(n)
tick('points')
# 5. other creeks
def stem(n,near=None):
    q=named[named.GNIS_Name==n].dropna(subset=['HydroSeq']);lp=q.groupby('LevelPathI').LengthKM.sum().idxmax();q=q[q.LevelPathI==lp].sort_values('HydroSeq');pts=[]
    for g in q.geometry:
        m=g if g.geom_type=='LineString' else linemerge(g)
        for h in (m.geoms if hasattr(m,'geoms') else [m]):pts+=list(h.coords)[::-1]
    return LineString([p[:2] for p in pts]).intersection(frame.buffer(-700))
for n,s,pf in [('Marsh Creek',10.5,.5),('Mount Diablo Creek',9.5,.5),('San Ramon Creek',9.5,.5),('Las Trampas Creek',8.6,.5),('Pine Creek',8.6,.8),('San Pablo Creek',9,.2),('San Lorenzo Creek',8.6,.3),('Arroyo Valle',9.5,.12),('Arroyo Mocho',9.5,.3),('Arroyo Las Positas',8.6,.5),('Arroyo de la Laguna',8.6,.5),
   ('Alamo Creek',8,.5),('Tassajara Creek',8.6,.5),('Cull Creek',8.2,.6),('Crow Creek',8.2,.7),('Palomares Creek',8.2,.5),('Sinbad Creek',8.2,.5),('Temescal Creek',8,.5),('San Leandro Creek',8,.05),('Kellogg Creek',8.2,.5),('Isabel Creek',8.6,.6),('Colorado Creek',8,.5),('Vallecitos Creek',8,.5),('Kirker Creek',8,.6),('Sand Creek',8.2,.5)]:
    if not (flow.GNIS_Name==n).any():log.append(n+' (no line)');continue
    L=stem(n);pathlabel(n,L,ITM,s,WATER_T,prefer=pf,alpha=.95)
tick('creeks')
shapely.prepare(lake)
# 6. watershed names, where there is room
for n,s in [('Alameda Creek',16),('Walnut Creek',13),('Marsh Creek',13),('San Leandro Creek',9),('San Lorenzo Creek',9),('San Pablo Creek',9),('Mount Diablo Creek',9),('Pinole Creek',9)]:
    pg=ws[ws.name==n].geometry.iloc[0].simplify(25).buffer(0).intersection(frame);shapely.prepare(pg);best=None
    for tl,s in [(t,k) for k in (s,8) for t in ([n.upper(),'WATERSHED'],n.upper().rsplit(' ',1)+['WATERSHED'],n.upper().split()+['WATERSHED'])]:
        rows=['\u200a'.join(t) for t in tl];w=max(twidth(t,CIN,s)[0]+len(t)*.05*s*PT for t in tl);h=s*1.42*PT*len(tl)
        for x in np.arange(pg.bounds[0],pg.bounds[2],500):
            for y in np.arange(pg.bounds[1],pg.bounds[3],500):
                b=box(x-w/2,y-h/2,x+w/2,y+h/2)
                if not shapely.contains(pg,b):continue
                if not free(b) or lake.intersects(b):continue
                d=b.centroid.distance(pg.centroid)-.8*min(b.distance(pg.exterior),3000)
                if best is None or d<best[0]:best=(d,x,y,b,rows,h)
        if best:break
    if not best:log.append(n+' watershed');continue
    _,x,y,b,rows,h=best;placed.append(b);c=[int(WS_COL[n][i:i+2],16)*.42/255 for i in(1,3,5)]
    for i,t in enumerate(rows): ax.text(x,y+h/2-(i+.8)*s*1.42*PT,t,fontproperties=CIN,fontsize=s,color=c,alpha=.95,ha='center',va='baseline',zorder=11.5,gid='area',path_effects=halo(1.6,.5))
for n,lo,la in [('CONTRA COSTA COUNTY',-121.79,37.965),('ALAMEDA COUNTY',-121.62,37.70),('SANTA CLARA COUNTY',-121.93,37.43)]:
    x,y=ll(lo,la);s=12
    for dx,dy in [(0,0)]+[(r*np.cos(a),r*np.sin(a)) for r in (1200,2400,3600,5000) for a in np.arange(0,6.3,.5)]:
        w,h=twidth(n,CIN,s);w*=1.18;b=box(x+dx-w/2,y+dy-h,x+dx+w/2,y+dy+h)
        if free(b):placed.append(b);ax.text(x+dx,y+dy,'\u200a'.join(n),fontproperties=CIN,fontsize=s,color=INK2,alpha=.8,ha='center',va='center',zorder=11.5,gid='area',path_effects=halo(1.6,.5));break
    else:log.append(n)
tick('areas');print('unlabelled:',log)
exec(open(R/'scripts'/'margin.py').read())
tick('margin')
rep=map_qa.audit(fig,map_ax=ax,profile='poster');print(rep.summary())
O=R/'output';O.mkdir(exist_ok=True)
tick('audit')
if DPI>=250:
    fig.savefig(O/'east_bay_trout_24x36.png',dpi=DPI)
    from PIL import Image;Image.MAX_IMAGE_PIXELS=None
    im=Image.open(O/'east_bay_trout_24x36.png').convert('RGB');im.save(O/'east_bay_trout_24x36.jpg',quality=93,dpi=(DPI,DPI),subsampling=0);im.save(O/'east_bay_trout_24x36.pdf',resolution=DPI,quality=93)
    os.remove(O/'east_bay_trout_24x36.png')
else:
    fig.savefig(P/'preview.png',dpi=DPI)

tick('saved')
