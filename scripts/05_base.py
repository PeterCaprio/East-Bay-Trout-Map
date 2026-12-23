"""Painted base: habitat colour x multidirectional hillshade, water, soft watershed borders, fade outside the study area."""
import numpy as np,geopandas as gpd,importlib,sys
from pathlib import Path
from scipy import ndimage as nd
from rasterio.features import rasterize
sys.path.insert(0,str(Path(__file__).parent));g0=importlib.import_module('00_dem');T,W,H=g0.T,g0.W,g0.H
from style import *
P=Path(__file__).resolve().parents[1]/'data'/'proc'
z=np.load(P/'dem.npy').astype('f4');cv=np.load(P/'cover.npy')
rgb=lambda h:np.array([int(h[i:i+2],16) for i in (1,3,5)],'f4')/255
wet=cv==14
# lakes and ponds wholly outside the study area are left off
_w=gpd.read_parquet(P/'watersheds.parquet');_c=gpd.read_parquet(P/'counties.parquet');_c=_c[_c.name.isin(['Alameda','Contra Costa'])]
_in=rasterize([(g,1) for g in list(_c.geometry)+list(_w.geometry)],out_shape=(H,W),transform=T,dtype='u1')>0
lb,k=nd.label(wet);big=np.bincount(lb.ravel())>60000;big[np.unique(lb[_in])]=True;drop=wet&~big[lb];wet=wet&~drop;cv=np.where(drop,9,cv);del lb,drop,_in
lut=np.zeros((15,3),'f4')
for i,(n,h,_) in HAB.items(): lut[i]=rgb(h)
lut[14]=rgb('#A9C5CB');lut[0]=lut[9]
G=lambda a,s:nd.gaussian_filter(a.astype('f4'),s,output='f4',truncate=3)
land=np.empty((H,W,3),'f4')
for k in range(3): land[...,k]=G(np.where(wet,lut[9][k],lut[cv][...,k]),0.75)     # slight softening of polygon edges
del cv
gr=G(np.random.default_rng(7).standard_normal((H,W),'f4'),1.1);gr*=.013/gr.std()
# hillshade: Mark-style multidirectional mix, VE 2
zs=G(z,0.7);gy,gx=np.gradient(zs,12.5);gy=-gy;VE=2.0
sl=np.arctan(VE*np.hypot(gx,gy));asp=np.arctan2(-gy,-gx);del gx,gy
hs=np.zeros_like(z);alt=np.radians(38)
for az,w in ((315,.40),(270,.20),(360,.20),(225,.12),(45,.08)):
    hs+=np.float32(w)*(np.float32(np.sin(alt))*np.cos(sl)+np.float32(np.cos(alt))*np.sin(sl)*np.cos(np.float32(np.radians(90-az))-asp))
del sl,asp
lo,hi=np.percentile(hs[~wet][::20],[1,99.5]);hs=np.clip((hs-lo)/(hi-lo),0,1).astype('f4')
sh=(0.49+0.70*hs)*(1+0.11*np.clip((zs-G(z,18))/120,-1,1)+0.07*np.clip((zs-G(z,70))/300,-1,1))*(1+gr);del gr,zs,z
d=(nd.distance_transform_edt(wet)*12.5).astype('f4')
ws=gpd.read_parquet(P/'watersheds.parquet');co=gpd.read_parquet(P/'counties.parquet');two=co[co.name.isin(['Alameda','Contra Costa'])]
wid=rasterize([(g,i+1) for i,g in enumerate(ws.geometry)],out_shape=(H,W),transform=T,dtype='u1')
edge=np.zeros((H,W),bool);edge[:,1:]|=wid[:,1:]!=wid[:,:-1];edge[1:]|=wid[1:]!=wid[:-1]
ed=(nd.distance_transform_edt(~edge)*12.5).astype('f4')
hue=np.zeros((len(ws)+1,3),'f4');reach=np.ones(len(ws)+1,'f4')
for i,r in enumerate(ws.itertuples()): hue[i+1]=rgb(WS_COL[r.name]);reach[i+1]=min(1250,150*np.sqrt(r.sqmi))
inside=rasterize([(g,1) for g in list(two.geometry)+list(ws.geometry)],out_shape=(H,W),transform=T,dtype='u1')>0
fade=G(~inside,5)*np.where(wet,0,1).astype('f4');del inside,edge
out=np.empty((H,W,3),'u1');L=np.array([.3,.59,.11],'f4')
for y in range(0,H,500):
    s=slice(y,y+500);w=wet[s];n=lambda a:a[...,None]
    img=land[s]*n(sh[s])
    h2=n(np.clip((hs[s]-.72)/.28,0,1))*.13;img=img*(1-h2)+np.array([1,.97,.88],'f4')*h2      # warm light on sunlit slopes
    t=n(np.clip(d[s]/2600,0,1))**.6;img=np.where(n(w),rgb('#BCD2D3')*(1-t)+rgb('#93B4BF')*t,img)   # bay and reservoirs
    q=.45*n(np.clip(1-np.abs(d[s]-12)/22,0,1)*w);img=img*(1-q)+rgb('#4F7C8F')*q
    a=n(np.where((wid[s]>0)&~w,0.05+0.44*np.exp(-(ed[s]/(reach[wid[s]]*.42))**1.1),0))         # watershed colour, strongest on the divide
    lum=n(img@L);img=img*(1-a)+hue[wid[s]]*(0.42+0.95*lum)*a
    f=n(fade[s]);img=img*(1-f)+((lum*.5+img*.5)*.04+rgb('#E9E0CC')*.96)*f                        # outside the study area
    out[s]=(np.clip(img,0,1)*255).astype('u1')
np.save(P/'base.npy',out)
from PIL import Image;Image.fromarray(out[::6,::6]).save(P/'base_preview.png');Image.fromarray(out[3000:4200,1700:3300]).save(P/'crop.png')
