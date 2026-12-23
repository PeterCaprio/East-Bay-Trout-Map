import numpy; numpy.in1d=numpy.isin  # pysheds on numpy 2.4+
"""Watersheds: drainage area upstream of each creek's mouth, from NHDPlus HR flow routing.
Rain: area-weighted PRISM 1971-2000 mean annual precipitation carried on the NHDPlus HR catchments."""
import geopandas as gpd,pandas as pd,numpy as np,warnings,collections
from pathlib import Path
from shapely.ops import unary_union
warnings.filterwarnings('ignore')
P=Path(__file__).resolve().parents[1]/'data'/'proc'
f=gpd.read_parquet(P/'flow.parquet').dropna(subset=['HydroSeq']); c=gpd.read_parquet(P/'catch.parquet')
up=collections.defaultdict(list)
for i,t in zip(f.NHDPlusID,f.ToNode): up[t].append(i)
fn=dict(zip(f.NHDPlusID,f.FromNode))
def trace(ids):
    seen=set(ids);q=list(ids)
    while q:
        i=q.pop()
        for j in up.get(fn[i],[]):
            if j not in seen: seen.add(j);q.append(j)
    return seen
# name: (mouth creek, max drainage sq km used to stop above shared tidal confluences)
W={'Marsh Creek':999,'Mount Diablo Creek':999,'Walnut Creek':999,'Alhambra Creek':999,'Pinole Creek':999,'San Pablo Creek':999,'Wildcat Creek':999,
   'Sausal Creek':999,'San Leandro Creek':999,'San Lorenzo Creek':999,'Alameda Creek':9999}
SRC={'Walnut Creek':'Pacheco Creek','Alhambra Creek':'Arroyo del Hambre'}
rows=[]
for w,mx in W.items():
    s=f[(f.GNIS_Name==SRC.get(w,w))&(f.geometry.centroid.x.between(548000,640000))&(f.TotDASqKm<=mx)]
    if w=='Wildcat Creek': s=s[s.geometry.centroid.y>4190000]
    lp=s.groupby('LevelPathI').TotDASqKm.max().idxmax(); s=s[s.LevelPathI==lp].sort_values('HydroSeq')
    if len(s)==0: print('none',w);continue
    ids=trace([s.iloc[0].NHDPlusID])
    k=c[c.NHDPlusID.isin(ids)]
    g=unary_union(k.geometry.buffer(1)).buffer(30).buffer(-31)
    if g.geom_type=='MultiPolygon': g=max(g.geoms,key=lambda a:a.area)
    from shapely.geometry import Polygon
    g=Polygon(g.exterior)
    rows.append(dict(name=w,sqmi=k.AreaSqKm.sum()/2.58999,rain_in=(k.ppt_mm*k.AreaSqKm).sum()/k.AreaSqKm.sum()/25.4,geometry=g))
# NHDPlus HR lumps the storm-drained Berkeley-Oakland flats into single catchments, so these four come from the DEM.
import rasterio.features as rf
from rasterio.transform import from_origin
from pysheds.grid import Grid
from pysheds.view import Raster,ViewFinder
from pyproj import Transformer
from shapely.geometry import shape
z=np.load(P/'dem.npy');r0,r1,c0,c1=1900,3500,1000,2600
T=from_origin(546000+c0*12.5,4220000-r0*12.5,12.5,12.5)
A=__import__('affine').Affine
vf=ViewFinder(affine=A(*T[:6]),shape=(r1-r0,c1-c0),crs=__import__('pyproj').CRS(26910),nodata=np.float64(-9999),mask=np.ones((r1-r0,c1-c0),bool))
R=Raster(z[r0:r1,c0:c1].astype('f8'),vf);G=Grid.from_raster(R)
d=G.resolve_flats(G.fill_depressions(G.fill_pits(R)));fd=G.flowdir(d);acc=G.accumulation(fd)
tr=Transformer.from_crs(4326,26910,always_xy=True)
for n,lon,lat in [('Codornices Creek',-122.3010,37.8826),('Strawberry Creek',-122.2655,37.8713),('Temescal Creek',-122.2560,37.8400),('Lion Creek',-122.1870,37.7760)]:
    x,y=tr.transform(lon,lat)
    cc=int((x-T.c)/12.5);rr=int((T.f-y)/12.5);k=28
    win=np.asarray(acc)[rr-k:rr+k+1,cc-k:cc+k+1];i,j=np.unravel_index(win.argmax(),win.shape)
    if n=='Lion Creek':      # no NHD line above the culverts: follow the largest upstream flow accumulation
        AC=np.asarray(acc);FD=np.asarray(fd);pr,pc=rr-k+i,cc-k+j;path=[(pr,pc)]
        INTO={(1,0):64,(1,-1):128,(0,-1):1,(-1,-1):2,(-1,0):4,(-1,1):8,(0,1):16,(1,1):32}   # neighbour offset -> D8 code that drains into this cell
        while True:
            o=[(AC[pr+a,pc+b],pr+a,pc+b) for (a,b),v in INTO.items() if FD[pr+a,pc+b]==v]
            if not o or max(o)[0]<.2*2.59e6/156.25:break
            _,pr,pc=max(o);path.append((pr,pc))
        from scipy.ndimage import gaussian_filter1d
        xy=gaussian_filter1d(np.array([(T.c+(b+.5)*12.5,T.f-(a+.5)*12.5) for a,b in path]),1.5,axis=0,mode='nearest')
        from shapely.geometry import LineString
        gpd.GeoDataFrame(dict(name=[n]),geometry=[LineString(xy)],crs=26910).to_parquet(P/'lion.parquet');print('Lion line mi',LineString(xy).length/1609.344)
    ca=np.asarray(G.catchment(x=cc-k+j,y=rr-k+i,fdir=fd,xytype='index'))
    g=max((shape(s) for s,v in rf.shapes(ca.astype('u1'),ca.astype(bool),transform=T)),key=lambda a:a.area)
    g=Polygon(g.exterior).buffer(20).buffer(-20)
    q=c[c.intersects(g)];a=q.intersection(g).area
    rows.append(dict(name=n,sqmi=g.area/2.58999e6,rain_in=(q.ppt_mm*a).sum()/a[q.ppt_mm.notna()].sum()/25.4,geometry=g))
w=gpd.GeoDataFrame(rows,crs=26910)
# NHDPlus HR routing breaks at storm drains (Galindo Creek, upper Las Positas...). Complete those basins from USGS WBD HUC12s,
# and take out Ward Creek (Hayward), which reaches the Bay without joining Alameda Creek.
h=[]
for g in sorted((P.parent/'raw').glob('nhd*/*.gdb')):
    q=gpd.read_file(g,layer='WBDHU12').to_crs(26910);q.columns=[k.lower() for k in q.columns];h.append(q[['huc12','geometry']])
h=pd.concat(h).drop_duplicates('huc12').set_index('huc12').geometry.buffer(0)
ADD={'Alameda Creek':['180500040201','180500040202','180500040502'],'Walnut Creek':['180500010202','180500010203'],'San Pablo Creek':['180500020701'],'San Lorenzo Creek':['180500040802']}
CUT={'Alameda Creek':['180500040804']}
geo=dict(zip(w.name,w.geometry))
for n in ADD:
    g=unary_union([geo[n]]+[h[k] for k in ADD[n]]).difference(unary_union([v for m,v in geo.items() if m!=n]+[h[k] for k in CUT.get(n,[])])).buffer(40).buffer(-40)
    g=max(g.geoms,key=lambda a:a.area) if g.geom_type=='MultiPolygon' else g
    g=Polygon(g.exterior);geo[n]=g;q=c[c.intersects(g)];a=q.geometry.buffer(0).intersection(g).area;ok=q.ppt_mm.notna()
    i=w.index[w.name==n][0];w.at[i,'geometry']=g;w.at[i,'sqmi']=g.area/2.58999e6;w.at[i,'rain_in']=(q.ppt_mm*a)[ok].sum()/a[ok].sum()/25.4
w.to_parquet(P/'watersheds.parquet')
print(w.drop(columns='geometry').round(1).to_string()); print(w.total_bounds, w[w.name=='Alameda Creek'].total_bounds)
co=gpd.read_file(P.parent/'raw'/'gov'/'GOVTUNIT_California_State_GDB.gdb',layer='GU_CountyOrEquivalent')

co=co.to_crs(26910); co=co[['COUNTY_NAME','geometry']]; co.columns=['name','geometry']; co.to_parquet(P/'counties.parquet')
print(co[co.name.str.contains('Alameda|Contra')].bounds)
