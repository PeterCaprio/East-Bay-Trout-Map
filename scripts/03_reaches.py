"""Trout reaches traced on NHDPlus HR flowlines. Each row states its limits and its evidence."""
import geopandas as gpd,pandas as pd,numpy as np,warnings
from pathlib import Path
from pyproj import Transformer
from shapely.geometry import Point,LineString
from shapely.ops import linemerge,substring
warnings.filterwarnings('ignore')
R=Path(__file__).resolve().parents[1];P=R/'data'/'proc';MI=1609.344
f=gpd.read_parquet(P/'flow.parquet').dropna(subset=['HydroSeq'])
f=f[f.geometry.centroid.x.between(548000,640000)]
tr=Transformer.from_crs(4326,26910,always_xy=True)
wb=pd.concat([gpd.read_file(R/'data/raw'/d/g,layer='NHDWaterbody',bbox=(-122.5,37.2,-121.4,38.1),columns=['GNIS_Name']) for d,g in [('nhd05','NHDPLUS_H_1805_HU4_GDB.gdb'),('nhd04','NHDPLUS_H_1804_HU4_GDB.gdb')]]).to_crs(26910)
wb.to_parquet(P/'waterbody.parquet')
res=lambda n: wb[wb.GNIS_Name==n].union_all()
DA={'Rimer Creek':(3,7),'Moraga Creek':(12,25),'Stonybrook Creek':(15,20)}
creek_unnamed=lambda n: not (f.GNIS_Name==n).any()   # four creeks have no name on the NHD line: pick them by location
def main(name,near=None,names=None):
    """main stem as one line, mouth -> head"""
    s=f[f.GNIS_Name.isin(names or [name])]
    if creek_unnamed(name) and not names: s=f[f.TotDASqKm.between(*DA.get(name,(0,1e9)))&f.GNIS_Name.isna()]
    if near is not None:
        p=Point(*tr.transform(*near)); lp=s.assign(d=s.distance(p)).sort_values('d').LevelPathI.iloc[0]
    else: lp=s.groupby('LevelPathI').LengthKM.sum().idxmax()
    if creek_unnamed(name) and not names: s=f
    s=s[s.LevelPathI==lp].sort_values('HydroSeq'); pts=[]
    for g in s.geometry:
        m=g if g.geom_type=='LineString' else linemerge(g)
        q=[xy for h in (m.geoms if m.geom_type!='LineString' else [m]) for xy in h.coords][::-1]
        pts+=q
    return LineString(pts)
def loc(L,v):
    if isinstance(v,tuple): return L.project(Point(*tr.transform(*v)))
    if isinstance(v,str):            # top of a reservoir: where the creek leaves standing water
        r=res(v);d=np.arange(0,L.length,20);i=[k for k in d if r.buffer(15).contains(L.interpolate(k))]
        return max(i)+20 if i else 0
    return v*MI
rows=[]
def add(ws,creek,a,b,status,src,near=None,names=None,length=None):
    L=main(creek,near,names);s=loc(L,a);e=s+length*MI if length else (L.length if b is None else loc(L,b))
    e=min(e,L.length); assert e>s,(creek,s,e)
    g=substring(L,s,e);rows.append(dict(watershed=ws,creek=creek,status=status,miles=g.length/MI,evidence=src,geometry=g))
C='Suitable rearing habitat in streams with reproducing O. mykiss (Becker et al. 2007)'
# --- trout present -----------------------------------------------------------------------------
add('Pinole Creek','Pinole Creek',0,7.0,'present','EBMUD, March 2026: steelhead and resident trout, nearly seven miles open from San Pablo Bay')
add('Wildcat Creek','Wildcat Creek',(-122.3375,37.9595),(-122.2425,37.8915),'present','EBRPD Jewel Lake report 2025; Nature Check 2022: three age classes every survey year',near=(-122.26,37.91))
add('Codornices Creek','Codornices Creek',(-122.3005,37.8826),(-122.2835,37.8815),'present','Friends of Five Creeks, 2025 and April 2026: recovering from the 2019 foam spill')
add('Sausal Creek','Sausal Creek',(-122.2155,37.7940),None,'present','Friends of Sausal Creek and R. Leidy, survey of May 2023',near=(-122.21,37.80))
add('Sausal Creek','Palo Seco Creek',0,0.6,'present','Alameda County Flood Control District: small population in lower Palo Seco Creek')
S='EBMUD electrofishing 2010-2019 in Nature Check 2022; '+C
L=main('San Leandro Creek');cd=loc(L,'Lake Chabot')
ch=wb[(wb.GNIS_Name.fillna('').str.contains('Chabot'))].union_all()
low=min(k for k in np.arange(0,L.length,20) if ch.buffer(15).contains(L.interpolate(k)))/MI
add('San Leandro Creek','San Leandro Creek',low-1.5,low-0.2,'present',S)
add('San Leandro Creek','San Leandro Creek','Upper San Leandro Reservoir',None,'present',S,length=2.4)
add('San Leandro Creek','Redwood Creek','Upper San Leandro Reservoir',None,'present',S,near=(-122.15,37.80),length=3.4)
add('San Leandro Creek','Moraga Creek','Upper San Leandro Reservoir',None,'present',S,near=(-122.1265,37.8300),length=1.9)
add('San Leandro Creek','Kaiser Creek','Upper San Leandro Reservoir',None,'present',S,length=0.9)
A='SFPUC Aquatic Resources Monitoring Report 2024-25 (June 2026)'
add('Alameda Creek','Alameda Creek',0,(-121.9780,37.5795),'passage','ACWD and SFPUC tag detections 2022-2026; adults photographed at the ladder, February 2026',names=['Alameda Creek','Coyote Hills Slough'],near=(-121.95,37.59))
LA=main('Alameda Creek',(-121.95,37.59));t0=loc(LA,(-121.9780,37.5795));t1=LA.project(Point(main('Valpe Creek').coords[0]))+5.1*MI   # gradient barrier 5.1 mi above Valpe Creek
add('Alameda Creek','Alameda Creek',(-121.9780,37.5795),None,'present',A+'; '+C,near=(-121.95,37.59),length=(t1-t0)/MI)
add('Alameda Creek','Calaveras Creek',0,0.47,'present',A)
add('Alameda Creek','Arroyo Hondo','Calaveras Reservoir',None,'present',A,near=(-121.75,37.45))
add('Alameda Creek','Isabel Creek',0,2.1,'present',C,near=(-121.69,37.38))
add('Alameda Creek','Smith Creek',0,6.1,'present',C)
add('Alameda Creek','Stonybrook Creek',0,4.4,'present',C,near=(-121.9477,37.5985))
add('Alameda Creek','Sulphur Creek (Santa Clara)',0,1.5,'present',C,near=(-121.6530,37.3225))
add('Alameda Creek','San Antonio Creek','San Antonio Reservoir',None,'present','Nature Check 2022: reservoir population spawns here; '+C,near=(-121.8,37.57),length=3.6)
add('Alameda Creek','Indian Creek','San Antonio Reservoir',None,'present','Nature Check 2022: reservoir population spawns here; '+C,near=(-121.78,37.56),length=3.1)
add('Alameda Creek','La Costa Creek',0,1.4,'present','Nature Check 2022: reservoir population spawns here; '+C)
add('Alameda Creek','Indian Joe Creek',0,0.4,'present',C)
# --- reported since 2000, no recent confirmation --------------------------------------------------
add('Alameda Creek','Arroyo Mocho',(-121.6700,37.6260),None,'reported',C+'; no later survey found',length=4.0)
add('San Lorenzo Creek','San Lorenzo Creek',(-122.0790,37.6860),(-122.0588,37.6919),'reported','ACFCWCD 2002 survey; adult steelhead 2005')
add('San Lorenzo Creek','Crow Creek',0,1.0,'reported','ACFCWCD 2002 survey')
add('Walnut Creek','Bollinger Canyon Creek',1.5,5.5,'reported','CCCWP Water Year 2022 report: resident trout reported, last electrofished 1996')
add('San Pablo Creek','San Pablo Creek','San Pablo Reservoir',(-122.1960,37.8890),'reported','More than 100 trout seen in 2016 (Bay Nature 2017); reintroduction proposed for 2026')
add('Alhambra Creek','Alhambra Creek',0,None,'reported','Adults seen in Alhambra Creek 2004 and Franklin Creek 2006 (Becker et al. 2007)',names=['Arroyo del Hambre'])
WC='Walnut Creek Watershed Council petition to the Fish and Game Commission, Aug 2026; Contra Costa County Flood Control; steelhead redds 1989-90 and fry 1990 (HRG 1990 in Leidy et al. 2005)'
# Drop Structure 1: a 10-13 ft weir, seen as a ~10 ft step in 3DEP at 37.9655,-122.0553, 6.3 mi above Suisun Bay
add('Walnut Creek','Pacheco Creek',0,None,'passage',WC)
add('Walnut Creek','Walnut Creek',0,2.9,'present',WC)
add('Walnut Creek','Pine Creek',0,3.0,'reported','Walnut Creek Watershed Inventory 2013: steelhead in lower Pine Creek; first impassable drop about 3 mi up')
# --- trout recorded since 1990, extent never measured: whole named creek is marked, no mileage given -----
add('Walnut Creek','Grayson Creek',0,None,'unmeasured','Walnut Creek Watershed Inventory 2013: steelhead rearing area, passage never surveyed')
add('San Leandro Creek','Buckhorn Creek','Upper San Leandro Reservoir',None,'unmeasured','EBMUD staff saw spawning in winter 2001-02 (Leidy et al. 2005)')
add('San Leandro Creek','Rimer Creek',0,None,'unmeasured','EBMUD electrofishing 2018 (Nature Check 2022)',near=(-122.10833,37.82595))
add('San Leandro Creek','Indian Creek (Moraga)','Upper San Leandro Reservoir',None,'unmeasured','Juveniles and residents recorded 1981-1997 (Leidy et al. 2005)',names=['Indian Creek'],near=(-122.155,37.83))
add('Alameda Creek','Arroyo Valle','Lake del Valle',None,'unmeasured','Resident trout above Lake Del Valle (Gunther et al. 2000; Smith 2013); none found at survey sites in 1999')
rows.append(dict(watershed='Lion Creek',creek='Lion Creek',status='unmeasured',miles=0.,geometry=gpd.read_parquet(P/'lion.parquet').geometry.iloc[0],evidence='Trout in Lion Creek 1997 and Horseshoe Creek 1998 (Leidy et al. 2005)'))
r=gpd.GeoDataFrame(rows,crs=26910);co=gpd.read_parquet(P/'counties.parquet');two=co[co.name.isin(['Alameda','Contra Costa'])].union_all()
r['miles_in_counties']=r.intersection(two).length/MI
r.to_parquet(P/'reaches.parquet');r.loc[r.status=='unmeasured',['miles','miles_in_counties']]=np.nan
r.to_parquet(P/'reaches.parquet');r.to_crs(4326).round({'miles':2,'miles_in_counties':2}).to_file(R/'data'/'trout_reaches.geojson')
q=r.copy();x=[ (g.coords[0],g.coords[-1]) for g in r.to_crs(4326).geometry]
for (_,k),e in zip(q.iterrows(),x): print(k.status[:8].ljust(9),k.creek.ljust(24),round(k.miles,2),round(k.miles_in_counties,2),*[tuple(round(v,4) for v in t) for t in e])
print(r.groupby(['watershed','status'])[['miles','miles_in_counties']].sum().round(1))
