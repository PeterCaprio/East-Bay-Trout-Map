"""Habitat classes and water on the 12.5 m grid. Fine-scale map (CDFW ds3206) inside the two counties, CALVEG outside."""
import numpy as np,geopandas as gpd,pandas as pd,pyogrio,warnings,importlib
from rasterio.features import rasterize
from pathlib import Path
from shapely.geometry import box
warnings.filterwarnings('ignore')
import sys;sys.path.insert(0,str(Path(__file__).parent));g0=importlib.import_module('00_dem');T,W,H=g0.T,g0.W,g0.H
D=Path(__file__).resolve().parents[1]/'data'
CL=dict(redwood=1,evergreen=2,liveoak=3,valleyoak=4,blueoak=5,riparian=6,chaparral=7,scrub=8,grass=9,nonnative=10,marsh=11,farm=12,urban=13,water=14)
def alcc(m,l):
    h=lambda *k:any(x in m for x in k)
    if m=='Water' or h('Mudflat/Dry Pond') : return 'water'
    if m=='Tidal Mudflat': return 'water'
    if h('Sequoia sempervirens'): return 'redwood'
    if h('Umbellularia','Arbutus','Acer macrophyllum','(tree) Alliance','kelloggii Alliance','Pinus coulteri'): return 'evergreen'
    if h('Quercus agrifolia Alliance','Aesculus') : return 'liveoak'
    if m=='Forest Fragment': return 'liveoak'
    if h('Quercus lobata Mapping'): return 'valleyoak'
    if h('Quercus douglasii','Quercus (agrifolia','Pinus sabiniana','Juniperus'): return 'blueoak'
    if l.startswith('Riparian') or l in('Aquatic Vegetation',): return 'riparian'
    if l=='Pine/Cypress' and h('attenuata','sargentii'): return 'chaparral'
    if l in('Eucalyptus','Non-native Forest','Pine/Cypress') or 'Non-native Forest' in m: return 'nonnative'
    if l in('Tidal Wetland','Freshwater Herbaceous Wetland'): return 'marsh'
    if l in('Shrub','Non-native Shrub'):
        return 'chaparral' if h('Adenostoma','Arctostaphylos','Ceanothus','Cercocarpus','Quercus','Prunus') else 'scrub'
    if l in('Vineyard','Orchard or Grove','Row Crop','Intensively Managed Hayfield') or h('Nursery'): return 'farm'
    if l in('Developed','Major Road','Barren and Sparsely Vegetated'): return 'urban'
    return 'grass'
CW=dict(RDW='redwood',DFR='redwood',MHC='evergreen',MHW='evergreen',PPN='evergreen',KMC='evergreen',SMC='evergreen',COW='liveoak',VOW='valleyoak',BOW='blueoak',BOP='blueoak',JUN='blueoak',
 VRI='riparian',MRI='riparian',CRC='chaparral',MCH='chaparral',MCP='chaparral',CPC='chaparral',CSC='scrub',SGB='scrub',ASC='scrub',AGS='grass',PGS='grass',EUC='nonnative',SEW='marsh',FEW='marsh',WTM='marsh',URB='urban',BAR='urban',LAC='water',EST='water',MAR='water',RIV='water')
bb=box(546000,4122000,640000,4220000);out=np.zeros((H,W),'u1');bl=gpd.GeoSeries([bb],crs=26910)
def burn(g,k,base=0): return rasterize(zip(g,k),out_shape=(H,W),transform=T,fill=base,dtype='u1')
for d,l in [('cv','CentralValley'),('cc','CentralCoast')]:
    p=D/'raw'/d/f'S_USA.EVMid_R05_{l}.gdb';crs=pyogrio.read_info(p)['crs']
    c=pyogrio.read_dataframe(p,bbox=tuple(bl.to_crs(crs).total_bounds),columns=['CWHR_TYPE','CWHR_LIFEFORM']).to_crs(26910)
    k=c.CWHR_TYPE.fillna('').map(CW)
    miss=c.CWHR_TYPE[k.isna()].value_counts().to_dict(); print(l,'other ->farm:',miss)
    a=burn(c.geometry,k.fillna('farm').map(CL)); out=np.where(a>0,a,out)
v=pyogrio.read_dataframe(D/'raw'/'veg'/'ds3206.gdb',columns=['MapClass','ENHANCED_LIFEFORM','Acres']).to_crs(26910)
v['k']=[alcc(m,l) for m,l in zip(v.MapClass,v.ENHANCED_LIFEFORM)]
print(v.groupby('k').Acres.sum().round(0))
a=burn(v.geometry,v.k.map(CL)); out=np.where(a>0,a,out)
w=gpd.read_parquet(D/'proc'/'waterbody.parquet')
ar=pd.concat([pyogrio.read_dataframe(D/'raw'/f'nhd0{h}'/f'NHDPLUS_H_180{h}_HU4_GDB.gdb',layer='NHDArea',bbox=(-122.6,37.2,-121.3,38.2),columns=['GNIS_Name','FType']) for h in '54'])
print(ar.groupby('FType').size().to_dict())
import json
fw=[pyogrio.read_dataframe(D/'raw'/f'nhd0{h}'/f'NHDPLUS_H_180{h}_HU4_GDB.gdb',layer='NHDWaterbody',bbox=(-122.6,37.2,-121.3,38.2),columns=['GNIS_Name','FType','AreaSqKm']) for h in '54']
wb=pd.concat(fw); print(wb.groupby('FType').AreaSqKm.agg(['size','max']))
keep=pd.concat([ar[ar.FType.isin([312,445,460,493,364])],wb[wb.FType.isin([390,493,436])]]).to_crs(26910)
m=burn(keep.geometry.force_2d(),np.full(len(keep),14)); out=np.where(m==14,14,out)
print('empty',(out==0).mean()); np.save(D/'proc'/'cover.npy',out)
