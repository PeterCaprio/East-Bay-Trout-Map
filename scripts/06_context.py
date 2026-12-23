"""Highways, and native-cell 3DEP maxima near each summit (used to check printed elevations)."""
import pyogrio,geopandas as gpd,rasterio,numpy as np,csv
from pathlib import Path
from shapely.geometry import box
D=Path(__file__).resolve().parents[1]/'data'
g=D/'raw'/'tran'/'TRAN_California_State_GDB.gdb'
r=pyogrio.read_dataframe(g,layer='Trans_RoadSegment',bbox=(-122.5,37.2,-121.3,38.15),where="tnmfrc IN (1,2)")
print(r.tnmfrc.value_counts().to_dict());r=r[['interstate','state_route','us_route','tnmfrc','geometry']].to_crs(26910);r.to_parquet(D/'proc'/'roads.parquet')
pk={'Mount Diablo':1,'North Peak':1,'Eagle Peak':1,'Las Trampas Peak':1,'Vollmer Peak':1,'Round Top':1,'Redwood Peak':1,'Brushy Peak':1,'Mission Peak':1,'Monument Peak':1,'Mount Allison':1,'Rose Peak':1,'Cedar Mountain':1,'Mount Hamilton':1,'Copernicus Peak':1,'Mount Isabel':1,'Mount Day':1,'Mount Lewis':1,'Eylar Mountain':1,'Black Mountain':1,'Sunol Peak':1,'Maguire Peaks':1,'Ramage Peak':1,'Wiedemann Hill':1,'Discovery Peak':1,'Mount Mocho':1,'Grizzly Peak':1,'Mount Olympia':1,'Briones Peak':1,'Rocky Ridge':1}
for q in csv.DictReader(open(D/'raw/gnis/Text/DomesticNames_CA.txt',encoding='utf-8-sig'),delimiter='|'):
    if q['feature_name'] in pk and q['feature_class'] in('Summit','Ridge') and q['county_name'] in('Alameda','Contra Costa','Santa Clara'):
        la,lo=float(q['prim_lat_dec']),float(q['prim_long_dec'])
        if not(37.25<la<38.1):continue
        with rasterio.open(D/'raw/dem'/f"n{int(la)+1}w{int(-lo)+1}.tif") as s:
            m=s.read(1,window=s.window(lo-.0035,la-.003,lo+.0035,la+.003)); 
            i,j=np.unravel_index(m.argmax(),m.shape);x,y=s.transform*(s.window(lo-.0035,la-.003,lo+.0035,la+.003).col_off+j,s.window(lo-.0035,la-.003,lo+.0035,la+.003).row_off+i)
        print(q['feature_name'],q['county_name'],la,lo,'3DEP ft',round(float(m.max())*3.28084),round(y,4),round(x,4))
