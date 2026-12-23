import pyogrio,pandas as pd,geopandas as gpd,numpy as np,sys,warnings
warnings.filterwarnings('ignore')
from pathlib import Path; D=str(Path(__file__).resolve().parents[1]/'data')
b=(-122.55,37.1,-121.35,38.2)
out=[];cat=[]
for h in '54':
    g=f'{D}/raw/nhd0{h}/NHDPLUS_H_180{h}_HU4_GDB.gdb'
    f=pyogrio.read_dataframe(g,layer='NHDFlowline',bbox=b,columns=['GNIS_Name','LengthKM','FType','FCode','NHDPlusID'])
    v=pyogrio.read_dataframe(g,layer='NHDPlusFlowlineVAA',read_geometry=False,columns=['NHDPlusID','StreamOrde','FromNode','ToNode','HydroSeq','LevelPathI','PathLength','TotDASqKm','Divergence','TerminalPa'])
    out.append(f.merge(v,on='NHDPlusID',how='left').to_crs(26910))
    c=pyogrio.read_dataframe(g,layer='NHDPlusCatchment',bbox=b,columns=['NHDPlusID','AreaSqKm']).to_crs(26910)
    p=None
    for m in range(1,13):
        t=pyogrio.read_dataframe(g,layer=f'NHDPlusIncrPrecipMM{m:02d}',read_geometry=False,columns=['NHDPlusID',f'PrecipMM{m:02d}']).set_index('NHDPlusID').iloc[:,0]
        p=t if p is None else p+t
    c['ppt_mm']=c.NHDPlusID.map(p)/100
    cat.append(c)
f=pd.concat(out);c=pd.concat(cat)
f['geometry']=f.geometry.force_2d()
f.to_parquet(D+'/proc/flow.parquet');c.to_parquet(D+'/proc/catch.parquet')
print(len(f),len(c),c.ppt_mm.describe())
