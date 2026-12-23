"""3DEP 1/3 arc-second DEM -> 12.5 m UTM 10N grid used by every raster layer."""
import numpy as np,rasterio
from rasterio.warp import reproject,Resampling
from rasterio.transform import from_origin
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data'
X0,Y1,RES,W,H=546000,4220000,12.5,7520,7840
T=from_origin(X0,Y1,RES,RES)
if __name__=='__main__':
    z=np.full((H,W),np.nan,'f4')
    for t in ('n38w123','n39w123','n39w122','n38w122'):
        with rasterio.open(D/'raw'/'dem'/f'{t}.tif') as s:
            a=np.full((H,W),np.nan,'f4')
            reproject(rasterio.band(s,1),a,dst_transform=T,dst_crs='EPSG:26910',dst_nodata=np.nan,resampling=Resampling.average,num_threads=4)
        z=np.where(np.isnan(z),a,z)
    print(np.isnan(z).sum(),np.nanmin(z),np.nanmax(z))
    np.save(D/'proc'/'dem.npy',np.nan_to_num(z,nan=0))
