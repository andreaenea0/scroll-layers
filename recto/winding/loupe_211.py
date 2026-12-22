# SPDX-License-Identifier: MIT
"""How far does the curved proposal stay near a known PHerc. 211 surface?"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

from . import ink_loupe, patch_point, patch_reader
from . import folio_211 as f
from scroll_layers.scan import NativeScan

SCAN = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/volumes/20250821151803-9.362um-1.2m-113keV-masked.zarr"
CENTERS = (120,330,490,700,780,940,1120,1300)


def distance(points,grid):
    # continuous triangle surface distance restricted to nearest 16 cells
    a,b,c,d=grid[:-1,:-1],grid[1:,:-1],grid[:-1,1:],grid[1:,1:]
    cells=np.stack([a,b,c,d],-2).reshape(-1,4,3).astype(float)
    ref=points.reshape(-1,3)
    nearest=cKDTree(cells.mean(1)).query(ref,k=16)[1]
    aa,bb,cc,dd=cells[nearest].transpose(2,0,1,3)
    def dot(u,v):return np.sum(u*v,-1)
    def seg(x,y):
        edge=y-x
        t=np.clip(dot(ref[:,None]-x,edge)/np.maximum(1e-10,dot(edge,edge)),0.,1.)
        delta=ref[:,None]-(x+t[...,None]*edge)
        return dot(delta,delta)
    def tri(x,y,z):
        n=np.cross(y-x,z-x)
        norms=dot(n,n)
        projection=dot(n,ref[:,None]-x)
        valid=norms>1e-8
        for u,v in [(x,y),(y,z),(z,x)]:
            valid &= dot(np.cross(v-u,ref[:,None]-u),n)>=0
        return np.minimum.reduce([np.where(valid,projection**2/np.maximum(1e-8,norms),np.inf),seg(x,y),seg(y,z),seg(z,x)])
    return np.sqrt(np.min(np.minimum(tri(aa,bb,dd),tri(aa,cc,dd)),axis=1))


def fit(scan, pool, point):
    """Geometry only. The reader has no influence on the predicted grid."""
    src = ink_loupe.Sampler(scan, pool)
    mark, _ = patch_point.square(src, point[::-1], scan.shape, 448)
    _, _, _, _, full, _ = patch_reader.frame(mark)
    grid, _ = patch_reader.grid(mark, src, "curved")
    uv = np.moveaxis(np.indices((113,113)),0,-1)*4-224
    curved = patch_reader.interpolate(grid, uv, full+16)[...,::-1]
    plane = point + uv @ np.array(mark["axes"])[:,::-1]
    return curved.astype("<f4"), plane.astype("<f4")


def score(reference, point, grids):
    radial = np.linalg.norm(reference-point,axis=-1)
    result = {}
    for radius in (80,160,192):
        take = reference[radial <= radius]
        row = dict(n=len(take))
        for key, grid in zip(("curved","tangent"), grids):
            ds = distance(take, grid.astype(float))
            row[key] = dict(hits=[int((ds<=a).sum()) for a in (2,4,8)],
                            median=float(np.median(ds)), p95=float(np.percentile(ds,95)))
        result[str(radius)] = row
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh",type=Path)
    parser.add_argument("cache",type=Path)
    parser.add_argument("--fetch",action="store_true")
    args = parser.parse_args()
    mesh = np.stack([f.checked(args.mesh/(k+".tif"),h)
                     for k,h in zip("xyz", f.MESH_HASH)],-1)
    r = np.stack([f.section(mesh,z,f.COLS)[:,:2] for z in f.ZS])
    scan = NativeScan(SCAN,args.cache,fetch=args.fetch)
    with ThreadPoolExecutor(scan.workers) as pool:
        for j in CENTERS:
            ref = np.dstack([r[:,j-60:j+61], np.broadcast_to(f.ZS[:,None],(len(r),121))])
            point = np.rint(ref[80,60]).astype(int)
            grids = fit(scan,pool,point)
            print(json.dumps(dict(column_index=j, measurements=score(ref,point,grids)),
                             allow_nan=False),flush=True)


if __name__=="__main__":
    main()
