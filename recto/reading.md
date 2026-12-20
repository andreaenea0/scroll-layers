# Ink agreement after extending a surface

**The original trace and the depth correction were effectively tied.** Mean average precision (AP) rose by 0.065 percentage points, from 87.637 to 87.702. Half the regions gained and half lost. These results do not support claiming a general improvement in ink detection.

We ran the same frozen Reader V4 on both renders at all [24 locations fixed before growth](https://github.com/andreaenea0/scroll-layers/blob/0616b00b25856c3eab255d00ee2ef1c061f1a25e/recto/reading-plan.md). The reader had no access to the labels during inference. It may have seen these labels during its original training. The test measures agreement with existing annotations on PHerc. 139. It cannot establish the presence of new writing.

| Surface | Mean AP | Mean AUROC | Within two voxels |
|:---|---:|---:|---:|
| GrowPatch | 87.637 | 88.981 | 68.73% |
| GrowPatch + persistent refit | 87.702 | 89.095 | 67.11% |
| Published surface volume, for context | 90.596 | 92.126 | – |

AP measures how well the reader ranks ink ahead of the surrounding annotated background. Every region gets equal weight. The 2,077,666 supervised pixels include 877,127 marked as ink. These nearby pixels are highly correlated. On the full 345,600 target coordinates, **237,529** positions agreed with the registered surface within two voxels before correction and **231,923** afterwards. All 115,200 approved coordinates were unchanged in both methods. We checked the masks on every output.

On these five non-t2 windings the two-voxel fraction improved in 11 regions. Just five of those also improved in AP. The [20-window spatial test](spatial.md) used different windings, t2 registrations, longer extensions and a tapered geometry score. Its gains alone cannot tell a reader which proposal to trust here.

## By winding

| Winding | Regions | AP, published volume | AP, GrowPatch | AP, refit | AP increases | Within two voxels, GrowPatch → refit |
|:---|---:|---:|---:|---:|---:|---:|
| w035 | 6 | 92.64 | 84.13 | 84.07 | 3 | 56.98% → 55.80% |
| w039 | 4 | 86.49 | 86.07 | 85.85 | 1 | 70.43% → 65.62% |
| w040 | 6 | 88.46 | 85.81 | 85.83 | 4 | 70.79% → 70.72% |
| w041 | 3 | 94.25 | 93.40 | 94.18 | 2 | 67.17% → 61.89% |
| w044 | 5 | 91.80 | 91.83 | 91.90 | 2 | 79.94% → 80.66% |

## What failed

Region 1 is the largest miss. The median distance from a supervised reference pixel to the nearest point in the GrowPatch render is 12.81 voxels. Its AP falls from 93.63 on the published volume to 42.35 on GrowPatch and 41.94 after refitting. A small normal shift cannot recover a sheet that the proposal has stopped following. A large distance can also reflect registration error, so the distance alone does not establish a winding jump.

All 24 regions have both outputs. No lookup landed on the border of the reader crop. We kept many-to-one matches and large distances. Using the original GrowPatch positions for both lookups prevents a shift of the evaluation grid after correction. The largest AP increase was +3.07 points in region 19 and the largest loss was −3.30 points in region 3.

| ID | Winding | Supervised pixels | AP, published | AP, GrowPatch | AP, refit | Change | Match distance, median / P90 (voxels) |
|---:|:---|---:|---:|---:|---:|---:|---:|
| 0 | w035 | 102,400 | 94.44 | 94.70 | 93.75 | -0.96 | 0.88 / 2.00 |
| 1 | w035 | 102,358 | 93.63 | 42.35 | 41.94 | -0.42 | 12.81 / 22.32 |
| 2 | w035 | 94,198 | 93.40 | 92.84 | 93.88 | +1.04 | 1.28 / 3.68 |
| 3 | w035 | 86,596 | 92.66 | 96.14 | 92.84 | -3.30 | 1.13 / 2.66 |
| 4 | w035 | 46,236 | 91.82 | 92.08 | 92.89 | +0.81 | 1.10 / 2.42 |
| 5 | w035 | 51,228 | 89.90 | 86.66 | 89.14 | +2.48 | 1.39 / 2.97 |
| 6 | w039 | 102,063 | 80.50 | 78.32 | 78.16 | -0.16 | 0.87 / 2.36 |
| 7 | w039 | 102,271 | 91.42 | 89.32 | 88.38 | -0.94 | 0.91 / 2.10 |
| 8 | w039 | 85,807 | 91.10 | 92.58 | 92.22 | -0.36 | 1.05 / 2.45 |
| 9 | w039 | 53,799 | 82.94 | 84.07 | 84.65 | +0.58 | 1.38 / 2.66 |
| 10 | w040 | 101,016 | 95.17 | 96.07 | 95.41 | -0.66 | 0.59 / 1.10 |
| 11 | w040 | 102,400 | 93.90 | 88.91 | 90.66 | +1.74 | 1.08 / 2.15 |
| 12 | w040 | 94,052 | 95.78 | 89.55 | 90.25 | +0.70 | 3.35 / 30.01 |
| 13 | w040 | 91,294 | 90.10 | 92.31 | 93.19 | +0.89 | 1.53 / 5.06 |
| 14 | w040 | 83,822 | 61.86 | 54.30 | 51.51 | -2.79 | 1.33 / 8.05 |
| 15 | w040 | 83,274 | 93.93 | 93.70 | 93.94 | +0.24 | 0.73 / 1.89 |
| 16 | w041 | 102,400 | 97.94 | 98.14 | 98.12 | -0.02 | 0.77 / 1.98 |
| 17 | w041 | 102,087 | 92.42 | 90.21 | 92.51 | +2.30 | 0.55 / 1.07 |
| 18 | w041 | 77,919 | 92.39 | 91.87 | 91.92 | +0.05 | 4.61 / 13.72 |
| 19 | w044 | 100,708 | 88.63 | 89.93 | 93.00 | +3.07 | 0.95 / 2.52 |
| 20 | w044 | 99,277 | 89.11 | 90.79 | 90.59 | -0.20 | 1.52 / 3.72 |
| 21 | w044 | 89,142 | 89.66 | 87.46 | 85.89 | -1.57 | 1.93 / 3.64 |
| 22 | w044 | 72,049 | 94.94 | 93.24 | 93.64 | +0.41 | 0.59 / 1.77 |
| 23 | w044 | 51,270 | 96.66 | 97.74 | 96.35 | -1.38 | 0.48 / 1.09 |

[Full measurements and coordinate hashes](reading.json) · [Input definitions](reading-plan.json) · [Selection, controls and layer convention](reading-plan.md) · [Data credits](../DATA_SOURCES.md)

## Reproduce the reader comparison

Use the [fixed plan](reading-plan.md) to create the supplied band with `bench.build_case` and `bench.user_inputs`. Choose case index 32, layout `side`, kind `extend`, size 120, known 40. Use `13.0 * 9.4 / 9.362` as the nominal winding spacing for the auxiliary geometry score. The within-two count is independent of this value. Follow [the growth and refit instructions](carry.md#reproduction) with `N=120`.

Set `CT` to the [PHerc. 139 Zarr](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked.zarr/.zattrs) root without the `/.zattrs` suffix. Using the [December VC3D build](foldbridge.md#reproduce), render the original and revised grids separately.

```sh
vc_render_tifxyz --volume "$CT" --group-idx 0 --scale 1 --num-slices 28 --flip-normals \
  --segmentation grown/surface --crop-x 376 --crop-y 376 --crop-width 384 --crop-height 384 \
  --cache-gb 1 --tif-output baseline
vc_render_tifxyz --volume "$CT" --group-idx 0 --scale 1 --num-slices 28 --flip-normals \
  --segmentation persistent/refined.tifxyz --crop-x 376 --crop-y 376 --crop-width 384 --crop-height 384 \
  --cache-gb 1 --tif-output corrected
```

Use the [pinned Villa sources](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db/vesuvius) together with the [benchmark](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9) on the Python path. We used PyTorch 2.10 on CPU, NumPy, Pillow, SciPy, scikit-learn and the model dependencies. The following example also uses Zarr to access local copies of the arrays. Set `ID` to the region number and `RECTO` to this directory. Place the [checkpoint](https://huggingface.co/domenicor046/reader-v4) as `reader-v4.pth` in the working directory. Mirror the mesh, surface volume and labels at the relative paths in the manifest. Only the central tiles of the surface volume and annotation arrays are needed.

The scoring code below uses the same sampling, input normalization and target projection as our runs. It reads the published arrays directly. We cached the selected Zarr chunks and supervision planes locally. The training loss entry is unused at inference, and the checkpoint must load with every key matched.

```python
import os, json, hashlib, numpy as np, zarr
from pathlib import Path
plan=json.loads((Path(os.environ["RECTO"])/"reading-plan.json").read_text())
case=plan["cases"][int(os.environ["ID"])]
w=case["winding"]
source=plan["scans"][w]
assert hashlib.sha256(Path("reader-v4.pth").read_bytes()).hexdigest()==plan["weights_sha256"]
from vesuvius.ink_detection.models.model import make_model
from vesuvius.ink_detection.config import InkConfig
import torch
f=torch.load("reader-v4.pth",map_location='cpu',weights_only=True)
c=InkConfig.from_mapping({k:v for k,v in f["config"].items() if k!="loss"})
net=make_model(c)
print(net.load_state_dict(f["model"],strict=True))
net.eval()
print(sum(p.numel() for p in net.parameters()))
from vesuvius.ink_detection.inference.inference_runtime import TargetModel
net=TargetModel(net,input_pad_depth_to=getattr(c.model,"input_pad_depth_to",None)).eval()
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from sklearn.metrics import roc_auc_score,average_precision_score
from surfnet.common import tifxyz
from PIL import Image
def xyz_at(points,r,c):
    return np.stack([map_coordinates(ch,[r,c],order=1) for ch in np.moveaxis(points.astype(float),2,0)],axis=-1)
def common_lookup(points,grown,y,x,mask):
    rr,cc=np.where(mask)
    target=xyz_at(points,(rr+y-160+0.5)/20,(cc+x-160+0.5)/20)
    t=112+(np.arange(384)-191.5)*9.362/47.46
    grid=xyz_at(grown,*np.meshgrid(t,t,indexing="ij"))
    assert np.min(grid)>0 and np.min(target)>0
    dist,idx=cKDTree(grid.reshape(-1,3)).query(target)
    return dist,idx
def scores(y,s):
    return {"ap":float(average_precision_score(y,s)),"auc":float(roc_auc_score(y,s))}
def read_layers(dir):
    return np.stack([np.asarray(Image.open(dir/("%02d.tif"%j))) for j in range(6,23)])

def infer(a):
 assert a.shape==(17,384,384)
 lo,hi=np.percentile(a,[1,99])
 a=np.clip(a.astype(np.float32),lo,hi)
 v=a.astype(np.float64)
 med=np.median(v)
 mad=np.median(np.abs(v-med))
 assert mad>0
 z=((v-med)/(1.4826*mad)).astype(np.float32)
 with torch.inference_mode():
  u=net(torch.from_numpy(z[None,None]))
  assert u.shape==(1,1,384,384)
  return u[0,0].float().sigmoid().numpy()

first=infer(read_layers(Path("baseline")))
second=infer(read_layers(Path("corrected")))
y,x=case["center"]
region=np.s_[y-160:y+160,x-160:x+160]
def open_plane(kind):
    path=Path(source["labels"])/(w+"_"+kind+".zarr")/"0"
    return zarr.open_array(str(path),mode="r")[(14,)+region]>0
valid=open_plane("supervision_mask")
ink=open_plane("inklabels")[valid]
points=tifxyz.read(source["mesh"])[0]
grown=tifxyz.read("grown/surface")[0]
dist,idx=common_lookup(points,grown,y,x,valid)
print("G",scores(ink,first.ravel()[idx]))
print("carry",scores(ink,second.ravel()[idx]))
print("match median, p90",np.quantile(dist,[.5,.9]))
volume=zarr.open_array(source["surface_volume"]+"/0",mode="r")
published=infer(np.asarray(volume[6:23,y-192:y+192,x-192:x+192]))
print("official volume",scores(ink,published[32:352,32:352][valid]))
```

The study keeps the 384 × 384 field and the sampling depth convention fixed. It does not evaluate tiled whole-segment inference or train a new ink detector. Only numerical summaries are distributed.
