# New window test on PHerc. 139

[See all 20 outcomes and four comparisons in the CT](spatial.md). The [original selection plan](https://github.com/andreaenea0/scroll-layers/blob/290efbd3f9b0a7185975a32d79d6db91dd131772/recto/windows.md) remains available.

**Question.** Does a persistent CT depth correction improve GrowPatch at sites outside the public comparison? We selected 20 disjoint square windows on the four registered meshes already used in [the paired comparison](refit.md). The [fixed coordinates](windows.json) and [solver](https://github.com/andreaenea0/scroll-layers/tree/62999b65937f224ac2800589f47b1be9818d03fa/recto) are released before scoring the new runs.

Each winding contributes one 320 × 320 target and four 160 × 160 targets. Together these make 819,200 target positions. Every target has a measured band of 40 columns on the left. The complete windows are disjoint in the reference grid of each winding. They exclude every window generated from both benchmark configurations, including those outside the authors' reported subset. Nearby windings may cover neighboring tissue in the scan. This tests spatial transfer within a scroll.

The primary comparison uses **GrowPatch followed by `--carry` versus the identical GrowPatch proposal**. The secondary method is `--calibrate` on that same proposal. The main outcome is the change in mean score across all 20 cases using the original evaluator, each case weighted equally. Report counts improved, area-weighted scores, missed or distant fractions and all losses as well. A failed proposal counts as zero. There is no selection of a method per case.

## Select the windows

Use [the same benchmark revision and environment](refit.md#reproduce-one-trial-or-the-full-set). Generate all cases with `benchmark/cases.yaml` in `../main` and `benchmark/cases_ctx64.yaml` in `../ctx`. Run the following in the benchmark checkout, using NumPy's default generator. Coordinates are selected by grid validity alone, before tracing. The selection uses the authors’ [non-overlapping window function](https://github.com/nestorvfx/RectoLocalScrollSolvers/blob/54435f432b755469c4214105037507f667dd18f9/surfnet/eval/cases.py).

```python
from pathlib import Path
import numpy as np
from surfnet.common import tifxyz
from surfnet.eval.cases import place_blocks
from surfnet.infer.correct import _to_model_grid
from surfnet.data.sheet import CELL_UM
import json
rng = np.random.default_rng(20261220)
for w in range(56,60):
    surface=f"0139_w{w:03d}"
    root=Path("../main/surfaces")/surface
    P0,V0,_=tifxyz.read(root/"gt")
    _,V,_,_=_to_model_grid(P0,V0,{},CELL_UM/9.362)
    for folder in ("main","ctx"):
        for file in sorted(Path("..",folder,"cases").glob(surface+"__*/case.json")):
            c=json.loads(file.read_text())
            i,j=c["origin"]
            n=c["extent"]
            V[i:i+n,j:j+n]=False
    print(surface,V.shape,int(V.sum()))
    for size,count in ((320,1),(160,4)):
        n=size+104
        for i,j in place_blocks(V,n,count,rng):
            V[i:i+n,j:j+n]=False
            print(json.dumps([surface,size,i,j]))
```

With a target width `size`, the complete window has side `size + 104`. In window coordinates the known strip occupies rows 52 through `size + 51` and columns 12 through 51 inclusive. The target starts at (52, 52). Use `bench.build_case` and `bench.user_inputs` with the recorded origin, spacing and case definition. The 320-cell window has case index 31 and location 0. The four 160-cell windows have case index 30 and locations 1 through 4. Follow [the same growth and scoring protocol](refit.md#reproduce-one-trial-or-the-full-set) with both options, keeping each output separate.

[CT, model and mesh credits](../DATA_SOURCES.md) · [Benchmark](https://github.com/nestorvfx/RectoLocalScrollSolvers/tree/54435f432b755469c4214105037507f667dd18f9/benchmark)
