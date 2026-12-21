# Predicting up to three missing sheets between two known meshes

This experiment asks whether feeding information back from the opposite side of a gap helps recover its interior. It builds on [Scroll Between by HTC682](https://github.com/HTC682/scroll-between/tree/98a732025d8cf91cda78d758638b38d2959a72ac) and uses that project's **exact rays, thresholded M7 samples, held-out intersections and reference masks**. The requested number of sheets is an input. An assignment of two or three does not prove that the material has that many layers.

[Results on all 22 targets](interval-results.md) · [Generate a TIFXYZ review patch](interval-results.md#try-a-review-patch)

## What changes

[Intervals](intervals.py) estimates offsets in units of the local pitch. Start with profiles containing the expected number of interior bands. Spread the offsets across the mesh at six spatial scales, from 13 down to 0.85 grid steps, resolving nearest-band collisions and enforcing spacing after each pass. Reproject each reverse sheet into the forward rays, reversing the slot order. Use 45% of that discrepancy below 14 voxels and fall back to the forward estimate otherwise. A separate local correction uses the displacement between M7 and **both known boundaries**, interpolated by rank. All constants, including a +0.10 voxel forward offset, are fixed from development. The reverse projection changes the estimate itself. Scroll Between uses it to filter output.

## Scoring plan

- Develop on the first five brackets (8 targets) in the upstream `reproduce.CASES`. Freeze this solver before applying it to the next six brackets (14 targets, the transfer and extension groups). The public upstream scores and reference geometry were available in advance and we have already replayed the comparator. Some windings recur across brackets. This is a fixed follow-up evaluation, with no claim to independent or blind sampling.
- Primary metric is the **equal-target mean absolute error in full-resolution voxels**, on all valid intersections in the 14 follow-up targets. Count wins, pooled MAE, errors above eight voxels and hits within two. Preserve the same denominator for both methods. Repeat on the original Scroll Between supported mask. Report the eight development targets separately.
- PHerc. 1447 w058–062 has three predicted slots but only w060 can be scored. The neighboring-control cases without evaluation meshes do not contribute. A short ray error does not establish a correct entire winding, preserved ink, or new text.

## Run on a CPU

Use an isolated Python 3.12 environment. The external checkout supplies the sampling, reference solver and protocol. Its benchmark fetches a few GB of public data. Run in the Scroll Layers root.

```sh
git clone https://github.com/HTC682/scroll-between.git ../scroll-between
git -C ../scroll-between checkout --detach 98a732025d8cf91cda78d758638b38d2959a72ac
python3.12 -m venv .intervals
. .intervals/bin/activate
python -m pip install -r ../scroll-between/requirements.txt
export PYTHONPATH="$PWD/../scroll-between:$PWD"
python -m unittest -v recto.stack.test_intervals
python -m recto.stack.interval_study --cache cache --out intervals.csv
```

[Public data and credits](https://github.com/HTC682/scroll-between/blob/98a732025d8cf91cda78d758638b38d2959a72ac/DATA.md) cover PHerc. 139, PHerc. 1447 and M7. Consult [Vesuvius Challenge licensing](https://scrollprize.org/data#licenses) before using or sharing derived data. No meshes or scan files are included in this experiment.

### Upstream notice

The approach extends the ordered fit in Scroll Between. Below is the upstream notice for the method and code on which the experiment depends.

```
MIT License

Copyright (c) 2026 HTC682

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
