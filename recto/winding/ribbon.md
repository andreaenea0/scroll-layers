# Follow both sides of a contact

Two adjacent windings look like one broad band for a short distance. Mark them once each while they are still separated. **Ribbon** traces them through the narrowing and out the other side. Review the two point collections in VC3D, especially after the split. Both proposals can move together onto a different pair.

[**Results on 256 sites**](ribbon-results.md) · [Tracker](ribbon.py) · [Local volume to XYZ](ribbon_trace.py) · [Sampling](ribbon_cases.py) · [Comparisons](ribbon_test.py)

## On a local volume

Use Python 3.12 with NumPy and SciPy. For a Zarr array install Zarr. The example uses **illustrative coordinates** in a local uint8 Z,Y,X array.

```sh
python3 -m pip install numpy scipy zarr
python3 -m unittest recto.winding.test_ribbon
python3 -m recto.winding.ribbon_trace scan.npy proposed \
    --inner 93 48 100 --outer 110 48 100 --travel 0 1 0
```

- Supply marks in **X Y Z** on the inner and outer turns. The line between them sets the depth direction. Point the travel vector along the sheet into the contact. Its depth component is removed. Use `--origin X Y Z` to identify the first voxel of a crop in the same frame.
- The example advances 144 voxels in a straight line. Nine neighboring sections supply texture. The half-width is 64 voxels. Decrease `--length` or change the frame if either layer leaves the strip. Use `--center 0.4` if separation is smallest 40% of the way along, or `--no-center` to remove that timing assumption. The default assumes one compression near the middle and separation at both ends.
- Choose a fresh output directory. Import `review.json` into VC3D as point collections. Orange is the inner hypothesis and cyan the outer. The collections keep every fourth point and the end. Use `--every 1` for all points. The dense `tracks.csv` includes the marginal standard deviation of each correction in profile samples. This omits common drift in the guide.
- CT contrast, pitch and width priors were chosen on PHerc. 332 at 9.596 µm. For a curved frame pass a float array with shape (9, steps, depths) at approximately one voxel per step to `track_ct(strip, [inner_index, outer_index])`. Keep CT intensities on the byte scale and depth increasing outward. The result has shape (steps, 2). The benchmark uses a curved frame.

## Try a real development case

Read the [source terms](https://dl.ash2txt.org/LICENSE.txt) and [CT license](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt) before fetching. Keep the samples, references and predictions local. The first command checks all 51 source lines and fetches CT ranges for section 16 only. The second uses its first contact in forward order. Use the resulting point file with the full-resolution scan. Omit `--scale 4` for a viewer already in the L2 frame.

```sh
python3 -m recto.winding.ribbon_cases cache332 --fetch --section 16
python3 -m recto.winding.ribbon_trace cache332 review332 --case 16 0 0 --scale 4
```

## How this works

Normalized 3D gradient votes estimate local slope. A broad neighborhood transports the pair midpoint. A narrower one contributes most to its changing width near contact. Each trajectory can then shift by up to nine samples. The algorithm weighs both shifts together in a 19 × 19 grid at each step. The two exterior CT profiles receive more weight near the center, where the space between sheets is hard to see. A forward and backward probability calculation combines the competing paths. It uses no far-end mark. Width and order are priors and can be wrong.

## Test fixed before scoring the remaining 256 sites

The reference is the [Vesuvius Challenge PHerc. 332 spiral study](https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/README.md), scan 20251211183505. Its **51 hand-traced scoring lines** contain interpolated samples. The study uses these lines for global winding scores. Here they select local windows and supply initial marks and reference depths. The [Windcon experiment](https://github.com/praysimanjuntak/windcon/blob/5c100102911d57968d034a42e44c53e40483d9b6/experiments/winding_inference/seed_rays_on_lines.py) also uses consecutive turns on these lines. Its winding-count metric is different.

1. Sort source JSON names, use L2 XYZ and the supplied axis. Intersect each tilted line with 6,144 angular bins per turn. Require two uniquely sampled consecutive turns. Keep 145 angular steps centered on a local gap minimum in [1,8) voxels, with both ends separated by 10–24. Require a gap of at least one throughout and median gaps of at least ten in the first and last eight rows. Restrict height spread to ten and radial travel from either entry midpoint to 52. Favor smaller central gaps when centers on the same line are closer than 144 XY voxels.
2. Use both travel directions as paired trials. Center the 129-sample depth axis on the two entry marks. Follow the common tilt of the reference sections with four additional axial planes on each side. The predictor receives the CT strip and two initial depths. The benchmark supplies the event location through its selection and framing. It does **not** test detection of contact, tracking through a fold or choosing the right initial marks.
3. Development used sections 16–20, 30 sites. All windows were selected and cached before confirmation. Section 0 has no qualifying sites. The remaining 45 nonempty sections give **256 sites, 512 directions**, including 135 sites with central gap below six voxels. Results from opposite ends and nearby sections are correlated.

**Primary measure.** Count an exit only if **both** tracks have median absolute error at most two voxels over their final eight rows. Require more successful directions and fewer errors over six voxels along the paths than both independent tensor tracking and the coupled guide alone. Report the two directions separately in the directional total, then count sites successful from either and from both ends. Include all predictions. An inference failure invalidates a run.

**Secondary measures.** Count individual exits and those over six. Count positions within two, over six, or closer to the opposite reference by more than two. The last measure is a warning about identity and cannot detect a swap at very small separation. Use every step except the two initial marks. Also score positions restricted to reference gaps below eight, the midpoint and the subset of sites with central gap below six. Report all sections, including losses.

**Controls.** Static depth, Farnebäck flow between adjacent CT profiles with reflected axial margins, and two independent 3D tensor paths have no timing prior. The guide alone has the same timing and separation information as Ribbon. The split ablation allows independent corrections to this same coupled guide. The no-center version retains ordering and a fixed width prior. All use identical CT and marks. We developed all settings on the same five sections. In development, the paired method recovered 28/60 double exits versus 16 for the guide and 13 for independent tensor paths. In the narrow zone, independent paths had more positions within two (3,211 versus 2,796 of 5,368).

```sh
python3 -m pip install opencv-python-headless
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m recto.winding.ribbon_cases cache332 --fetch
python3 -m recto.winding.ribbon_test cache332 --development
python3 -m recto.winding.ribbon_test cache332
```

All sections together request about 428 MB of CT byte ranges. Use a fresh cache and allow 1 GB of working space. The source digest combines the axis file bytes and the 51 binary SHA-256 digests in sorted order. Code uses NumPy 2.3.5, SciPy 1.16.3 and OpenCV 5.1.0 in our tests. Only OpenCV is needed for the optical-flow control in addition to the scientific Python dependencies.

## When both sheets are marked again after contact

Use four marks to test the **interior** for a different workflow. This supplies endpoint observations that are unavailable in the two-mark task. The [four-mark solver](ribbon_span.py) uses a symmetric motion cost, a guide transported from both ends, CT evidence on both flanks, and a soft gap of six samples at mid-trace. It conditions on both pairs of marks. For an existing 9 × 145 × 129 strip in ascending radial order:

```python
from recto.winding.ribbon_span import track_span

paths = track_span(strip, start, end)  # two profile indices at each end
```

Run the example in both-end mode, or supply two pairs of XYZ marks in the same order. For your own scan, the orientation of the profile interpolates between the lines joining each pair and its midpoint travels between their centers. The travel distance determines the number of steps. For the cached case the two marks at the far end come directly from the reference. Both sets of marks are excluded from scoring.

```sh
python3 -m recto.winding.ribbon_trace cache332 review-four --case 16 0 0 --both-ends --scale 4
python3 -m recto.winding.ribbon_trace scan.npy proposed-four \
    --inner 93 48 100 --outer 110 48 100 \
    --end-inner 96 192 100 --end-outer 111 192 100
```

The [four-mark test](ribbon_span_test.py) uses the same fixed sites. Design used sections 16–20 only. The two-mark confirmation run finished before this addition. We fixed the four-mark protocol before reading either set of confirmation scores.

- Count rows with **both layers within two voxels** over the central 33 rows, excluding all four marks. Compare against (i) a linear blend of two two-mark predictions made from opposite ends and (ii) that blend with the same soft narrowing schedule. Require more joint hits in the center and fewer individual errors over six in the entire interior than both controls. Include straight interpolation, the guide, a run with no time prior and sensitivity to assumed centers of 0.4 and 0.6.
- Count all 143 interior rows, sum both orientations by site for wins and losses and report every section. Perturbing the assumed contact position can move a trace to the wrong side. Both orientations of one case use the same physical marks and very similar data.
- On development the two-pass blend recovered 733/1,980 central rows, the tapered blend 977, the guide 1,072, and the full solution 1,192. The no-center version recovered only 628 rows. The site selection gives the center location in this experiment.

```sh
python3 -m recto.winding.ribbon_span_test cache332 --development
python3 -m recto.winding.ribbon_span_test cache332
```

## Credit

The Vesuvius Challenge team supplied the scoring lines and hand-placed umbilicus. The [PHerc. 332 CT](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0332/volumes/20251211183505-2.399um-0.2m-78keV-masked.zarr/2/.zarray) is from the Vesuvius Challenge Open Data bucket, CC BY-NC 4.0. Sampling uses trilinear interpolation. The source license for the reference lines is separate. No reference geometry, CT, fitted paths, text or ink labels are bundled.
