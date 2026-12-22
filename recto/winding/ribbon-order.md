# Can we distinguish the order of eight known signs without their boxes?

The [earlier test](ribbon-846b-results.md) used the published sign boxes. Even a picture of the available samples scored 79/106 in a pair test. We now ask whether a **sequence** carries enough information to be found in an image of a line. The tool scans every possible placement on a fixed lattice, giving the same freedom to all rival orders. It can compare proposed orders of a set of signs on a flattened ink map.

This is a **development test** on the same pair of PHerc. 846B lines. We know the general location and approximate spacing from public positions. We looked at the geometry to choose a band covering the lines and windows lying fully inside it. Each line contains eight sure signs and additional uncertain positions. We know the earlier pair results. These rules and the search code precede scoring the order of either line. This is retrieval among permutations of a known multiset. The input specifies which signs to look for.

## Fixed inputs

Use the original five-point CT graph [pinned in the first test](ribbon-846b.md). Complete the native CT support at all 42 offsets and use the 0 and ±12 Argus v3 views. The line search receives no sign locations, box dimensions, true depth or mesh. Nominal row centers are 350 and 866 in the estimated flattened image. Each gets the same 153 squares of side 352. Sample 51 column centers, starting at 288 with stride 64, at each of three row offsets −56, 0 and 56. Require every sampled pixel in every window. Run [frozen O5](ink-signs.md) on the 128 × 128 resampling of each square.

## Fixed comparison

1. Save a table of 24 log probabilities at each window in each view before opening the annotations. Use O5's ordinary contrast mapping for each window.
2. In evaluation use only line number, certainty, position in line and published identity. Never feed an identity or order to the scanner. No output strings, glyph images, new readings or language model.
3. Enumerate **all distinct orders** of each line's eight sure signs, 1,680 for line 2 and 10,080 for line 3. Treat the two lines separately. Place signs from left to right with a gap of 192–832 pixels. Give most weight to one-character gaps and a smaller peak to one omitted sign. Allow movement up and down between adjacent windows. Use the same fixed transition matrix for every sequence. **Sum** over possible placements. Windows contribute the frozen probability with a uniform floor of 1/240 added, raised to 0.75. See [the exact rule](sign_order.py).
4. Report conservative rank (number of orders at least as good as the known one, including ties), rank fraction and joint tail fraction. The joint statistic is the sum of the two log likelihoods, compared with every pair of orders. Require **each center rank in the top 5%**, joint fraction at most **1%**, and a smaller joint fraction than each depth control. A constant field must give all ties. No threshold changes after looking.
5. The null hypothesis treats orders of each multiset as exchangeable. This checks how a specified sequence compares with scrambled alternatives and gives no probability that a transcription is correct. The same two images are used many times. There is no independent sample of sixteen pages.

## What survives when every window has full CT support?

The [fixed square test](ribbon-846b-results.md#follow-up-fixed-before-scoring-full-support) missed one requirement. On the CT graph, the O5 classifier placed only **3 of 16** correct identities first among 24 alternatives. We required at least four. All three are among the eleven signs marked confirmed in the published data.

| Input | Correct pairs out of 106 | First choices | One-sided permutation p | Pairs on 11 confirmed signs |
|---|---:|---:|---:|---:|
| CT graph, center | 81 | 3 | 0.0074 | 36 / 50 |
| −12 voxels | 46 | 1 | 0.7301 | 24 / 50 |
| +12 voxels | 71 | 0 | 0.0722 | 32 / 50 |
| Constant | 53 | 0 | 1.0000 | 25 / 50 |

The pair score held up when we removed the varying support and sign-specific window shapes that had helped in the [original experiment](ribbon-846b-results.md). All 262,144 resampled pixels in **each** view came from complete windows. The 16 known centers still come from the published mesh. Testing identity at a known center is easier than locating a sign. [Aggregate counts and acquisition checks](ribbon-square-ct.json).

### How to complete the scan

The [planner](ribbon_complete.py) projects all 42 samples per site and requests the native CT voxels needed for trilinear interpolation. It can reuse a previous band or stage everything from the public scan. It never pads an absent profile with another sheet. Of 4,175,457 sites inside the CT graph all now have full profiles. The 1,008 calls to the frozen reader took 1,181 seconds including sampling and flattening checks on a single CPU worker after staging. Each correction needs a new footprint, so assign it a fresh cache. Leave the rendering and class fields on local storage.

## Order result with five marks and CT alone

**The test failed.** The joint fraction was 9.63%, above the required 1%. It was smaller than for either displaced view, but neither line reached the top 5% on its own. A response to ink at known positions did not give reliable ordering without those positions.

| View | Line 2 rank of 1,680 | Line 3 rank of 10,080 | Joint rank of 16,934,400 | Joint fraction |
|---|---:|---:|---:|---:|
| CT graph, center | 655 | 982 | 1,631,541 | 9.63% |
| −12 voxels | 691 | 2,252 | 4,558,042 | 26.92% |
| +12 voxels | 1,542 | 1,770 | 7,514,897 | 44.38% |
| Constant | 1,680 | 10,080 | 16,934,400 | 100% |

[Exact counts](ribbon-order-ct.json) · [Search fixed ahead of the run](https://github.com/andreaenea0/scroll-layers/blob/d1d1498da57d08d0167e7e62edefa493cb0be602/recto/winding/ribbon-order.md) · [Second graph and fixed test](ribbon-ordinal.md#fixed-downstream-question)

The 918 classified windows came entirely from measured CT profiles. The constant control tied for every permutation. No sign-specific scores or proposed readings are published here.

## Run the search

Use the [five-mark setup](ribbon-846b-results.md#reproduce-the-two-lines) and a completed native render `full.npz` over the same graph. The original narrow-band cache has missing samples and the [search](ribbon_order.py) will refuse it. Use the same reader and judge weights as in that setup. Drop the `--base band-cache` arguments if you have only staged the quarter-scale volume.

```sh
export OPENBLAS_NUM_THREADS=1
python3 -m recto.winding.ribbon_complete work work/graph.npy full-cache --base band-cache --fetch --weights cache/argus-v3.pth --output full.npz
python3 -m recto.winding.ribbon_square wsm-data work full.npz judge/icdar_train.py judge
python3 -m recto.winding.sign_order
python3 -m recto.winding.ribbon_order scan full.npz judge/icdar_train.py judge order-fields.npz
python3 -m recto.winding.ribbon_order score wsm-data/boxes.json order-fields.npz
```

For another image, supply `sign_order.scores` with a column × row × class array of log probabilities, a two-dimensional array of candidate sign orders expressed as indices, and vectors of column and row positions. The transition scales assume native pixel spacing similar to this scan. Adjust spacing for a different script or acquisition before testing. Keep the same set of signs in every proposed order. Rankings across different sets would be confounded by class frequencies.

[Data and attribution](sign-846b.md). David de Meij, Brian Koenders, Vesuvius Papyrology Team, Vincent Lemonnier, HercuLabels, Angelotti et al., the Vesuvius Challenge teams, Argus contributors and Chase Hendrick. Original code MIT. Scan derivatives CC BY-NC 4.0.
