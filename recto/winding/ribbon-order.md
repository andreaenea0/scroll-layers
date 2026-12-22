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

## Run the search

Use the [five-mark setup](ribbon-846b-results.md#reproduce-the-two-lines) and a completed native render `full.npz` over the same graph. The original narrow-band cache has missing samples and the [search](ribbon_order.py) will refuse it. Full-support preparation is a separate step. Keep the per-window output local.

```sh
export OPENBLAS_NUM_THREADS=1
python3 -m recto.winding.sign_order
python3 -m recto.winding.ribbon_order scan full.npz judge/icdar_train.py judge order-fields.npz
python3 -m recto.winding.ribbon_order score wsm-data/boxes.json order-fields.npz
```

For another image, supply `sign_order.scores` with a column × row × class array of log probabilities, a two-dimensional array of candidate sign orders expressed as indices, and vectors of column and row positions. The transition scales assume native pixel spacing similar to this scan. Adjust spacing for a different script or acquisition before testing. Keep the same set of signs in every proposed order. Rankings across different sets would be confounded by class frequencies.

[Data and attribution](sign-846b.md). David de Meij, Brian Koenders, Vesuvius Papyrology Team, Vincent Lemonnier, HercuLabels, Angelotti et al., the Vesuvius Challenge teams, Argus contributors and Chase Hendrick. Original code MIT. Scan derivatives CC BY-NC 4.0.
