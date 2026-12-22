# What do two clicks on a line buy?

The unrestricted [order search](ribbon-ordinal.md#upper-rectangle-lines-2-and-3) on PHerc. 846B missed its target even after correcting the depth of the sheet. Here a reader supplies the rough span of a line, the number of sign positions and any known gaps. [The program](ribbon_bracket.py) can compare proposed orders of a known set of signs. It never uses the widths, identities or individual locations of the interior signs to choose windows. It does use the two endpoint positions. The underlying CT reconstruction uses five surface marks elsewhere in the workflow.

## What changes

We simulate pointing at the centers of the first and last **sure** signs in each line. These are exact centers projected from the published geometry, so actual clicks could be less precise. There is one extra piece of information on line 2. Its eighth slot is skipped. There are no internal skips on lines 3, 6 or 7.

1. For each occupied slot, interpolate its center between the two endpoints by slot number. Average the 24-class probabilities at all nearby windows with normalized isotropic Gaussian weights. Only the window centers and the two clicks enter the weights. This lets a wide sign, a narrow sign or a small shift of the baseline move the evidence. There is no constraint preventing two slots from using the same evidence.
2. Sum the log of the resulting probability of each candidate sign in its assigned slot. Compare with all distinct orders on the same line, with repeated letters counted once per distinct sequence. Compare the sum over both lines with all combinations of orders. Count ties against the known order. Repeat the test omitting the two endpoints from scoring and shuffling only the interior signs.
3. Separately count how many of the 24ⁿ equally weighted strings score at least as well on each line. Split into halves for an exact count without keeping strings. This diagnostic can reward a preference for common letters. The primary comparison holds the actual multiset fixed. Report first choices among 24 with ties excluded.

All sign identities enter only during evaluation. No language model, corpus fitting, generated CT or inferred text is used. The hand annotations on this public page were aided by predicted ink. These tests are neither independent papyrologist assessments nor evidence of new text.

## Development on lines 2 and 3

We reused all 918 O5 windows from each of the two prior searches without moving or recomputing them. We first tried weighting by every known center, then interpolating between endpoints with three widths. For the ordinal graph these gave the following ranks, lower is better.

| Information | σ, pixels | Line 2 of 1,680 | Line 3 of 10,080 |
|---|---:|---:|---:|
| All centers | 34 | 20 | 52 |
| Endpoints and slots | 34 | 271 | 119 |
| Endpoints and slots | 56 | 118 | 253 |
| Endpoints and slots | 90 | 68 | 434 |

We selected **90** because both lines reached the best 5%. Because of this selection these are development numbers, including the joint results. There is no new pass of the earlier test without locations.

| Graph and view | Line 2 | Line 3 | Joint tail among 16,934,400 | Interior tail among 43,200 |
|---|---:|---:|---:|---:|
| CT, center | 308 | 91 | 0.559% | 0.435% |
| Ordinal, center | 68 | 434 | 0.775% | 0.907% |
| Ordinal −12 | 571 | 6,263 | 49.002% | 34.618% |
| Ordinal +12 | 352 | 2,791 | 19.294% | 22.940% |
| Constant | 1,680 | 10,080 | 100% | 100% |

The ordinal center is 131,288th overall, with 4 correct first choices out of 16. The exact interior joint rank is 392. The CT-only graph has a better joint fraction but misses the per-line threshold. [All counts](ribbon-bracket-upper.json).

## Locked transfer on lines 6 and 7

We have seen the geometry, the endpoints and the number and spacing of occupied slots on the [lower rectangle](ribbon-ordinal.md#lower-rectangle-result). Its geometry is considerably worse. Keep the ordinal-corrected graph and frozen O5. Evaluate every one of the 8 and 7 sure signs in the two lines. Use σ = 90 and exactly the same placement average in all three views. The fixed lattice has 44 columns starting at 256 in steps of 64, at rows 280 and 880 with offsets −56, 0, +56. Each square has side 352 with the usual 128 × 128 resampling. All 792 windows must have finite support. Any failure to supply a window fails the test.

Require both individual orders to be in the **best 5%**, joint fraction at most **1%**, a better joint fraction than either displacement control and all ties on the constant. As a separate guard against exploiting just the clicked signs, require the joint interior-only fraction to be at most **5%** and better than both displacements. The primary statistic uses the actual signs in all orders. We include the full-alphabet and first-choice diagnostics regardless of result. No substitution of another graph, width or line pair.

## Transfer result

**The test failed two requirements.** The joint score fell in the best 0.84% of 50,803,200 orders. Line 7 alone missed 5%, and restricting both lines to the interior signs worsened their joint fraction to 6.97%. All 792 windows were available. The [full record](ribbon-bracket-lower.json) includes the unrestricted-alphabet counts. The [decision rule](https://github.com/andreaenea0/scroll-layers/blob/5fdc3a6616ca9a43c575eb6c5aade760052276ee/recto/winding/ribbon-bracket.md#locked-transfer-on-lines-6-and-7) is unchanged.

| View | Line 6 of 20,160 | Line 7 of 2,520 | Joint rank | Joint fraction | Interior rank of 43,200 |
|---|---:|---:|---:|---:|---:|
| Center | 294 | 373 | 425,286 | 0.837% | 3,011 |
| −12 voxels | 13,717 | 1,975 | 41,248,430 | 81.19% | 34,917 |
| +12 voxels | 9,798 | 482 | 14,558,674 | 28.66% | 13,194 |
| Constant | 20,160 | 2,520 | 50,803,200 | 100% | 43,200 |

Both joint ranks beat both displaced controls. The centered view chose 3 of 15 labels first out of 24. Scoring only the interiors gave ranks of 37 of 720 on line 6 and 32 of 60 on line 7. These finite ranks compare orders of a supplied set of signs, including repetitions. The correct order was never the top prediction on either line. Even at [known centers](ribbon-ordinal.md#lower-rectangle-lines-6-and-7) the fixed judge picked only 4 of 15 first. No language model or guess about missing text enters the score.

## Reproduction

Use the [data and five-mark charts](ribbon-ordinal.md#run-the-two-reading-tests) and the [pinned O5 setup](ink-signs.md). The first two evaluations reuse the original log probabilities in the original window order. For the lower chart, scan first and score separately using the public annotations.

```sh
python3 -m recto.winding.ribbon_bracket check
python3 -m recto.winding.ribbon_bracket evaluate ct wsm-data work full.npz order-fields.npz
python3 -m recto.winding.ribbon_bracket evaluate ordinal wsm-data work full-ordinal.npz ord-fields.npz
python3 -m recto.winding.ribbon_bracket scan-lower lower.npz judge/icdar_train.py judge low-fields.npz
python3 -m recto.winding.ribbon_bracket evaluate lower wsm-data low lower.npz low-fields.npz
```

Source code MIT. [Vesuvius Challenge and David de Meij's PHerc. 846B work](sign-846b.md) and derived measurements under CC BY-NC 4.0. Classifier credit to Chase Hendrick. No text, data files or weights bundled.
