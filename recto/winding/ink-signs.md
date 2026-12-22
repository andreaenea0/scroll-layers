# From CT to the identity of a published sign

Can a classifier trained on photographs of other papyri tell two **already published** signs apart from a prediction on the original CT? A score can recover the location of ink while losing the shape of the strokes. This check asks whether enough information survives to distinguish different signs on the same canvas. No sign sequence, language model, unpublished reading or letter-level output is needed.

This plan precedes the recognition runs. We have inspected the public metadata, eligibility, alternatives, label counts, box geometry, orientations and crop counts. We have used some of these scrolls in other experiments. This is a new endpoint for the [existing Ink Cube predictor](ink-cube.md), evaluated on a small public set. It cannot certify human legibility.

[CT results](ink-signs-results.md) · [Positive control and reproduction commands](ink-signs-control.md)

## Inputs

Use the [HercuLabels signs](https://huggingface.co/datasets/Dreamskid/herculabels/tree/28ad8b002915d8a24047deaa267b8fc5b3dbdda1/letters/3d) and [catalogue](https://github.com/dreamskid/herculabels/blob/b08afb029450d8e4dfc5622f76b11527aaaefde2/README.md#letters-letters) by Yohann Tschudi with credit to each source below. Exclude PHerc. 846B because the Koenders source lacks a stated license. Keep every other row marked `sure` with exactly one candidate. Do not select by reader response, stroke coverage or the classifier. Six canvases give 52 signs and 229 within-canvas pairs with different identities.

| Scroll | Source | Signs | Different pairs | Data terms |
|---|---|---:|---:|---|
| 306B | [David de Meij](https://github.com/daviddemeij/pherc0306b-partial-letters-w040) | 2 | 1 | CC BY-NC 4.0 |
| 306B | [Warner and Bodill](https://github.com/SirProdigle/pherc0306b-first-letters) | 9 | 34 | CC BY-NC 4.0 |
| 343 | [Erwin Nieuwlaar](https://github.com/Nieuwlaar/pherc343-first-letters) | 6 | 14 | [CC BY-NC 4.0 for meshes and images](https://github.com/Nieuwlaar/pherc343-first-letters/blob/e8370f1f88a211166056df62ea6fcfffe4a1063e/README.md#licence) |
| 211 | [Priyank Aranke](https://github.com/priyankaranke/vesuvius-studio-multiscroll-cpt) | 11 | 50 | CC BY-NC 4.0 |
| 358 | [L. Pommeret](https://github.com/l-pommeret/PHerc0358-first-letters) | 10 | 43 | CC BY-NC 4.0 |
| 846A | [Jeff and David Chen](https://github.com/jeff-j-chen/HercUeNet) | 14 | 87 | Source scan terms apply. Separate asset license unverified. |

Some names come from the Vesuvius Challenge announcements. Some boxes were placed by the compiler from the published figures or derived from the author's tracing. In the results also separate the 17 signs with author-supplied boxes (`published` or `published_box_linked_to_announcement`) and the 14 signs carrying the library's `prize_3d` flag. This is inference only.

## One frozen judge

Run Chase Hendrick's [O5 classifier](https://github.com/ChaseHendrick/Scrolls/blob/6cf589978e16aaa3a6e139bf9a557eb9e67e6989/scripts/letters/icdar_train.py) with the three [letterclass-v1 checkpoints](https://github.com/ChaseHendrick/Scrolls/blob/6cf589978e16aaa3a6e139bf9a557eb9e67e6989/scripts/letters/letterclass-weights.json). The author reports training on [Hell-Char](https://github.com/ipavlopoulos/diachronic-greek-letterforms) photographs, without scroll data. We use the released weights under CC BY 4.0 and each run's own test-time scales. Average log probabilities and renormalize. No prose model, priors, extra orientation search, fine tuning or correction from the answers.

Use each published half-open canvas box, align display flips from the library and sample at 128 pixels on the longer side, preserving aspect ratio. Use pixel centers. Convert each crop separately from bright ink to a dark-on-light input using the [maplook convention](https://github.com/ChaseHendrick/Scrolls/blob/6cf589978e16aaa3a6e139bf9a557eb9e67e6989/scripts/letters/maplook.py), percentiles 2 and 98 and levels 151.5 and 65. Replace missing samples by the crop's median before scaling. A completely missing response is constant.

For signs A and B on one canvas with distinct labels a and b, count a win if

```
log P(a | A) + log P(b | B) > log P(b | A) + log P(a | B)
```

Count ties as half a win. Pool pairs within a scroll, then take the unweighted mean over the five scrolls. A fixed preference for one class cancels. Chance is 50%. Report pair counts by canvas and the fraction of individual signs whose top choice is correct among 24 classes. Pairs share signs. Do not treat 229 pairs as independent.

## Controls and decision

1. **Check the judge.** First score the authors' maps in the release's `pictures/` reading layers, with their published placement and display orientation. Test the mean pair score against 10,000 within-canvas label permutations, seed 20261221. Require a score above 50% and one-sided permutation p below 0.05. If this fails, treat recognition on CT as inconclusive.
2. **Raw CT.** Run the same [axis-free predictor](ink-panels.md) on 256³ uint8 crops, stride 192, with tent blending. The evaluator maps each point to the source TIFXYZ and to probes ±12 voxels along the local normal. It can ask for just the leaves needed for those locations. The predictor receives no mesh, normal or labels. The evaluator does know the published location and orientation, so success would not establish automatic discovery or reading of unknown text.
3. **Known surface.** Give the same Argus v3 reader the public mesh and written side. Render the 17 planes around that mesh with at least 48 canvas pixels of context around the box and use both orientations. This reference has access to geometry unavailable to the raw predictor.
4. **Primary CT check.** Require the center score above chance with the same permutation test and above the mean of the two displaced scores. Report both displacements and the known-surface reference regardless of outcome. A displaced probe can encounter other papyrus. Neither control is a labelled blank.

The [HercUeNet MIT license](https://github.com/jeff-j-chen/HercUeNet/blob/a68257843b676904ae260fd55d1b6f4a514761cc/LICENSE) covers software and associated documentation. We have not verified a separate grant for derived scan images. The PHerc. 343 authors also distinguish MIT code from scan-derived assets. Check the original terms before redistributing any data.

The [open CT data](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/LICENSE.txt) are used for challenge research under CC BY-NC 4.0. [Credits and Argus reader terms](../../DATA_SOURCES.md#ink-from-raw-ct-crops). The test releases code and aggregate scores only.
