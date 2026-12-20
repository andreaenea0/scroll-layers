# Can an ink reader use a reconstructed winding?

[Scoring code](layer_test.py) · [Frozen CT reconstruction](https://github.com/andreaenea0/scroll-layers/tree/9781cc90fb1b2ed724a0530cee9c5f76b9282f61/recto/stack) · [Public label and mesh paths](../reading-plan.json) · [Credits](../../DATA_SOURCES.md)

We are fixing this comparison before running Reader V4 on these winding predictions. The geometry tests compare surfaces with other traces. Here we instead ask whether a fixed ink reader ranks known ink above annotated background when the entire target winding is withheld from the reconstruction.

## Cases and limitations

Use PHerc. 139 at 9.362 µm. Each prediction uses only the two surrounding numbered meshes, M7 and raw CT. The [first 24 regions](../reading-plan.md) and [six follow-ups](../flow/windows.md) were already used in a different experiment on short, partially traced extensions. We knew their labels and previous results. The reader may have seen the labels during training. This is a new reconstruction task on familiar public material, with no claim of independent ink truth, new letters or success on an unknown scroll.

The global peak gate accepts four intervals covering 27 regions on w035, w039, w040 and w044. They contain **2,128,316 supervised pixels**, of which 924,970 are labeled ink. The gate declines the interval around w041. Report those three abstentions and the fraction of all 30 cases offered to the reader. Do not substitute any other cases.

## Outcome

The primary result is the change in mean average precision (AP), weighting the 27 accepted regions equally, between the original two-flank `review` estimate and `ridge`, the same estimate refined with native CT. Report per-case gains and losses. For a consistent benefit require an increase in the overall mean and improvement on more than half of the cases. If a render or prediction fails, score it as zero after checking input integrity. Keep the others. Also show the average treating the three declined cases as zero for the gated pipeline.

Secondary comparisons use the same chart, CT directions and Reader V4. Include `local` and `local_ridge`, the midpoint, and samples at the lower and upper endpoints as controls for neighboring sheets. Report per-winding means, AUROC, supervision and support counts. Use scikit-learn's non-interpolated AP. Nearby pixels are highly correlated. Average precision depends on the prevalence of annotated ink in the evaluation region.

## Alignment and layers

- The fixed table `SITES` in [the scorer](layer_test.py) gives the original region ID, winding, annotation center and center on the lower mesh. IDs 24–29 are the additional six cases. We used the known physical locations to select **where to evaluate**. For each center take the nearest active midpoint vertex to the reference center in XYZ. This does not seed a surface. The two-flank reconstructions cover their whole proposed grids before selecting a reader window.
- Use a 384 × 384 chart in lower-mesh coordinates with 20.4999 native pixels per grid interval. Interpolate the common bracket direction bilinearly and normalize. Locate each candidate by its actual triangles in the same chart. Use a valid bracket and complete mesh cell. Sample 17 layers at offsets `−(j + 0.5)` for j from −8 to 8. Use trilinear CT interpolation and round to uint8. The orientation and half-step were checked using the five public reference surfaces. Every sixth pixel on each axis in the first window on each winding gave correlation above 0.999 with the published 17 layers.
- Clip valid intensities to their first and 99th percentiles. Subtract their median, divide by 1.4826 times their median absolute deviation and use zero for missing inputs after normalization. Apply the same frozen Reader V4 once per render. No label, target mesh surface or external patch enters those forward passes.
- For scoring only, map each supervised pixel of the central 320 × 320 reference square via the non-T2 mesh at pixel centers to the nearest valid sample of the **common midpoint chart** in 3D. Hold this lookup fixed for all seven methods. Keep repeated, distant and boundary matches. A missing prediction ranks below all supported scores. Include every supervised pixel. Give zero AP to a case with no predictions. Report the 50th, 90th and 99th percentiles of registration distance. A poor lookup or an incomplete bracket can affect all seven readers.

## Run

Use the [pinned Villa model code](https://github.com/ScrollPrize/villa/tree/728f25be9a086c530cfaed82836b3da0036dc1db/vesuvius) with its dependencies on the Python path, PyTorch 2.10 CPU, SciPy, NumPy, Zarr and scikit-learn. Download [Reader V4](https://huggingface.co/domenicor046/reader-v4). Its SHA-256 must match the [manifest](../reading-plan.json). Supply the [public labels](https://huggingface.co/buckets/scrollprize/datasets/tree/ink_9um/labels/native9-scrollprizeorg-21slices) and [reference meshes](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/index.html) with the relative paths in that file intact. The scorer uses plane 14 of each native ink and supervision array. Only numerical summaries are distributed.

```sh
python3 -m pip install -r recto/flow/requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 -m recto.stack.layer_test scores \
  --weights reader-v4.pth --labels datasets --mesh public-bucket --fetch cache
```

Add `--winding 35` to run a single winding. Each invocation needs a new output directory. With a populated cache use `--offline cache`. Use `--ct volume.zarr` or `--m7 prediction.zarr` only with complete local arrays.
