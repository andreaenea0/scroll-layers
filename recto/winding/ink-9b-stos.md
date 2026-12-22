# Add the official STOS teacher to the PHerc. 9B test

[All 74 results](ink-9b-results.md) · [Per-site comparisons](ink-9b-sites.csv)

[OneSheet 74-site protocol](ink-9b.md) · [STOS adapter](ink_9b_stos.py) · [Villa model](https://github.com/ScrollPrize/villa/blob/728f25be9a086c530cfaed82836b3da0036dc1db/vesuvius/src/vesuvius/ink_detection/stos/model.py) · [Villa inference](https://github.com/ScrollPrize/villa/blob/728f25be9a086c530cfaed82836b3da0036dc1db/vesuvius/src/vesuvius/ink_detection/stos/infer.py)

## Comparison fixed before scoring

The two-reader experiment had already started. This comparison was added before scoring either method against the kit or running STOS on its data. We use **every site and exactly the same integer coordinates and CT bytes** as [Ink Cube](ink-9b.md). Both pipelines derive their spatial predictions only from the CT. No training or fine-tuning here. The [STOS model card](https://huggingface.co/scrollprize/stos/tree/38deedbfaee18939b94ecaac7fc7d9d2bd493e6a) explicitly lists PHerc. 9B among its training scans. None of the three checkpoints is assumed to be independent of these areas or of the pseudo-labels.

Use **axis-free Ink Cube with Argus v3** as the primary Scroll Layers run. Require higher mean per-site AP than both STOS configurations and wins in more than half the sites against each. Also show the paired differences, the same comparison with Reader V4, the pooled AP and AUC, and the same close-pair and fixed-recall measures. This is a separate question from whether Reader V4 fixes the original 9B loss.

## Inference details

Use the original STOS EMA teacher at update 100,000, linear head with field stride four. **128** uses the 128-voxel side specified in the checkpoint and covers the 128³ site using Villa's native stride-one bounding-box convention. Each 128³ input yields 125³ native logits so the end-flush start is just three voxels after the first. The eight origins are the Cartesian product of 64 and 67 in the 256³ crop. **256** uses one forward pass over the very same 256³ input as Ink Cube. It is an alternative window size for the same fully convolutional weights.

We use CPU float32 for STOS, the original Villa model file and its query function, the same 8 × 8 validity mask anchored to the global scan, the same byte scaling and the same Gaussian blending of logits with standard deviation one eighth the input side. The STOS linear head permits interpolation before the linear projection. Only the scored integer voxels are retained. The official command instead forms all logits then interpolates. Differences from floating-point order are possible. Uncovered points get probability zero. The [other two predictors](ink-9b.md) run in their default CPU bfloat16 mode.

## Run

After the [74-site setup](ink-9b.md), obtain the exact upstream `model.py` from the linked Villa revision. The adapter checks both SHA-256 digests, then imports the upstream file and loads the frozen weights.

```sh
curl -fL https://raw.githubusercontent.com/ScrollPrize/villa/728f25be9a086c530cfaed82836b3da0036dc1db/vesuvius/src/vesuvius/ink_detection/stos/model.py -o stos_model.py
for side in 128 256
do
    python3 -m recto.winding.ink_9b_stos cache sites --model stos_model.py --side "$side" --fetch
    python3 -m recto.winding.ink_9b_stos cache sites --side "$side" --score > "stos-$side.json"
done
```

Credit to the Vesuvius Challenge STOS and Villa authors, [OneSheet and the data contributors](ink-9b.md#reproduce). The upstream code and weights remain with their authors. Scroll Layers code MIT, derived measurements CC BY-NC 4.0.
