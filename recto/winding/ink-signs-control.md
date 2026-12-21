# Does an independent classifier recognize the published signs?

**The positive control passed.** Given the source teams' existing maps, the O5 classifier assigned the correct identities in 223 of 229 within-canvas comparisons. The [preselected measure](https://github.com/andreaenea0/scroll-layers/blob/0628603216be3fdd8b06c3320c10cc3cac2a6429/recto/winding/ink-signs.md#one-frozen-judge) gives each scroll equal weight and reached **97.94%**. No within-canvas shuffle out of 10,000 matched it (one-sided p = 1/10,001). These are the previously published maps. This number is **not an Ink Cube score**.

[Protocol and source credits](ink-signs.md) · [Judge](sign_judge.py) · [Input sampling](ink_signs.py) · [CT evaluation](sign_fields.py)

Pair choice asks a deliberately narrow question. Given two boxes and the two different letter identities, can the classifier assign them in the right order? Guessing from scratch is harder. Its top choice among 24 letters was correct in **28/52** boxes (53.85%). The 229 comparisons reuse signs. The permutation test shuffles identities across boxes within each canvas, preserving the original frequencies.

| Source map | Signs | Top choice correct | Pairs assigned correctly |
|---|---:|---:|---:|
| PHerc. 306B, de Meij | 2 | 1 | 1/1 |
| PHerc. 306B, Warner and Bodill | 9 | 5 | 34/34 |
| PHerc. 343, Nieuwlaar | 6 | 6 | 14/14 |
| PHerc. 211, Aranke | 11 | 4 | 46/50 |
| PHerc. 358, Pommeret | 10 | 5 | 43/43 |
| PHerc. 846A, Chen | 14 | 7 | 85/87 |

On the 17 signs with author-supplied boxes the counts were 11/17 and 54/54. On the 14 signs carrying the library's `prize_3d` flag they were 5/14 and 47/51 (96.00% with equal weight to the two scrolls with eligible pairs). These subsets overlap. The recognition check uses known positions and preselected interpretations. Even a high score does not establish that a person can read a new line.

## Reproduce the control

Start from [the Ink Cube Python environment](ink-cube.md#quick-check-on-pherc-841) and a new working directory for the data. Use Python 3.12. Install PyArrow, Pillow and OpenCV for Parquet and classifier input. Obtain the unmodified inference source and the three weights from [Chase Hendrick](https://github.com/ChaseHendrick/Scrolls/tree/6cf589978e16aaa3a6e139bf9a557eb9e67e6989/scripts/letters). Only the O5 runs in the [release manifest](https://github.com/ChaseHendrick/Scrolls/blob/6cf589978e16aaa3a6e139bf9a557eb9e67e6989/scripts/letters/letterclass-weights.json) are used. The download is approximately 747 MB. Our scoring command checks all seven SHA-256 digests before loading the classifier. Keep the weights under the original CC BY 4.0 terms.

```sh
python3 -m pip install pyarrow==21.0.0 Pillow opencv-python-headless
mkdir -p judge
curl -fL --retry 4 -o judge/icdar_train.py \
    https://raw.githubusercontent.com/ChaseHendrick/Scrolls/6cf589978e16aaa3a6e139bf9a557eb9e67e6989/scripts/letters/icdar_train.py
release=https://github.com/ChaseHendrick/Scrolls/releases/download/letterclass-v1
for run in cb128 cs128s0 cs128s1
do
    mkdir -p "judge/$run"
    for file in config.json model.pt
    do
        curl -fL --retry 4 -o "judge/$run/$file" "$release/letterclass-v1-$run-$file"
    done
done
python3 -m recto.winding.sign_judge sign-cache judge/icdar_train.py judge --fetch
```

The control uses [HercuLabels](https://huggingface.co/datasets/Dreamskid/herculabels/tree/28ad8b002915d8a24047deaa267b8fc5b3dbdda1), aggregated by Yohann Tschudi from the [six named sources](ink-signs.md#inputs). Confidence filters and orientations follow that fixed release. No prose or language model is loaded. Each grader run uses its own test-time scales. The three arrays of log probabilities are averaged and renormalized before scoring.

## Run the CT test separately

```sh
python3 -m recto.winding.sign_fields sign-cache sign-fields \
    --weights cache/argus-v3.pth --fetch
python3 -m recto.winding.sign_judge sign-cache judge/icdar_train.py judge \
    --predictions sign-fields
```

The 702 overlapping CT contexts make this a larger run. Use `--canvas 1` through `--canvas 6` on the first command to split the work, then run the second after all six are complete. Keep one dedicated output folder for this version and checkpoint. The runner resumes completed parts. Do not mix parts from other predictors or publish the local arrays. It samples the center, two displacements and a separate known-surface reference. Only the evaluator sees the public boxes, coordinates and normals. See [the decision rule](ink-signs.md#controls-and-decision) before interpreting the result.
