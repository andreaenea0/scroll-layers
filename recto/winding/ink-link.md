# Can neighboring searches resolve a winding together?

**Task.** A user wants to inspect the same piece of papyrus at several locations. A bright response can occur on another layer. We want the high-contrast sheet in each box to agree with the choices in nearby boxes. No marks on a layer, designated normals, or input surface are provided. The positions of the boxes are a substantial hint.

Use the [17 fixed requests](ink-box.md) and their unchanged 21 proposals. This plan follows the [corridor results](ink-window.md), the first failed transfer on PHerc. 211 at column 120 and part of the unscored computation on 9B. No 17-box score was examined before choosing this rule. This is a new selection experiment on previously studied material.

## Link the boxes

* Make a graph separately within each scroll. Join any two locations whose centers are at most 300 native voxels apart. Each node represents one 448³ CT box. Each choice is an entire proposed grid. Failed proposals are ineligible. Leave boxes with no options empty and score them as a miss.
* For every pair of candidate grids across an edge, take every eighth row and eighth column of valid grid positions on the first, starting at index zero. Project into the second camera. Measure the absolute distance along that camera's axis to the bilinear surface, requiring all four corners. Score a position by exp(−0.5 × (distance / 4)²). Missing, unsupported and out-of-bounds positions give zero. Repeat in the other direction. Divide the total by the number of sampled positions on both grids together, including points outside the overlap. If either sample is empty, the reward is zero.
* Select one proposal per node to maximize the sum of its [Ink Window ranking score](ink-window.md#fixed-procedure) divided by the best score at that node, plus **three times** the sum of edge rewards. A zero maximum yields zero unary reward. Solve the discrete maximum exactly on these small graphs. Keep fixed generation order 0, −6, +6 and so on to break local ties during elimination. At each step eliminate a lowest-degree remaining node, breaking ties by request index.
* Compare to independent Ink Box choices and the same graph with no unary score. As a secondary check replace the ink ranking score by box coverage to the fourth power, normalized as above. No fitting or rescoring of the reader.

## Evaluation

Use the [same normal-ray evaluation and per-scroll averages](ink-box.md#test) at every requested location. Publish all choices, failed cases, positive coverage, all-site coverage, largest connected area and adjusted AP. The unit is still one full chart in its own box. Overlapping sites can occur several times. No credit for the union with neighboring grids. Record severe misses with less than 40% of the reference sites hit.

For a **gain over independent selection**, require a higher equal-scroll mean adjusted AP, higher equal-scroll mean positive coverage, improvement in AP on at least two scrolls and fewer severe cases overall. To attribute the result to combining ink with overlap, also require higher mean AP than both graph controls. We will report negative outcomes. A joined single-grid export needs a separate evaluation.

[Credits and data](../../DATA_SOURCES.md) · [Code for generating the requests](ink_box_testbed.py). Original code MIT. Data and derived measurements CC BY-NC 4.0.
