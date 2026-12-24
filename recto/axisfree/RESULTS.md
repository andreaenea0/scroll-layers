# Scores in full

Every number comes from [score.py](score.py). Reference vertices come from public meshes. Every connected piece gets the winding number that suits them best, the same way for every tool. Nothing else is fitted to them. *Clear* vertices have no other winding within 6 voxels along the normal. Below that distance the reference itself can sit on either sheet.

| Column | Meaning |
|---|---|
| Within 2, within 4 | reference vertices this close (voxels) to a surface, whichever winding it is on |
| Right | within 4 voxels of a surface that is on the right winding there |
| Wrong | of the vertices within 4 voxels, those where the surface is on another winding |
| Largest | share of a winding held by its largest connected piece |
| Joined | chance that two vertices of one winding are both right and on one connected piece |

*Atlas release* is the set of surfaces published with [atlas-phase-unwrap v2.0.0](https://github.com/stephen-side/atlas-phase-unwrap/releases/tag/v2.0.0). *HerculeX* is [HerculeX Trace](https://github.com/adambetka2/HerculeX/tree/d1d5c6cf2c4ebc9788efed03323bdba34d4bea52) by adambetka2 on the same network output as ours, crest threshold 0.4, with the public centre line and its own grid step of 8 voxels unless noted.

## PHerc. 139, two regions kept aside

Solver and scorer were fixed before the scores were read, and the solver ran once on each region. Voxels are 9.362 µm.

**mega2**, z 5120 to 6143, y 2304 to 3327, x 3456 to 4479. 81,696 clear vertices.

| | Within 2 | Within 4 | Right | Wrong | Largest | Joined |
|---|---:|---:|---:|---:|---:|---:|
| **This tool** | **.761** | **.934** | **.912** | .023 | **.891** | **.819** |
| This tool, surfaces end 12 voxels past the last patch instead of 20 | .754 | .926 | .905 | .022 | .884 | .807 |
| HerculeX | .705 | .918 | .897 | .023 | .820 | .721 |
| HerculeX, grid step 16 | .718 | .908 | .888 | .023 | .814 | .711 |
| Atlas release | .622 | .777 | .768 | **.012** | .337 | .194 |

**mega1**, z 4864 to 6399, y 4032 to 4543, x 2560 to 3839. 94,270 clear vertices.

| | Within 2 | Within 4 | Right | Wrong | Largest | Joined |
|---|---:|---:|---:|---:|---:|---:|
| **This tool** | **.686** | **.924** | **.887** | .040 | **.856** | **.750** |
| This tool, surfaces end 12 voxels past the last patch instead of 20 | .677 | .915 | .878 | .041 | .850 | .741 |
| HerculeX | .651 | .914 | .878 | .040 | .775 | .638 |
| HerculeX, grid step 16 | .654 | .904 | .869 | .038 | .774 | .635 |
| Atlas release | .577 | .798 | .772 | **.032** | .385 | .221 |

All vertices, crowded places included:

| | | Within 2 | Within 4 | Right | Wrong | Largest | Joined |
|---|---|---:|---:|---:|---:|---:|---:|
| mega2, 97,658 | This tool | .735 | .919 | .838 | .088 | .818 | .710 |
| | Atlas release | .599 | .764 | .704 | .078 | .316 | .166 |
| mega1, 127,570 | This tool | .658 | .915 | .786 | .140 | .752 | .615 |
| | Atlas release | .541 | .771 | .675 | .125 | .322 | .172 |

Difference between this tool and HerculeX, with 95% intervals from resampling cubes of 256 voxels:

| | Within 2 | Right | Wrong | Largest | Joined |
|---|---|---|---|---|---|
| mega2 | +5.6 [5.1, 6.0] | +1.6 [1.4, 1.8] | −0.1 [−0.2, 0.0] | +7.1 [5.1, 9.4] | +9.9 [7.0, 13.6] |
| mega1 | +3.5 [3.1, 3.8] | +0.8 [0.0, 1.5] | +0.2 [−0.6, 1.0] | +8.0 [6.3, 9.6] | +11.1 [8.3, 13.6] |

On these regions our pieces are longer and more vertices lie within 2 voxels. The rates of wrong winding are the same. The lead in *right* comes mostly from the 20 voxels at the border: with 12 it is zero on mega1.

## Development regions

These were looked at while the method was built. They show where it is weak.

| | | Within 2 | Within 4 | Right | Wrong | Largest | Joined |
|---|---|---:|---:|---:|---:|---:|---:|
| PHerc. 139 crown, 43,302 | This tool | **.631** | **.892** | **.849** | .048 | **.785** | **.754** |
| | HerculeX | .604 | .880 | .818 | .071 | .705 | .669 |
| | Atlas release | .542 | .776 | .748 | **.036** | .337 | .201 |
| PHerc. 500P2, z 4992 to 5951, 59,844 | This tool | .669 | .875 | .822 | .061 | **.750** | **.651** |
| | HerculeX, centre inside the roll | **.729** | **.896** | **.850** | **.051** | .691 | .584 |
| | HerculeX, centre far outside | .716 | .883 | .812 | .081 | .709 | .636 |

On PHerc. 500P2 HerculeX is closer to the reference, and it is about four times faster: 90 s against 349 s on four CPU cores and 2.3 GB of memory against 6.9 GB, ours measured at grid step 10 with an earlier version. Moving its centre by 1,000 voxels on PHerc. 139 changes the length of its pieces, sometimes for the better, and hardly anything else.

## Winding numbers

`sheets.json` gives a winding number to every sheet. It comes only from the order in which sheets are met along their normals. Up to one shift and one sign for the whole block, it agrees with the public number on 86.8% (crown) and 90.6% (500P2) of the matched vertices in development. On the regions kept aside it is 87.5% (mega1) and 66.4% (mega2).

The last number led us to errors in the reference. In mega2 our count agrees on 94 to 100% of the vertices of windings 23 to 40. After that it moves by one, forth and back, at four places:

- Public windings 41 and 42 lie within 4 voxels of each other on 15% of winding 41 and close together elsewhere. Our surface is on both.
- Public windings 45 and 46 lie on the same sheet everywhere in this region.
- The next sheet has no public winding, so from 46 to 47 the public count moves by one and ours by two. We checked both on the scan.
- No vertex in this region is numbered 50. Windings 49 and 51 are neighbours, 23 voxels apart in the median, and the network sees another sheet between them in one place out of ten.

The check is part of the reference download:

```sh
python -m recto.axisfree.reference mega2.npy --box 5120 2304 3456 6144 3328 4480
# windings 41 and 42 coincide on 15% of winding 41
# windings 45 and 46 coincide on 100% of winding 45
```

Over the whole scroll 45 and 46 are within 4 voxels of each other on 45% of winding 45. All tables above use the reference as published, so every tool pays for this in the same way.

On PHerc. 500P2 public windings 12 and 13 are 7 voxels (68 µm) apart in the median, closer than any other pair, and they hold 44% of our wrong vertices. We do not know yet whether these are two sheets. Counted as one, *wrong* goes from .061 to .034.

## Winding constraints

A step goes from a patch along its normal to the next sheet outward. It is judged where both ends have a clear public winding within 3 voxels across the sheet. It is right if the public numbers differ by exactly one in the stated direction. The weights of the trust, the threshold of 0.95 and the test itself were fixed before any step was compared on mega1 and mega2. That was done once. The surfaces and the winding numbers of these two regions had been scored before, see above, with the same solver.

| Trust at least | mega1 kept | mega1 right | without gaps | mega2 kept | mega2 right | without gaps |
|---|---:|---:|---:|---:|---:|---:|
| no limit | 100% | .903 | .925 | 100% | .927 | .971 |
| no limit, facing the same way | 94.7% | .939 | .964 | 98.3% | .936 | .981 |
| .80 | 89.5% | .951 | .978 | 96.3% | .943 | .989 |
| .90 | 85.9% | .955 | .983 | 93.8% | .944 | .991 |
| **.95** | 73.7% | **.958** | **.985** | 87.3% | **.944** | **.992** |
| .98 | 28.0% | .967 | .986 | 44.9% | .944 | .995 |

We added the row *facing the same way* after this reading. The recto side of every sheet faces the centre, so two sheets that face each other cannot be a step. The first version of the code left that to the trust. That was enough here, where 168 of 665,944 trusted steps had two such sheets, and not on another scroll, where whole chains went to and fro between two sheets. Such steps are now left out before the trust. The other rows are as we first read them; the change moves none by more than .002.

*Without gaps* leaves out the pairs 41/42, 45/46/47 and 49/51, where the public numbers of this region coincide or skip one. We had listed them before this test, but our own numbering on mega2 is what led us to them, see above. Read the columns side by side.

`relative_windings.json` holds chains of such steps, thinned to about one every 100 voxels along the sheets. All ordered pairs on one chain, by how many windings apart they are stated to be:

| Windings apart | mega1 pairs | exact | within one | mega2 pairs | exact | within one |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 3,535 | .986 | 1.000 | 4,633 | .994 | .998 |
| 2 to 3 | 4,271 | .903 | .998 | 6,059 | .990 | .999 |
| 4 to 6 | 3,242 | .886 | .997 | 4,801 | .992 | 1.000 |
| 7 to 10 | 1,468 | .902 | .997 | 2,608 | .992 | 1.000 |
| 11 and more | 320 | .791 | 1.000 | 903 | .988 | 1.000 |

These rows leave out pairs whose stretch crosses a gap. With them the exact share falls to between .81 and .87 on mega1 and between .53 and .84 on mega2 beyond one winding, because one gap shifts every pair across it by one. The direction was reversed in at most 0.24% of the neighbouring pairs and in fewer than 0.06% of the others.

### Counting on

The first table has a blind spot. A step is judged only where both ends lie on a public winding, 38% of the steps in our chains on mega1 and 48% on mega2. Where we count a sheet that the public numbers do not have, nothing is judged. So we added a second reading, with a program written from scratch: start at a patch on a clear public winding, take *k* steps, and compare the public number there, whatever lies between. The reference has a point every 4 voxels here. Known gaps are left out:

| Exactly right after | 1 step | 2 | 3 | 5 |
|---|---:|---:|---:|---:|
| mega1, every next crest that faces the same way | .984 | .841 | .748 | .640 |
| **mega1, trust .95** | **.993** | **.938** | **.905** | **.897** |
| mega2, every next crest that faces the same way | .992 | .935 | .892 | .833 |
| **mega2, trust .95** | **.997** | **.995** | **.996** | **.994** |
| crown (development), every next crest that faces the same way | .981 | .865 | .767 | .667 |
| crown (development), trust .95 | .990 | .964 | .940 | .925 |

With the gaps counted as errors, three steps are right in .827 on mega1 and .777 on mega2, against .717 and .734 for the plain rule. A rule that also refuses steps under 10 voxels gets .807 and .923, so the trust is more than a limit on the distance. It keeps fewer chains: 34% (mega1) and 63% (mega2) of the places where the plain rule has three steps.

This was done after the first reading, on the same output. Nothing in the method changed.

### A sheet without a number

Three quarters of the places on mega1 where we count two windings and the public numbers one lie between public windings 39 and 40. One of our sheets runs between them, whole and with both layers of its fibres in the scan. No public winding follows it. Near z 5800 to 5900 the public surface 40 crosses a gap and goes from the next sheet onto this one. With this pair left out as well, chains on mega1 agree with the public numbers as follows, by the same second program:

| Windings apart | known gaps left out | and 39/40 |
|---|---:|---:|
| 1 | .994 | .994 |
| 2 to 3 | .923 | .969 |
| 4 to 6 | .901 | .968 |
| 7 to 10 | .911 | .966 |
| 11 and more | .774 | .950 |

Three steps on go from .905 to .968. We found this gap after the reading, by asking where our errors sit, so the tables above still count it against us. The next section is an independent check of it.

### Weighing the papyrus

`--weigh` tests a count against the scan itself (`weigh.py`). The surface network only gives the two ends of a step. The density of the scan above air, summed along the line between the two ends of a step, is the papyrus that lies between them. Its weight is that sum over the median of the steps 100 to 300 voxels away. A step over one winding should weigh about 1, a step over a missed sheet about 2. The cut between them, 1.49, comes from the crown region, and rule and questions were written down before mega1 and mega2 were read:

| Steps with trust .95 or more | crown (development): places, weight, above the cut | mega1 | mega2 |
|---|---:|---:|---:|
| the public numbers confirm the step | 6,000, 1.04, 9.7% | 6,000, 1.01, 8.1% | 6,000, 1.00, 10.6% |
| two such steps in a row | 6,000, 2.10, 92.9% | 6,000, 2.03, 89.1% | 6,000, 2.02, 88.0% |
| we count one, the public numbers more | 611, 0.93, 11.0% | 2,571, 0.99, 8.1% | 4,405, 1.23, 23.5% |

From both error rates, the disputed steps in the last row hold a second sheet in 1.5%, 0% and 16.7% of the cases. These steps include the known gaps. In the opposite case two of our steps in a row lie between public neighbours:

| We count two, the public numbers one | places | weight | above the cut | hold two sheets |
|---|---:|---:|---:|---:|
| mega1, between 39 and 40 | 883 | 1.89 | 87.2% | 97.7% |
| mega1, elsewhere | 333 | 1.99 | 86.2% | 96.4% |
| mega2 | 101 | 1.91 | 88.1% | 100% |
| crown (development) | 363 | 1.75 | 79.3% | 83.7% |

The AI readers further down were less convinced: they saw two sheets in only 31 of 50 such places. They lean toward one, and counted one in 3 of the 25 places where both sides say two, but that does not explain all of the difference. We do not know which of the two checks is nearer.

What the check cannot do: the error rates are averages over a region, and a thin or torn sheet weighs less than a whole one, so a single place can be judged wrongly. It says how much papyrus lies between two points, not which numbers they carry. On PHerc. 139 it leaves the share of right counts over 3 to 12 windings where it was, within .01, because the network misses few sheets there. It is meant for scrolls where the network is less sure.

For the tiles of these regions the density was read from level 2 of the scan, which is what `ct4` holds.

### Counts beside AI readers

**Who is wrong where we disagree?** We drew trusted steps that contradict the public numbers, at least 120 voxels apart, from the two development regions (44) and from mega1 and mega2 (60, of which 18 on the known gaps). We mixed them with 36 steps where both agree on one winding and 36 pairs where both agree on two. Three AI agents saw only a plain section of the scan with two marks and counted the sheets between them. The majority counted:

| | places | one sheet on | two | the same sheet |
|---|---:|---:|---:|---:|
| both say one | 36 | 35 | 0 | 1 |
| both say two | 36 | 5 | 31 | 0 |
| we say one, the public numbers do not | 104 | **97** | 2 | 5 |

In the development regions the steps were drawn with an earlier version of the trust. The readers lean a little toward one, and they saw a single section of 1.3 mm. They cannot see a mistake that both sides share, or a sheet that the scan does not resolve. The readers were AI agents, not papyrologists.

**Where a chain counts one sheet more than the public numbers.** The table above holds the opposite case only. So we drew 50 places where two trusted steps lie between public neighbours, with 20 places where both sides say one and 25 where both say two. Three new AI readers, same rules:

| | places | one | two | the same sheet |
|---|---:|---:|---:|---:|
| both say one | 20 | 18 | 0 | 2 |
| both say two | 25 | 3 | 22 | 0 |
| we say two, the public numbers say one | 50 | 19 | **31** | 0 |

Here the public numbers are right in about four places out of ten. The two layers of one sheet can come apart and pass for two sheets. Both steps are short there, often 9 to 11 voxels. Such places are 2% of the double steps in the crown region and 6% in mega1.

**Lines along the sheets.** `same_winding.json` follows every exported surface in rows 100 voxels apart, with a point every 40 voxels, like a fibre traced by hand. The rule was tried on the crown and read once on the other two. Two points of one line that both have a clear public winding are on the same one in:

| Distance along the line | crown (development) | mega1 | mega2 |
|---|---:|---:|---:|
| up to 200 voxels | .984 | .983 | .992 |
| 200 to 500 | .984 | .968 | .981 |
| 500 to 1,000 | .986 | .958 | .950 |
| more than 1,000 | .984 | .948 | .837 |

The doubled public windings of mega2 count against the lines there.

### Surer lines and steps

`--sure` cuts every sheet where it may jump to its neighbour (`trust.py`). A sheet is cut at narrow necks. Then the patches near a weak crest or in contact with other sheets are left out. What is left are pieces. A sure line is a run of at least four points on one piece, and a sure step has a piece at both ends. Neither the CT nor a reference is read.

All constants were chosen on PHerc. 500P2 and the crown of PHerc. 139. We wrote down the rule and the numbers to report, then read mega1 and mega2 once. Two points of one line on the same public winding, in brackets the 5 to 95% range over redrawn surfaces:

| Distance along the line | mega1, all lines | mega1, sure | mega2, all lines | mega2, sure |
|---|---:|---:|---:|---:|
| up to 200 voxels | .983 | .997 | .992 | .997 |
| 200 to 500 | .968 | .996 | .981 | .993 |
| 500 to 1,000 | .958 | .992 | .950 | .977 |
| more than 1,000 | .948 | .987 | .837 | .903 |
| **more than 200** | **.962** (.942-.977) | **.994** (.988-.998) | **.963** (.929-.990) | **.985** (.965-.998) |
| lines wholly on one winding | .781 | .953 | .867 | .953 |
| lines, points | 1,053, 18,938 | 852, 12,427 | 705, 13,387 | 698, 10,744 |

On the crown, a development region, the pairs beyond 200 voxels go from .985 to .998 and 57% of the points stay.

The steps gain less. A stricter trust also leaves out steps, so the last row is the trust level that keeps as many:

| Steps that match the public numbers | mega1 kept | all | without gaps | mega2 kept | all | without gaps |
|---|---:|---:|---:|---:|---:|---:|
| trust .95 | 77.8% | .9582 | .9850 | 88.7% | .9444 | .9929 |
| **trust .95 and sure** | 67.5% | .9616 | **.9909** | 82.1% | .9449 | **.9947** |
| trust alone, same share | 67.5% | .9609 | .9850 | 82.1% | .9443 | .9935 |

Against the last row the gain without gaps is +.0059 (+.0047 to +.0071) on mega1 and +.0012 (+.0006 to +.0018) on mega2. With the gaps counted it is +.0006 in both, inside the noise. So `--sure` is worth its loss for lines. For steps it helps a little.

These shares are of the steps that face the same way, so they are higher than in the first table. A jump over a front wider than about 30 voxels, where the wrong sheet is firmly tied, is not cut.

### Counts over many windings

`--long` counts over 3 to 15 windings, see `rays.py`. Trust 0.98 and slides of up to 200 voxels were chosen on the crown of PHerc. 139 and on PHerc. 500P2. Then mega1 and mega2 were read. In brackets the 5 to 95% range over redrawn blocks of 300 voxels, known gaps left out:

| | windings apart | chains, trust 0.95: patches with one | right | with slides: patches with one | right |
|---|---:|---:|---:|---:|---:|
| mega1 | 3 | .187 | .893 (.859 to .919) | .771 | .874 (.845 to .898) |
| | 5 | .071 | .890 (.848 to .923) | .711 | .869 (.835 to .895) |
| | 8 | .016 | .891 (.838 to .931) | .604 | .882 (.844 to .910) |
| | 12 | .002 | .807 (.742 to .894) | .465 | .801 (.757 to .845) |
| mega2 | 3 | .348 | .994 (.992 to .996) | .907 | .987 (.982 to .991) |
| | 5 | .184 | .992 (.987 to .995) | .860 | .984 (.976 to .990) |
| | 8 | .073 | .990 (.979 to .996) | .790 | .989 (.982 to .994) |
| | 12 | .020 | .991 (.981 to .999) | .693 | .994 (.989 to .997) |

We had set .95 at 3 to 5 windings on both regions as the mark to reach. mega1 missed it, with slides and without them. The count is off by at most one winding in 99.5% or more. On mega1 most misses sit in two places: every pair of four windings that starts at public winding 37 comes out one higher than the public numbers, and a quarter of those from 33 one lower. The winding model of the organizers, on rays through the same regions, is right in .897, .863 and .803 of the pairs 3 to 5, 6 to 10 and 11 to 15 windings apart on mega1, and in .989, .989 and 1.000 on mega2.

After this reading we changed one thing in the code. A slide now also has to stay on the same turn of its sheet, and a pair whose path has turned by more than a quarter round the scroll is left out. A made-up spiral had shown that a path could otherwise slip on to the next winding. These regions hold no whole turn of the scroll, and a second reading gave the same shares to within .01. A later change leaves out every path that meets a sheet again without having gone round the scroll as often as it counted. A third reading gave, again, the same shares to within .01.

**Where the winding model and we differ.** We took two of our sheets on one ray and compared both counts between them, 3 to 15 windings apart. This was looked at after the reading. On mega1 18 of 141 rays differ, and the public numbers side with us on 16 of them and with the model on 2. On mega2 6 of 125 differ, all in our favour. On the crown, a development region, it is 11 and 6. This holds only where both speak. The model answers in more places, and over one to three windings the two are level.

## Beside the organizers' winding model

[winding_model_9um](https://huggingface.co/scrollprize/winding_model_9um) looks along a ray and says where each sheet crosses it. We gave it rays through public vertices, 150 or 100 voxels apart, along the public normal, and followed our own steps from the patch at the same vertex. One rule judges both, within 16 voxels of a clear public vertex and 3 across the sheet. The rule was fixed before the answers of the model were read. Points one to three windings from the start:

| Region | Rays | Winding model, right | Ours, trust 0.95, right | Difference, 95% interval | Right points per ray, model and ours |
|---|---:|---:|---:|---:|---:|
| mega1 | 250 | .952 of 624 | .955 of 287 | +.003 (-.030 to +.038) | 2.38 and 1.10 |
| mega2 | 250 | .993 of 711 | .998 of 504 | +.005 (-.003 to +.014) | 2.82 and 2.01 |
| crown (our development) | 232 | .951 of 493 | .968 of 340 | +.016 (-.014 to +.046) | 2.02 and 1.42 |
| PHerc. 500P2 (our development) | 129 | .741 of 147 | .992 of 122 | +.250 (+.161 to +.341) | 0.84 and 0.94 |

On PHerc. 139 the two are equally often right, and the model says about twice as much. It was trained on this scroll, and we gave it the finer 2.4 µm scan it was made for; on the 9.4 µm scan that we use it does the same. PHerc. 500P2 is new to the model and is one of the two scrolls our trust was fitted on. We gave the model our 9.4 µm scan there; finer public scans exist, and it may do better on them. Without the trust, taking every step, ours fall to .81 on mega1 and .94 on mega2.

Their model of December, [winding_surface_model](https://huggingface.co/scrollprize/winding_surface_model) v3, reads the 9.4 µm scan. Same rays, same rule, plan fixed before one reading of each region:

| Region | v3, right | August model on this scan, right | Ours, trust 0.95, right | Ours minus v3, 95% interval | Right points per ray, v3 and ours |
|---|---:|---:|---:|---:|---:|
| mega1 | .906 of 646 | .964 of 636 | .955 of 287 | +.049 (+.012 to +.088) | 2.34 and 1.10 |
| mega2 | .988 of 777 | .996 of 721 | .998 of 504 | +.010 (+.002 to +.020) | 3.07 and 2.01 |

Where v3 and our steps both answer they are level: 246 of 254 right for each on mega1, 464 of 465 on mega2. Our higher share comes from the points that we leave out, and v3 gives many more right points. We do not know whether v3 was trained on these regions.

The spiral fit places the rays of the model along an existing fit. Our steps need none. The organizers now keep this model among their earlier ones; the fitter still reads its output.

## What to know before trusting the tables

- The network of atlas-phase-unwrap is the input of both this tool and HerculeX here. Its authors trained it. We changed nothing in it.
- mega2 was read once with an older scorer before the final one was fixed. Nothing in the solver changed after that.
- The regions were kept aside from us, not from the network. It was trained on ATLAS-15k, which holds 1,178 patches of PHerc. 139, some of them inside these regions.
- On mega1 and on the crown some tiles held no `ct4`, so sheets in air were not left out there. With them left out, 4 of 168 surfaces, 0.08% of the area and 311 of 686,519 steps on mega1 would go.
- Surfaces go on for 20 voxels past the last patch along its plane. In mega2 2.6% and in mega1 3.2% of the area is farther than 4 voxels from any network crest, against 0.3% and 2.3% for HerculeX. `python -m recto.axisfree.support` marks these places.
- Sheets without a public winding are not scored.
- Largest and joined depend on the size of the region. Compare them only within one table.

## Repeat it

```sh
python -m recto.axisfree.reference mega2.npy --box 5120 2304 3456 6144 3328 4480
python -m recto.axisfree.atlas_field field --volume VOLUME --box Z0 Y0 X0 Z1 Y1 X1
python -m recto.axisfree out field/*.npz --microns 9.362
python -m recto.axisfree.score out --reference mega2.npy
```

VOLUME is the one in the [README](README.md). The counts of clear vertices can differ by a few from the tables, because there the spacing at the border used vertices just outside the box.
