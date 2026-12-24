# Gandak flood mapping: West Champaran, Bihar (29 September 2026)

![Final flood map, 29 September 2026](figures/flood_map.png)


Mapping the September 2026 Gandak flood with **Sentinel-1 radar**, simple statistical rules, a **random forest**, and **stratified validation**. It also estimates the area, the flooded cropland and the number of people exposed, each with an honest range.

> **A learning project.** I read published flood-mapping methods (Long et al. 2014; Olofsson et al. 2014) and rebuilt a similar workflow myself in Google Earth Engine and Colab, testing every choice along the way. I used an AI assistant (Claude) as a tutor and for code. Every number below comes from my own runs.

## Headline results

| What | Result |
|---|---|
| Flooded area (from the 132 judged points) | **808 km²**, 95% range 539–1,078 km² |
| Map accuracy (original map) | User's 71.2%, Producer's 58.7%, Overall 89.6% |
| Flooded cropland (points × WorldCover 2021) | **425 km²**, bootstrap range 244–632 km², about **14%** of the district's cropland (3,128 km²) |
| People exposed (GHSL 2025, spread evenly) | about **96,000** (1.9% of 4.94 million) on the final map (662 km²) |
| Random forest on held-out 5 km squares | F1 91.8% (precision 96.2%, recall 87.7%) |

The flood hit **farmland much harder than people**: 13–14% of the cropland was under water, but only about 2% of the population lived in the flooded pixels.

---

## Data

| Data | Use |
|---|---|
| Sentinel-1 GRD, IW, VV + VH, relative orbit 19, descending | 5 Sept and 17 Sept (before), 29 Sept (flood); 2018–2025 history for the z-score |
| Sentinel-2 SR + Cloud Score+ | 1–4 Oct composite for training labels |
| FAO GAUL 2015 level 2 | District outline (Pashchim Champaran, 5,260 km²) |
| ESA WorldCover 2021 (class 40) | Cropland |
| JRC GHSL population 2025 (100 m) | People exposed |
| MERIT Hydro HAND, SRTM slope | Masks I tested |

## Files

| File | What it does |
|---|---|
| `gandak_flood_gee.js` | Earth Engine script. Set `STEP` to 1–5 and run them in order |
| `gandak_flood_colab.ipynb` | Colab notebook. Part A tests the models; Part B does the validation, area, ranges and cropland |

### How to run

1. **GEE STEP 1** builds the 13-band radar stack at 20 m and exports it as an asset (about 5 min).
2. **GEE STEP 2** makes Sentinel-2 labels, exports 1,500 + 1,500 training points (asset + Drive CSV) and a label-check table.
3. **GEE STEP 3** trains the random forest and exports the chance-of-water map (about 30 min).
4. **GEE STEP 4** prints every result table below and saves them as a Drive CSV.
5. **GEE STEP 5** reads the final maps (20 m) and WorldCover (10 m) at the 200 judged points. First upload `judge_points.csv` as the table asset `judge_points`, with X = `lon` and Y = `lat`.
6. **Colab**: run all cells.

Earth Engine never overwrites an asset, so to re-run a step, change its asset name at the top of the script.

---

## Method

```
Sentinel-1 (before, flood day, 8-year history)
   -> despeckle (30 m mean, in power) -> change in dB + robust z-score
   -> rules: change < -4 dB AND z < -2.5        (simple, very few false alarms)
   -> random forest on 8 radar inputs, trained with Sentinel-2 labels
   -> chance of water -> cut-off 0.5 -> remove water-before (< -16 dB) -> remove specks < 12 px
   -> check with 200 stratified points -> area, accuracy and ranges -> cropland, people
```

**Why radar:** there were clouds on the flood day, and radar sees through them. Calm water reflects the signal away from the satellite, so flooded land turns **dark**.

![Zoom on the Gandak: red = new flood, black = river already water before](figures/flood_zoom.png)


**The two rules:**

- **Rule 1** (Long et al. 2014): flood where $\Delta = \sigma^0_{flood} - \sigma^0_{before} < \bar\Delta - k\,s_\Delta$.
- **Rule 2**, the robust z-score against the pixel's own 8-year history for the same season:

$$z = \frac{\sigma^0_{flood} - \text{median}}{\max\left(\dfrac{\text{IQR}}{1.349},\ 0.7\ \text{dB}\right)}$$

For a bell curve, $\text{IQR} = 1.349\,\sigma$, so dividing by 1.349 turns the IQR into a standard deviation that ignores outliers. The 0.7 dB floor stops pixels with a very steady history from giving huge z values.

---

## Key tests

Each test asks one question. Most use a **no-flood control**: the same rule applied to two dry dates (17 Sept vs 5 Sept). Anything it "detects" there is a false alarm.

**False share** = dry-day area ÷ flood-day area.

### 1. Which threshold? Rule 1 and its `k` (GEE STEP 4, table 1)

All numbers are at 20 m from the saved stack, with the dark-before mask applied.

| k | Limit | Flood day km² | Dry day km² | False share |
|---|---|---|---|---|
| 1 | −3.0 dB | 417 | 130 | 31.1% |
| **1.5** (paper) | **−4.5 dB** | **338** | **27** | **8.0%** |
| 2 | −5.9 dB | 280 | 9 | 3.4% |
| 2.5 | −7.4 dB | 232 | 4 | 1.8% |

**Lesson:** a larger $k$ trades flood area for fewer false alarms. The paper's $k = 1.5$ works well here (8%). My first test said 29%, but that came from running at 50 m on the fly (bug 3 below), not from the method.

### 2. Rules on their own vs together (GEE STEP 4, table 1)

| Rule | Flood day km² | Dry day km² | False share |
|---|---|---|---|
| z only (z < −2.5) | 360 | 183 | 50.8% |
| Drop only (Δ < −4 dB) | 359 | 41 | 11.4% |
| **Both** | **278** | **6** | **2.3%** |

**Lesson:** the z-score alone is poor, because the 8-year history window (mid-August to late October) mixes crop stages. Together with the drop, the two rules give a very clean map. They are **not independent**: by chance you would expect about 1.4 km² flagged by both on the dry day (183 × 41 / 5,251), but 6 km² were.

### 3. Masks: what helps and what hurts (GEE STEP 4, table 2)

Combined rule, flood day / dry day km²:

| Mask | Result | Decision |
|---|---|---|
| No mask | 290 / 15 | |
| **Dark before (VV < −16 dB)**: already water | **278 / 6** | **Kept:** removes 9 of the 15 km² of false alarm for 12 km² of flood; −14 to −20 dB give almost the same result |
| + Sentinel-2 water before (15 Aug – 17 Sept) | 224 / 5 | Dropped: removes 54 km² of flood for 1 km² of false alarm (the composite doesn't match the dates) |
| + HAND ≤ 15 m | 278 / 6 | No effect |
| + HAND + slope ≤ 5° | 268 / 6 | Dropped: removes 10 km² of flood |
| JRC Global Surface Water | removes 0 after the dark mask | An earlier "140 km²" was a partial-mask bug (bug 2) |

### 4. Which model? Spatial cross-validation (Colab A2, A4)

Scored on whole 5 km squares the model never saw in training:

| Method | Precision | Recall | F1 |
|---|---|---|---|
| Combined rule | 100 | 40.7 | 57.8 |
| Logistic regression | 96.4 | 86.2 | 91.1 |
| **Random forest** | **96.2** | **87.7** | **91.8** |
| Gradient boosting | 95.3 | 88.5 | 91.8 |

- **Split size:** random 92.1 → 5 km 91.8 → 10 km 90.1 (sd 3.3) → 20 km 87.2 (sd 9.0). Larger blocks are harder and much less stable: with another fold seed, 10 km once gave 83.1 (sd 17.7). 5 km is a fair middle.
- **Inputs (permutation importance, drop in F1):** VH flood day 13.6, VV flood day 10.4, dVV 6.7, dVH 4.0; each z-score 0.1. Dropping zVV keeps F1 at 91.8; change-only inputs drop it to 82.1, flood-day-only to 89.2.
- 
![Input importance](figures/importance.png)

- **Missed flood** (184 false negatives) looks like dry land in the radar (dVV +0.35 dB). This is a **limit of the data**, not of the model.

The rule is very precise but misses most of the flood. The models find about twice as much with almost no loss of precision. I picked the random forest: tied best F1 with gradient boosting, about as stable across folds (sd 1.1 vs 0.8), and built into GEE.

### 5. Which cut-off? (GEE STEP 4 table 3, Colab B3)

| Cut-off | Map km² | UA % | PA % |
|---|---|---|---|
| 0.3 | 1,025 | 65.6 | 58.7 |
| 0.4 | 779 | 74.0 | 58.7 |
| **0.5** | **662** | **75.0** | **57.1** |
| 0.6 | 596 | 77.8 | 55.5 |
| 0.7 | 548 | 79.5 | 55.5 |
| Original map | 766 | 71.2 | 58.7 |

PA barely moves with the cut-off, which confirms that the missed flood cannot be seen in the radar. I use **0.5** (0.4 if relief work cares more about not missing places). Specks under 12 px (about 0.5 ha) removed 59 km² (721 → 662). 99.9% of the combined-rule flood lies inside the final map, and 84% of the original map is also in the new one.

### 6. Validation and area with ranges (Colab B1, B2)

200 points were drawn in three groups (mapped flood 70, a near zone 50, dry land 80) and judged by eye. 132 were clear, and 68 were cloudy or unclear and dropped. Each point is weighted by the area of its group:

$$\hat A = \sum_g A_g\,\hat p_g, \qquad SE = \sqrt{\sum_g A_g^2\,\frac{\hat p_g(1-\hat p_g)}{n_g-1}}$$

| Group | Area km² | Flooded / judged | Wilson 95% |
|---|---|---|---|
| 1 Mapped flood | 666.7 | 37 / 52 | 57.7–81.7% |
| 2 Near zone | 1,631.6 | 4 / 29 | 5.5–30.6% |
| 3 Dry | 2,774.1 | 2 / 51 | 1.1–13.2% |

**Area: 808 ± 270 km²** (bootstrap 561–1,092). Most of the uncertainty comes from the big near zone. A simulation showed that adding 100 points there would shrink the range by about 20%.

![Bootstrap range of the flooded area](figures/area_bootstrap.png)


### 7. Impact (GEE STEP 4, Colab B4)

- **Cropland:** 425 km² from the points (bootstrap 244–632). The final map gives 407 km² (13% of the district's cropland), inside the range. Many flooded points sat on WorldCover *grass* or *trees* (fallow fields, young crops, sugarcane), so 425 is likely a **lower bound**: 528 km² (346–748) if grassland counts as farmland.
- **People:** 60,000–166,000 depending on which map is used; 95,652 on the final map. These are **people exposed**, not affected or displaced.

---

## Bugs I found and fixed

These looked like real results until I checked them.

1. **`toPower` renamed bands to `constant`**, which broke the z-score. Fixed with `.rename(img.bandNames())`.
2. **Partial masks:** JRC seemed to remove 140 km², but its edge pixels were half-masked and still counted. Fixed by building masks on `ee.Image(0).where(...)` + `unmask(0, false)` + `sum().unweighted()`, plus a check that the parts add up.
3. **On-the-fly scale effect:** after `mosaic()`, the whole chain ran at whatever scale I asked for, so the dry-day false alarm was 24 km² at 50 m but 47 km² at 30 m, and Rule 1 with k = 1.5 looked like a 29% false share. Fixed by exporting the stack once at 20 m: from the asset, k = 1.5 gives 8% and the combined rule 2.3%.
4. **Bounding-box totals:** `asset.geometry()` returns the export rectangle, so the "district" cropland and population were too large (9.5 M people instead of 4.94 M). Fixed by always using the GAUL outline.
5. **GHSL projection:** its Mollweide grid has no EPSG code, so sums need `crs: pop.projection()`.

## Limitations

- **One flood, one district, one radar track.** Not tested elsewhere.
- **Labels come from Sentinel-2 two to five days after the flood**, on clear pixels only, so they lean towards open water that stayed. Flooded crops and water under vegetation are under-represented, which is why recall is limited.
- **Only 132 judged points.** The area range is wide (±270 km²), and the near zone dominates it.
- Judging was done by me, by eye, without field data.
- People "exposed" assumes they are spread evenly inside each 100 m cell.

## References

- Long, S., Fatoyinbo, T. E., & Policelli, F. (2014). Flood extent mapping for Namibia using change detection and thresholding with SAR. *Environmental Research Letters*, 9(3), 035002.
- Olofsson, P., Foody, G. M., Herold, M., Stehman, S. V., Woodcock, C. E., & Wulder, M. A. (2014). Good practices for estimating area and assessing accuracy of land change. *Remote Sensing of Environment*, 148, 42–57.
