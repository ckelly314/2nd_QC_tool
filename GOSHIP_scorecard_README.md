# GO-SHIP offset summary plug-in for the 2QC crossover toolbox

For each parameter, reports the weighted mean crossover offset with a **95% confidence
interval**, so you can say whether the offset is statistically distinguishable from zero
(additive parameters) or from one (multiplicative ones). Also gives a 1–5 mark on the
offset against the GO-SHIP accuracy standards in Hood (2010), IOCCP Report No. 14.

Default parameters: `SALNTY`, `OXYGEN`, `THETA`, `NITRAT`, `CTDSAL`, `CTDOXY`, `TCARBN`.

## The method, in two sentences

Each reference cruise gives one offset with a standard deviation. **The standard
deviations decide how much each crossover counts toward the mean; the width of the
confidence interval comes from how much the crossovers disagree with each other.**

In symbols, with `w_i = 1/s_i²`:

```
offset = Σ(w_i x_i) / Σ(w_i)                          weighted mean
se²    = Σ(w_i (x_i − offset)²) / ((n−1) · Σ(w_i))    weighted standard error
CI     = offset ± t(0.975, n−1) · se
```

The first line is the same quantity `Xover_subplot.m` draws as a red line. The second is
just the standard error of the mean written for weighted data — **if every crossover
happened to have the same `s_i` it reduces exactly to `std(offsets)/sqrt(n)`**, the
ordinary standard error you would compute by hand. That equivalence is the easiest way
to hold onto what it is.

**Why the width comes from the spread and not from the `s_i`.** The obvious alternative
is the formal error `sqrt(1/Σw)`, which is what the quoted `s_i` say the uncertainty
should be. It is too small here, for two reasons. `stdw` as returned by
`xover_2ndQC.m` is a weighted mean of profile-level standard deviations, not a standard
error of the crossover offset, so it was never calibrated to be used that way. And the
crossovers genuinely disagree by more than it implies: every reference cruise carries
its own residual calibration error, and the deep ocean is not identical at two stations
that were never co-occupied. Using the observed spread lets the data report their own
uncertainty rather than trusting a number that was not meant to carry that weight.

**With one crossover** there is no spread to measure and no interval. The offset is
reported, the CI is blank, and the parameter is never called significant — one crossover
cannot establish that an offset is real.

## The time-separation diagnostic

The weighted mean assumes the true offset is the same against every reference cruise.
For DIC that is false — the deep ocean is accumulating anthropogenic carbon, so a cruise
really does read higher than a reference cruise occupied decades earlier, and the gap
grows with the time between them. Averaging then returns a number that is part
calibration bias and part real ocean change, and comparing it to a calibration standard
is a category error.

So the plug-in also fits, by weighted least squares:

```
x_i = a + b · (cruise_year − refyear_i)
```

- **`b` = `trend_per_yr_separation`** — drift per year of separation
- **`a` = `offset_at_zero_separation`** — what the offset would be against a
  *contemporaneous* reference cruise. This is the part that is actually calibration.

The cruise year is parsed from the expocode. The fit needs ≥4 crossovers and ≥5 years of
spread in reference-cruise age, and it **never changes** `offset`, the CI, or the
accuracy score — it sits alongside them so you can choose which number to quote.

On 33RO20230413 it separates three quite different situations:

| param | trend / yr | sig | offset | offset at zero separation | reading |
|---|---|---|---|---|---|
| TCARBN | +0.456 ± 0.132 µmol/kg | yes | +9.60 | −2.24 [−9.46, +4.97] | almost entirely Cant over a mean 26-yr separation; contemporaneous offset consistent with zero |
| OXYGEN | −0.023 ± 0.007 % | yes | −1.22 % | −0.68 % [−1.04, −0.33] | plausible deep deoxygenation; time-corrected offset falls inside the 1% standard |
| SALNTY | −0.00022 ± 0.00012 g/kg | no | +0.0028 | +0.0081 [+0.0022, +0.0141] | no resolved time dependence; quote the plain offset |
| CTDOXY | −0.019 ± 0.011 % | no | −11.32 % | −10.86 % | **flat in time — a genuine sensor calibration problem, not ocean change** |

That last row is the point of the diagnostic working in both directions: CTDOXY's −11%
survives the time correction, which is exactly what you want to see before calling
something a calibration failure.

CTDSAL and CTDOXY are deliberately not read as trend diagnostics here — on this cruise
neither was calibrated, so their offsets are dominated by the cruise's own sensors and
say nothing about the reference cruises. Look at the bottle parameters for that.

For TCARBN a significant `b` is expected and roughly the deep Cant accumulation rate.
For everything else it is a warning rather than a result: it can mean a genuine secular
trend, or that reference cruises of one era were calibrated differently from another's.
The printed flag says which interpretation applies.

**No Statistics Toolbox.** `tinv` lives in the Statistics Toolbox, and the 2QC toolbox
was deliberately rewritten in 2021 to run on a basic MATLAB licence (that is why
`nanmean`/`nansum` were removed). Critical values are tabulated in `tcrit95` at the
bottom of `score_xover.m` — exact for df 1–30, interpolated in `1/df` above that.
Checked against `scipy.stats.t.ppf`: max error 0.00008 across df 1–1000.

## Install

Drop these four files into your `2nd_QC_tool` folder:

| file | what it is |
|---|---|
| `goship_standards.m` | the accuracy tolerances, in one editable place |
| `score_xover.m` | weighted mean and confidence interval for one parameter |
| `GOSHIP_scorecard.m` | loads the saved results, prints / writes CSVs / plots |
| `run_2QC_toolbox_without_GUI.m` | your run script, patched (replaces the existing one) |

None of the original toolbox functions were modified. `sec_QC.m`, `xover_2ndQC.m`,
`Xover_subplot.m` etc. are untouched — the plug-in only reads the `.mat` files they
already write. Run as usual, from inside `2nd_QC_tool`:

```matlab
run_2QC_toolbox_without_GUI
```

## Output

### 1. Command window

```
================================================================================================================
GO-SHIP CROSSOVER OFFSETS   33RO20230413
================================================================================================================
OFFSET   weighted mean over N reference-cruise crossovers.  Each crossover is
         weighted by 1/stdw^2, so the tighter ones count for more.
95% CI   offset +/- t(0.975, N-1) * se, where se measures how much the N
         crossovers disagree with each other.  If they all had the same stdw,
         se would be exactly std(offsets)/sqrt(N).
ACC      1-5 vs the GO-SHIP accuracy standard: 5 <=1x | 4 <=2x | 3 <=3x | 2 <=5x | 1 >5x
================================================================================================================
PARAM    UNITS       N       OFFSET                   95% CI   (1x std)   ACC  NULL
----------------------------------------------------------------------------------------------------------------
SALNTY   g/kg        7      0.00140    [-0.00062, +0.00342]    0.00200     5  indistinguishable from 0
OXYGEN   %           6         0.75      [-0.05, +1.55]           1.00      5  indistinguishable from 1
TCARBN   umol/kg     4         2.41      [+0.88, +3.94]           2.00      4  distinguishable from 0
----------------------------------------------------------------------------------------------------------------
  SALNTY   indistinguishable from 0    |  se 0.00082 on 7 crossovers
  OXYGEN   indistinguishable from 1    |  ratio 1.0075 [0.9995, 1.0155]  |  se 0.31 on 6 crossovers
  TCARBN   nonzero, exceeds standard   |  se 0.48 on 4 crossovers
```

### 2. `<RESULTDIR>/<EXPOCODE>_GOSHIP_offsets.csv`

This cruise only, one row per parameter.

### 3. `goshipxovers/GOSHIP_crossover_summary.csv` — the cross-cruise table

One row per **cruise × parameter**, accumulated across every run. This is the one to
point at the Atlas.

Each run **upserts** its own rows: rows matching on
`(expocode, param, surface, mindepth_m, maxdist_deg)` are replaced, everything else is
left alone. So the table fills in as you work through the cruise list, re-running a
cruise updates it in place instead of duplicating it, and running the same cruise at a
different `maxdist` adds a row rather than overwriting the first. Rows sort by expocode
then parameter.

Columns: the five key fields, then `run_date`, `n_xover`, `offset_type`, `units`,
`offset`, `ci95_lo`, `ci95_hi`, `ci95_halfwidth`, `se`, `tcrit`, `dof`, `null_value`,
`distinguishable_from_null`, `offset_native`, `ci95_lo_native`, `ci95_hi_native`,
`accuracy_standard`, `accuracy_score`, `verdict`, `glodap_threshold`,
`offset_robust_scatter`, `median_offset`, `min_offset`, `max_offset`,
`wmean_of_abs_offsets`, `worst_ref_cruise`, `worst_offset`, `flags`.

### 4. `<RESULTDIR>/<EXPOCODE>_GOSHIP_offsets.png`

Offset and CI per parameter, normalised to the GO-SHIP accuracy standard so everything
shares one axis. Null at 0, standard at ±1, shaded band = within standard. Red = CI
excludes the null.

## Standards used

From Hood (2010) — Section 1 is CTD sensors, Section 2 is water samples.

| param | offset type | null | accuracy (1×) | GLODAP adjust threshold |
|---|---|---|---|---|
| SALNTY | additive, g/kg | 0 | 0.002 | 0.005 |
| CTDSAL | additive, g/kg | 0 | 0.002 | 0.005 |
| THETA | additive, °C | 0 | 0.002 | — |
| OXYGEN | ratio → % of value | 1 | 1.0 % | 1 % |
| CTDOXY | ratio → % of value | 1 | 1.0 % | 1 % |
| NITRAT | ratio → % of value | 1 | 1.0 % | 2 % |
| TCARBN | additive, µmol/kg | 0 | 2.0 | 4 |

Also defined but not in the default list: `ALKALI` (3 µmol/kg), `PHSPHT` (2%), `SILCAT`
(2%), `PH` (0.005). Multiplicative offsets are converted as `100 × (ratio − 1)`, and
their standard deviations as `100 × s` (not `100 × (s − 1)`), so the null is 0 in scored
units for every parameter; `offset_native` carries the ratio form back for reporting.

**One interpretation choice, reversible in `goship_standards.m`.** Hood §2 states the O2
and nutrient tolerances as a percentage *of full scale*. The toolbox returns those
offsets as a ratio, which is intrinsically a percentage *of the local value*. Judging
the ratio directly against 1% is what §1 says for O2 outright, what `evaluate_ctdoxy.py`
already does, and consistent with the 0.99/1.01 and 0.98/1.02 reference lines
`Xover_subplot.m` already draws.

**No precision standard is used anywhere.** An earlier version scored the spread of the
offsets against Hood's precision figures. That does not hold up — Hood's precision
numbers are within-laboratory replicate reproducibility, while crossover spread also
contains the reference cruises' own calibration differences and real ocean variability.
The spread now only sets the width of the confidence interval.

## Four things to know about the results

**A labelling bug in `Xover_subplot.m`.** Line 70 computes `absoffset = abs(RESULT(F,1))`,
never uses it, and line 75 labels the *signed* weighted mean "Weighted mean of the
absolute offset". The signed mean is correct; averaging `|x_i|` first would fold the
spread into the bias. The plug-in reports what that label describes as
`wmean_of_abs_offsets` and warns when the two diverge — that means the offsets disagree
in sign and the cruise-level bias is not well defined.

**THETA is not a clean temperature test.** The toolbox has no CTDTMP crossover, so
temperature goes through potential temperature vs GLODAP `G2theta`. Worse, sigma-4 is a
function of temperature, so on a *density* surface a salinity difference between two
cruises gets absorbed as a temperature difference — you would be measuring T–S
agreement, not thermometer agreement. `THETA_ON_PRESSURE = true` is the default, the
same reason the toolbox already forces SALNTY and CTDSAL onto pressure. Even so, read
THETA as a consistency check rather than a calibration verdict.

**TCARBN has a real signal in it.** The deep ocean is accumulating anthropogenic carbon,
so a genuine DIC difference exists between two cruises separated in time and it grows
with that separation. Below 1500 m it is small but not zero in ventilated water. Check
the reference-cruise years before reading a TCARBN offset as a calibration bias. This is
why TCARBN is the experimental one.

**CTDSAL and CTDOXY are calibration diagnostics, not independent measurements.** They
are meant to be calibrated against the bottle SALNTY and OXYGEN on the same cruise. If
they were, their rows should track the bottle rows closely; if they diverge, that
divergence is the finding. Read them as a pair with their bottle counterparts.

## Robustness

The run script drops any parameter missing from the cruise `.mat`, or present but
entirely fill/NaN, before crossovers start (`GOSHIP_SKIP_MISSING_PARAMS = true`).
Without it, asking for TCARBN on a cruise with no DIC throws inside `toolbox_2QC` and
takes the whole run down — and since TCARBN is `p=1`, it would do so first, before any
other parameter had run.

To summarise a run you did earlier:

```matlab
GOSHIP_scorecard('goshipxovers/33RO20230413/XoverRESULTS_DENSITY/1500m_2degrees/2026-08-06', ...
                 {'SALNTY','OXYGEN','NITRAT','THETA'}, '33RO20230413');
```

## Reference

Hood, E.M. (2010) *Introduction to the collection of expert reports and guidelines*, in
The GO-SHIP Repeat Hydrography Manual: A Collection of Expert Reports and Guidelines,
IOCCP Report No. 14, ICPO Publication Series No. 134.
