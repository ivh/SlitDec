# slitdec_ox: slitdec with oversampling in x and y

> Nik Piskunov's working notes from the slitdec_ox repository (up to d27f846, Nov 2026),
> merged into SlitDec; continued here from 30-Nov-26. Names used below have since changed: `slitdec_ox.c` /
> `slitdec_ox2()` are `slitdec/slitdec.c` / `slitdec()`, `pyslitdec_ox` is the `slitdec` Python package,
> the IDL wrapper is in `idl/`, and `slitdec_ox_t_offset` is gone (the tilt is always
> evaluated at the subpixel centre). The reference documentation is
> [slitdec_ox.md](slitdec_ox.md).

`slitdec_ox.c` is SlitDec's `slitdec.c` (c878d00, as vendored in PyReduce) with the
spectrum solved on `osample_x` fine bins per column. Each y-subpixel of the slit
function, shifted by the curvature, contributes to a detector pixel by the overlap
of each shifted fine bin with that pixel (box integration). The spectrum penalty is a
k-th difference in physical units, `mu_x * F * ∫ (d^k sP/dx^k)^2 dx`, with F the median
data curvature per pixel, so `mu_x` does not depend on `osample_x`, flux or weights.
`sP` comes back on the detector grid (mean of the fine bins = what a vertical slit
records); `sP_fine` optionally returns the fine solution.

Build: `sh build.sh` (two shared libraries; `libslitdec_orig.so` is the unchanged slitdec.c for
comparison). Python: `pyslitdec_ox.slitdec_ox(im, pix_unc, mask, ycen, slitcurve,
slitdeltas, osample=8, osample_x=8, mu_x=1.64e-4, sp_order=3, ...)`, otherwise as
`pyreduce.cwrappers.slitdec`.

## Choosing osample_x and mu_x (ox_geometry.py)

- **mu_x needs no geometry.** When the tilt spreads the row phases (|c_n| = |Σ q e^{2πi n s}|/Σq
  small for n = 1..3, true for shear ≳ 1 px), the aliases decouple and noise and
  transfer are independent of the tilt. Then var/mean = (1/2π)∫R(ν)² dν with
  R = B²/(B² + μν^{2k}); var/mean = 1 gives **μ = 1.64e-4 for k = 3** (1.6e-3 for k = 2,
  1.67e-5 for k = 4). Transfer at that μ: 0.997 at π/2, 0.956 at 3π/4, 0.72 at Nyquist
  (unavoidable, shared by ±π). For shear ≲ 0.5 px the output stays ~Poisson (0.94).
- **osample_x is set by the narrowest line, not by the tilt**: rms line error ≈
  0.025 (h/σ)², h = 1/osample_x. FWHM 4.5 px: 8 → 1e-4, 16 → 2.5e-5.
- **osample (y)**: no new requirement; the shift change over one subpixel, c1/osample,
  only adds c1²/(12 osample²) px² to the line variance (1e-6 relative for ANDES).

## Results (synthetic 400 × 136 swath, flat-topped slit, joint sL/sP fit, D3, μ = 1.64e-4)

Noise relative to a vertical slit; line bias = rms(sP − truth)/peak on a noise-free FP
frame (FWHM 4.5 px).

| shear 8 px, weights `none` | var/mean | lag-1 | line bias | peak | s/call |
|---|---|---|---|---|---|
| slitdec.c (linear) | 1.72 | −0.26 | 8.0e-3 | 1.0184 | 0.05 |
| osample_x = 4 | 1.07 | −0.04 | 4.8e-4 | 1.0011 | 0.14 |
| osample_x = 8 | 1.02 | −0.01 | 1.2e-4 | 1.0002 | 0.26 |
| osample_x = 16 | 1.01 | 0.00 | 2.7e-5 | 1.0000 | 0.52 |

Shear 2 and 16 px and `model` weights give the same picture (osample_x = 8: var/mean
1.02–1.04, bias 1e-4). The reported SIG (residual based) is ≈ √S in all cases, which
is now correct for osample_x ≥ 8 and 1.3× too small for slitdec.c.

## Regression

`slitdec_ox(osample_x=1, mu_x=0)` with `slitdec_ox_t_offset = 0` is bit-identical to
slitdec.c (spectrum, slit function, model, uncertainty, mask; tilted and sloped traces,
kappa on, `none`/`model` weights): `test_regression.py`.

## Finding in slitdec.c: tilt evaluated half a subpixel off

slitdec.c evaluates the curvature at t = (lower edge of the y-subpixel) − ycen instead
of the subpixel centre. Every line then shifts by c1/(2·osample): 3.7 mpx for c1 = 8/136
at osample 8, scaling exactly with 1/osample (`test_tilt_reference.py`). It is smooth in
x and calibrates out if science and calibration share osample and tilt, but it changes
with osample and with any tilt difference (~5 m/s-equivalent for c1 ≈ 0.12 at osample 8 on
ANDES). slitdec_ox evaluates at the centre (`slitdec_ox_t_offset = 0.5`, a global for
now). The same one-line fix applies to slitdec.c.

## IDL REDUCE interface (slitdec_ox_idl.c)

`libslitdec_ox_idl.so` (built by `build.sh`) exports `slit_func_ox`: 27 arguments, all
required, no defaults, no environment variables (header of `slitdec_ox_idl.c`):
ncols, nrows, osample, osample_x, im, ycen_frac, ycen_offset, y_lower_lim, PSF_curve,
mu1_x, mu2_x, mu3_x, mu1_y, mu2_y, maxiter, kappa, weight_mode, gain, read_noise,
sL_preset, mask, model, sP, sP_fine, sL, unc, info. weight_mode 1 = slitdec_ox2's model
weights 1/(model + noise_floor) with noise_floor = read_noise^2/gain [ADU], i.e. variance
model/gain + (RN/gain)^2 (weights are normalised, so only RN^2/gain matters; first
iteration unweighted); gain > 0 and read_noise > 0 are required with it. Wrong argument count, negative mu, mu1_y = mu2_y = 0 (ill-posed sL: sP
shifts by 1.6 % on test.sav), osample_x < 1 or maxiter < 1 return -1 with a message.
Gone compared with REDUCE's slit_func_2d: lambda_sP and lambda_sF (replaced by mu_x,
mu_y; lambda_sL is not reachable from IDL), delta_x (computed inside and returned in
info[4]: columns set to 0 at each swath edge), sP_old and the seven scratch arrays.
mkslitf.pro still needs its own delta_x to widen and overlap the swaths; since 30-Nov-26
it drops max(its idelta_x, info[4]) columns at each swath end (before, it stopped when
info[4] was larger). The tilt reference point (t_offset) is fixed at the subpixel centre.

mkslitf.pro (local copy in ~/Instruments/SALT-HRS, with local hamspec.pro and
getspec.pro that pass it on) takes `SLITDEC_OX={LIBRARY, OSAMPLE_X, MU1_X, MU2_X,
MU3_X, MU1_Y, MU2_Y, MAXITER, KAPPA}`; a missing or unknown tag stops. Without the
keyword it runs the original REDUCE library as before. reduce.pro there defines the
structure once and writes it into the header of the .sp.ech files (E_OX* keywords).

The trace row is an argument of the general entry point `slitdec_ox2(..., y_lower_lim)`;
mkslitf.pro passes asymmetric values (19 for 40 rows in test.sav, any split for
two-fibre slits) where slitdec_ox() assumes nrows/2. Asymmetric cuts of test.sav
(0-19 rows below, 0-20 above) match the REDUCE library to <= 6e-6 at osample_x = 1,
clean under AddressSanitizer.

`test_idl_interface.py [test.sav] [ref.so ...]` emulates CALL_EXTERNAL on the swath that
mkslitf.pro saved (../test.sav: 412 x 40, osamp 10, shear -0.15 px/row). With
osample_x = 1, mu_x = 0, t_offset = 0 and mu1_y = 1.927e-3 (lambda_sf = 2 on this swath,
obtained from slitdec_ox2's legacy path) slit_func_ox reproduces reduce.so.darwin.arm64.64
to 1e-9 rel. in sP, |dsL| 3e-8, identical mask. With ox 8 the sP differs from both by
2.9 % rms: ~1e-3 in the continuum, up to a few % on steep line flanks, i.e. the
linear-interpolation line bias above.

**SlitDec (30-Nov-26).** `slit_func_ox` is now built from SlitDec's `slitdec/slitdec.c`
(`idl/build.sh`; same 27 arguments). Changes against the slitdec_ox library above:
- Edges: the wrapper zeroes the full margin (largest shift + SLITDEC_EDGE = 2) and returns
  it in info[4], as Python and cr2res do (ivh/SlitDec#2). Overlapping swaths of noise-free
  simulated SALT-HRS frames (574 pairs, ox 8), differenced column by column from the first
  non-zero column d: tilted slit 2.3e-3 / 2.5e-4 / 1-2e-4 at d = 0 / 1 / 2, floor 5e-5 from
  d = 3; vertical slit 4e-5 at d = 0, a ripple peaking at 1.9e-4 at d = 3, floor 2e-5
  from d = 5. So 2 extra columns remove the tilted-slit edge error, not the untilted
  ripple, which is far below photon noise. In full extractions the 2 extra columns per
  order end carry errors up to 2.6e-3 (tilted) / 4.6e-4 (vertical) against 2.7e-4 /
  1.2e-4 rms inside; elsewhere sP changes by ~1e-6 (at most 4e-4), because mkslitf
  extends each swath by the previous swath's dropped width.
- Weights: model weights 1/(a model + b) with b = (RN/gain)^2 fixed and a fitted to
  pix_unc^2 = max(im,0)/gain + b; differs from the exact weights by 3e-6 rms.
- t_offset: accepted at the subpixel centre (no compile switch), so osample_x = 1 matches
  reduce.so only after a line shift of -c1/(2 osample). The slitdec_ox library above
  already defaulted to the centre, so SALT-HRS spectra do not move.
- ~/IDL/REDUCE: the Makefile builds slit_func_ox from ~/Slit_func/SlitDec into reduce.so,
  with `-Dslitdec=slitdec_sd -Dslitdec_margin=slitdec_sd_margin` because the old
  ~/Slit_func/slitdec.c (slit_func_2d) also defines slitdec(). mkslitf.pro there uses
  reduce.so when SLITDEC_OX has no LIBRARY tag. The ox path through reduce.so equals
  `idl/build.sh`'s library bit for bit; slit_func_2d is unchanged.

**Swath-merge weights (27-Nov-26, after ivh/cr2rep 598f5cf).** mkslitf.pro gave the
outermost kept column of a swath a non-zero weight. Now: weight 0 up to and including
column dx; in later swaths a linear ramp from 0 at dx to 1 at the previous swath's last
kept column, then 1. Fixed in ~/Instruments/SALT-HRS, ~/IDL/REDUCE and the HARPS
swath_dump copy.

**IDL 9.3** (`idl -e "idl_test_ox"`): slit_func_ox works from IDL; mean of sP_fine = sP
exactly; mu1_y 1e-3 / 1e-2 / 1e-1 (resolution 0.10 / 0.31 / 0.99 px) change sP by
2e-5 / - / 1.6e-4 rms. With the t_offset of slitdec_ox (subpixel centre) the
historic model differs from reduce.so by 2.3e-3 rms.

**SALT-HRS red, full reduce.pro runs** (image slicer, tilted slit; Nov 2026,
~/Instruments/SALT-HRS/Reduced_red_{orig,mu1_def,mu1_0.01}; 21 science frames, 32 orders):
- The SLITDEC_OX path of mkslitf.pro reproduces Reduced_red_mu1_0.01 bit for bit and
  the original path Reduced_red_orig. 26 s per frame against 9 s for reduce.so.
- Noise: the power spectrum of the difference of two consecutive exposures is white
  with slitdec_ox (1.1-1.4 x the low-frequency level up to Nyquist); with reduce.so it
  rises to 3.7 x at Nyquist (the two-column tilt weighting). Same power below 0.3 rad/px,
  0.37 x at Nyquist: point-to-point scatter 0.67 x.
- Deep narrow lines (telluric O2 band in order 17, 21 of 21 frames): line cores up to
  20 % shallower than reduce.so at equal equivalent width (to 0.2 %), i.e. the new
  profile is blunter. Not explained by mu3_x (transfer 1 - 2e-4 at 1 rad/px).
  Resolved (26-Nov-26, ~/Instruments/SALT-HRS/Simulator): reduce.so is wrong. A simulated
  frame with the measured tilt, curvature, three-slice profile, slicer steps (ThAr row
  offsets) and inter-order background gives the same numbers as the real frames: in order 17
  ox/reduce core depth 0.985 (real 0.984), residual core flux 1.139, at most 1.19
  (real 1.143, at most 1.205), EW 0.998 (real 0.9985). slitdec_ox recovers the
  input cores exactly; reduce.so's two-column split of each subpixel (osample_x = 1)
  makes lines 1.6 % deeper per unit depth. slitdec_ox with osample_x = 1 does the same, so
  the cause is the split, not the penalties. Slicer steps and background change neither
  ratio.
- Background: reduce.pro did not subtract the scattered light (mkscatter without
  /SUBTRACT; getspec with /NO_SCATTER). Turned on 26-Nov-26; the 21 frames re-reduced
  into Reduced_red_bgsub. Flux falls by 3-6 % (12 % in the faintest frame). O2 lines are
  2-15 % deeper, with equivalent widths larger by the same amount. Saturated O2 A cores go
  from 3-5 % of the continuum to 0.0-0.2 %.
- mu1_y: 1e-2 against legacy lambda_sf = 2 (~2e-3) changes sP by 3e-4 median, at most
  a few % in single pixels. Expected: the slit-function penalty acts on sub-pixel
  structure of sL, which the spectrum integrates over.

**Slit tilt and curvature (Nov 2026, ~/Instruments/SALT-HRS/LFC/get_shear.pro).**
REDUCE's get_shear keeps only lines >= 20 px apart and the 41 strongest per order, fits
Gaussians in 15 px windows of a 5x5-median image and rejects lines whose tilt is small
(its test compares the fit scatter with stddev(xcen)); with a 7 px LFC comb it keeps a
cluster near the blaze peak and the poly=2 fit extrapolates to 3x the true tilt at the
order ends. The rewrite (same call and outputs) cross-correlates every row with the
central rows in 256-column blocks (rows tracked outward, no comb aliasing), fits
s(dy) = c0 + c1 dy + c2 dy^2 per block and smooth 2D polynomials in column and order per
fibre (FIBRES=2 for the 65 LFC traces), with a robust systematic error floor. LFC: c1
-0.08 ... -0.16, c2 +0.0018 (even traces) / +0.0002 (odd); slicer steps leave 0.1 px rms
mid-order, 0.2-0.5 px at the order ends. The sign of c2 is the one of slitdec_ox:
rms(model - image) of LFC swaths is smallest at the measured c2. Science ThAr
(DATA_2D/mbgphR202507100016, 32 orders): the old tilt was within 0.015, c2 ~ +0.0004.
mkslitf.pro takes SLIT_CURV=curv_x (PSF_curve[2], slitdec_ox path only; getspec passes
curv_x from the tilt file). On a science frame the new tilt changes sP by 1.6e-4
(median), the curvature by 2.6e-4 (0.4 % at the 99th percentile) and moves deep lines by
-0.03 px (sP refers to the trace row, box-extracted ThAr to the slit average). Neither
changes the 20 % shallower cores of the deep telluric lines, so these are not caused by
the tilt.

Verified on the LFC (27-Nov-26, ~/Instruments/SALT-HRS/LFC/slitdec_ox): new keyword
CURV_POLY (column degree of c2, default 1). In HIGH STABILITY mode c2 rises steeply over
the first ~1500 columns; POLY=3, CURV_POLY=3, ORDER_POLY=3 halves the systematic error
of the linear c2 (0.04 -> 0.02 px fibre 0, 0.08-0.12 -> 0.04-0.12 px fibre 1, at the
outermost rows). For the noisier ThAr the default terms are best. Gaussian centroids of
single lines row by row agree with the block cross-correlation to 0.01-0.03 px (fibre 0,
ThAr) and 0.02-0.06 px (fibre 1); slicer steps up to 0.10 / 0.17 / 0.2 px are not
modelled. Maps from frames of 6 and 7 Nov agree to 0.007-0.010 px rms at dy = +-12.
Median comb FWHM 3.12 px without tilt, 2.51 px with; ThAr 4-5 px (reduce.so, no tilt)
-> 2.1-2.8 px. The two modes need separate maps (LFC: HIGH STABILITY, 65 traces;
science ThAr: HIGH RESOLUTION, 32 orders).

**LFC and ThAr extraction (27/30-Nov-26).** 16 full-band comb frames and the July ThAr,
SF_SMOOTH 2, OSAMPLE 10, swath 400, ox 8, mu3_x 1.64e-4, mu1_y 1e-2, no weights, no
scattered-light subtraction. Uncertainties follow photon noise (sigma/sqrt(flux) = 1.01);
lines near swath joins behave like the others. Comb mode intensities change by factors
0.3-3 between exposures (real). LFC master bias: salt_hrs_red.bias.fits is the sum of 11
frames (reduce.pro now divides); gain 2.301 e-/ADU, read noise 3.6 e-. Re-extracted with
SlitDec on 30-Nov-26: median |new/old - 1| 2-5e-5, no line shift, FWHM unchanged, 2 more
zero columns per trace end. In faint traces (below ~25) a few 50-column blocks differ by
up to 3x between the two (54 of 4833 in R202511070024); plain row sums favour the new
one 34:20, but neither is reliable there.

**Weights (synthetic, Gaussian slit sigma 4 rows in 40, tilt -0.15, RN 5 e-, 30 noise
realisations).** Model weights reach the optimal-extraction (Horne) limit: noise 0.0253
vs 0.0248 at 2000 e- per column, 0.0877 vs 0.0874 at 300, 0.0060 vs 0.0058 at 30000;
unweighted 0.0264 / 0.0885 / 0.0065 (6-12 % worse, most at high flux). Bias < 1e-3 for
both. With weights the chi^2 curvature varies along x as 1/flux while the penalty uses
the swath median, so line cores get a slightly weaker filter (harmless); a local
normalisation would keep R(nu) exact everywhere.

## Penalties: mu_k in x and y (penalty_design.py, sl_penalty_study.py)

`slitdec_ox2` takes `mu_x[k-1]`, `mu_y[k-1]` (k = 1..15): penalty
sum_k mu_k F ∫ (d^k s)^2 in physical units, i.e. the filter 1/(1 + sum_k mu_k nu^2k),
nu in rad/px, independent of osample, osample_x, flux, weights (F = median diagonal
x os^2; coefficient on k-th differences mu_k · diag_med · os^(2k+1)). No mu_y: the
legacy lambda_sL (mean diagonal, 1st differences of subpixels). `slitdec_ox()` keeps
its (mu_x, sp_order, lambda_sL) API. info[4] = -11 on input returns in info[7..10]
the damping ratio ζ = mu1/(2√mu2) and nominal resolution π/ν½ [px] for x and y.
ζ ≥ 1: the penalty kernel is a convolution of two exponentials, so it cannot ring.
For the legacy lambda_sL, info[9] = −(equivalent mu1_y): REDUCE's lambda_sf = 2 at
osamp 10 is mu1_y = 1.9e-3, resolution 0.14 px, i.e. hardly any smoothing.

**x (penalty_design.py):** at the strength that whitens the noise (var/mean = 1),
all shapes (k = 1, 2, 3, critically damped 1+2) give the extracted pixel spectrum
the same ~2-2.5 % negative kernel lobes: in x the ringing comes from the pixel
band limit, not the penalty. k = 3 has the flattest transfer (0.997 at π/2 vs
0.956 for k = 1) and stays the default: mu3_x = 1.64e-4.

**y (sl_penalty_study.py, C code, 40 x 200 synthetic swaths, osample 10):**
penalties compared at equal nominal resolution r.
- Edges blurred to ~1 px (realistic): no penalty rings (≤ 0.5 %).
- Edges sharper than a pixel (0.25 px): every penalty rings with ~1 px period,
  4 % with good phase coverage, 10 % with none (|c1| = 1); the cause is information
  the pixels never recorded, and only smoothing (larger r) reduces it.
- Pure k = 2 is worse in both respects: still rings 4-7 % at r = 1 px where
  k = 1 drops to 0.4-3 %, and amplifies noise 2.5x at small r. This matches
  REDUCE experience that the 1st-derivative term must be kept.
- Critically damped 1+2 ≈ k = 1 within a few %: no measurable gain from mu2_y.
- Realistic 1 px edges: r = 0.3 px (mu1_y = (0.3/π)^2 = 9e-3) keeps the edge width of
  legacy (r ≈ 0.1-0.14) with 1.6x lower noise; r = 0.6 widens edges by 0.2 px.
So use k = 1 in y; mu1_y ≈ 1e-2 is a reasonable start. Choosing r per swath from the data (GCV or discrepancy principle) is the
objective next step.

## Not done

- Real frames: the ANDES flat/FP in `~/ANDES/E2E/fp_slitAB` are not on this machine.
- CRIRES+ through IDL REDUCE: tested in IDL on one saved swath (test.sav); full mkslitf runs on CRIRES+ frames not done.
- Slicer steps: per-row offsets (slitdeltas in slitdec_ox2) are not passed from IDL yet;
  get_shear returns them (ROW_OFFSETS) per block. In simulation the SALT-HRS steps
  (0.3 px peak to peak) shift slitdec_ox lines by only +0.005 px when not modelled.
- mkslitf.pro: the first and last swath of an order copy the edge columns that
  slitdec_ox sets to 0 (blz starts/ends with zeros, as with reduce.so); since 30-Nov-26
  that is the full margin (shift + 2). Since 26-Nov-26
  delta_x comes from the tilt only: slitdec forced delta_x = 1 whenever the spectrum was
  smoothed, slitdec_ox inherited it (kx > 0), but its sP band is sized for the penalty
  separately. With a vertical slit every order now keeps its first and last column
  (HARPS simulator: all 71 orders had 0 at both ends). This held until 30-Nov-26; with
  the full margin every order loses at least 2 columns per end again.
- Memory: the zeta list holds ≈ (osample+1)(osample_x+1) entries per pixel
  (≈ 90 MB for a 500 × 136 swath at 8/8; the list length is now counted exactly).
- Speed: no flat fast path for osample_x > 1; 5× (ox 8) to 10× (ox 16) slower than
  slitdec.c on a tilted swath.
- The uncertainty estimate is unchanged (residual based, per column).
