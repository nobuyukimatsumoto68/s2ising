# Chunk 5 precision plan — exact integer accumulation for the IR tail

Serious design note (user 2026-07-25): "We'll be interested in the IR tail; that's where we have severe cancellation. double is unnecessary unless we divide to take the average." Goal: make the correlator pipeline **exact up to a single final division**, so the small IR-tail signal is not eaten by roundoff.

## 1. Where cancellation actually happens

Two distinct sources; only one is reducible:

**(a) REDUCIBLE — the connected subtraction (the IR tail).**
$$\langle A_x B_y\rangle_c = \langle A_x B_y\rangle - \langle A_x\rangle\langle B_y\rangle .$$
For eps-eps, $\langle\varepsilon\rangle\ne0$ and at large separation $\langle\varepsilon_x\varepsilon_y\rangle\to\langle\varepsilon\rangle^2$, so the connected part is a **small difference of two $O(1)$ numbers** — severe cancellation in the IR (antipodal) region. For ss, $\langle s\rangle\approx0$ so it is milder, but the same structure.

Key point: $A,B\in\{s=\pm1,\ \varepsilon\in[-6,6]\}$ are **integers**, so
$$\langle A_xB_y\rangle_c=\frac{n\sum_c A_x B_y-\big(\sum_c A_x\big)\big(\sum_c B_y\big)}{n^2},$$
and the **numerator is an exact integer** ($n=$ #configs). Computing it in integer arithmetic and dividing once gives the connected correlator with ZERO cancellation loss. This is the whole game.

**(b) IRREDUCIBLE — the $Y_{\ell m}$ projection + degeneracy variance.**
$a_{\ell m}=\sum_x w_x Y_{\ell m}(\hat x)\,\sigma_x$ uses irrational $w_x,Y_{\ell m}$, and $V_\ell=\mathrm{Var}_m|a_{\ell m}|^2$ is a small (rotation-breaking) residual. These are floating-point by nature. BUT: the cancellation here is bounded by machine epsilon ($\sim10^{-15}$ rel.), which is far below the Monte-Carlo statistical error ($\sim10^{-3}$). So double suffices for (b) **provided its input (the connected correlator) is already exact** from (a). Optional hardening (long double / compensated sums) only if a diagnostic shows it matters.

## 2. Principle

- **Accumulate exact integers** (int64) in the measurement — never a running double mean.
- **Store per-bin integer SUMS + the config count**, not the double average.
- **Defer every division to the analysis**, and do the connected subtraction and the jackknife re-summation in **exact integer arithmetic**, dividing once at the end.

## 3. Measurement changes (`correlator_claude.h`)

Accumulators become `int64`:
- `sum_ss[nb*N]`, `sum_ee[nb*N]` : $\sum_c s_{x_0}s_y$, $\sum_c \varepsilon_{x_0}\varepsilon_y$ (exact).
- `sum_s1[nb]`, `sum_e1[nb]` : orbit-summed one-point $\sum_c\sum_{y\in\text{orbit}} s_y$ (exact).
- `cluster_sum` (int64), `nwolff` (int64) per bin.

`meas()`: products of `int` spins/eps into `int64` accumulators (was `double`). eps computed as `int`.

Per bin, write the **raw int64 sums** + `nconf` (already int64). No scaling, no division.

### Precision budget (int64 range = 9.22e18)
- ss per-bin sum: $|\cdot|\le$ binsize $\le 10^5$. Trivial.
- eps per-bin: $\le 36\cdot$ binsize $\le 3.6\times10^6$.
- Connected numerator over the FULL sample ($n\sim10^7$ configs, 100 bins x 1e5):
  $n\sum\varepsilon\varepsilon\lesssim 10^7\cdot(36\cdot10^7)=3.6\times10^{15}$; $(\sum\varepsilon)^2\lesssim(6\cdot10^7)^2=3.6\times10^{15}$. Both $<9.2\times10^{18}$ -> **int64 OK to ~1e8 total configs**. Use `__int128` in the analysis connected numerator for headroom (cost negligible).

## 4. Storage schema (.h5)

Datasets become **int64 SUMS** (same 8 bytes as double, so no size change):
```
/corr/ss_corr      int64 [nbin, nb, N]   sum_c s_{x0} s_y      (per bin)
/corr/epseps_corr  int64 [nbin, nb, N]   sum_c eps_{x0} eps_y
/corr/s1           int64 [nbin, nb]      sum_c sum_{y in orbit} s_y
/corr/eps1         int64 [nbin, nb]      sum_c sum_{y in orbit} eps_y
/corr/nconf        int64 [nbin]          configs in the bin (divisor)
/corr/cluster_sum  int64 [nbin]          sum of Wolff cluster sizes in the bin
/corr/nwolff       int64 [nbin]          # Wolff updates in the bin
```
Add attr `/corr.datatype = "intsum"` (pilot files are legacy `"doublemean"`). One-point divisor in analysis: `nconf * npts[orbit]` (npts from geometry).

## 4b. DISK SIZE — narrow integer types at binsize=1e5 (PRODUCTION)

**Integers never lose precision by narrowing — they hold the value exactly or they
OVERFLOW (wrap mod 2^b) and corrupt.** No graceful degradation like float. So the
only rule: the type's range must strictly contain the max possible |sum|. Once it
does, the stored value is BIT-EXACT and identical to int64/exact-double.

Ranges at **binsize = 1e5** (per bin), and the minimal safe type:

| dataset | max |sum| @1e5 | int16 (±3.3e4) | int32 (±2.1e9) | choice |
|---|---|---|---|---|
| ss_corr  $\sum s s$          | $10^5$   | OVERFLOW | fits (x2e4 margin) | **int32** |
| epseps_corr $\sum\varepsilon\varepsilon$ | $36\cdot10^5=3.6\times10^6$ | OVERFLOW | fits (x600 margin) | **int32** |
| s1  $\sum\sum_{orbit}s$       | $120\cdot10^5=1.2\times10^7$ | OVERFLOW | fits | **int32** |
| eps1                         | $720\cdot10^5=7.2\times10^7$ | OVERFLOW | fits (x30 margin) | **int32** |
| cluster_sum ($\approx$KFLIP$\cdot N\cdot$bs) | $2\cdot1.6e5\cdot1e5=3.3\times10^{10}$ | — | OVERFLOW | **int64** |
| nconf, nwolff                | $\sim10^5,\ \sim7\times10^5$ | — | fits | int64 (free, 1/bin) |

**Answers to the questions:**
- **Do we need int64 for the bulk?** NO. At binsize=1e5 the bulk arrays (ss, eps,
  s1, eps1) all fit **int32** with 30x-2e4x headroom -> **2x smaller than double, zero
  info lost**. int32 stays safe up to binsize ~5.9e7 (the eps-limited case
  $36\cdot$bs$<2^{31}$). The ONLY int64 needed is the per-bin scalar `cluster_sum`
  (~3.3e10 at L=128) — but it is one value per bin, so its width is irrelevant to
  disk.
- **What is lost at int16?** At binsize=1e5, EVERYTHING bulk OVERFLOWS int16 (ss hits
  1e5 >> 32767; eps hits 3.6e6). Overflow = silent wraparound = CORRUPT data (wrong,
  not merely imprecise). So int16 is UNUSABLE here — it would not "lose the tail,"
  it would garble every bin. (int16 is only viable if binsize<=32767 AND the
  observable range fits, e.g. ss-only at binsize<=1e4 — not our production case.)
- **What is lost at int32?** NOTHING. Every sum is within range, stored bit-exact.

So production (binsize=1e5): **int32 for all bulk correlators (2x vs double, exact),
int64 for the 3 per-bin scalars.** Add a defensive `assert(|sum| < INT32_MAX)` at
write so a mis-set binsize can never silently corrupt.

Accumulate in int64 mid-bin (no overflow during summation), cast to int32 in one
pass at write (values provably in range). At L=128: `ss_corr` 1.79 -> **0.89 GB/bin**,
`epseps_corr` 1.79 -> 0.89 GB/bin.

**IR tail + compression (the real tail win):** narrowing to int32 is a flat 2x; it
does NOT specially shrink the IR tail, because one dataset has one dtype set by the
LARGE near-diagonal (UV) values. The IR tail's smallness is captured by
`shuffle`+`gzip` instead: antipodal sums are tiny ints (~$\langle\sigma\sigma\rangle\cdot$bs
~ 1e3, mostly leading-zero bytes), which compress hard and losslessly. Since most
(x,y) pairs are large-separation, this can give a further few x on the int32 base.
The earlier "no gzip" was for noisy doubles and does not apply to integer sums.
Benchmark shuffle+gzip on one L=128 bin once the int schema is in; decide from the
number. Exact either way.

## 5. Analysis changes (`ylm_jackknife_claude.py`)

1. Read int64 bin sums. Jackknife leave-one-out sums are exact integers: `S_jack = S_total - S_bin_i` (numpy int64, or python int for the connected numerator).
2. **Connected correlator, exact:** per orbit-pair, `Cconn_num = n*Sxy - Sx*Sy` in int (python int / int128), then `Cconn = Cconn_num / n^2` as float64 ONCE. This is the cancellation-free IR tail.
3. Reconstruct full C (exact index remap of the exact sums).
4. Orbit-wise Z (float), $Y_{\ell m}$ projection (float), $V_\ell$ (float) — irreducible part (b); input is exact.
5. Optional diagnostic: recompute a few IR-tail connected values in `mpmath`/`long double` and confirm float64 agrees to $\gg$ MC error.

## 6. Migration / rollout

- Pilot `.h5` are legacy double-mean (throwaway benchmark) — analysis keeps a `datatype` branch to read them, or we simply don't reuse them for physics.
- Production adopts `intsum`. This supersedes the double-mean `write_and_clear` I just added (cluster obs stays, but as int sums).
- Since we PIVOTED to single-stream + jackknife (see [[farming-strategy]]), and the pilot is only a thermalization/timing benchmark, switching the schema now costs nothing downstream.

## 7. Open questions
1. int64 everywhere vs `__int128` for the connected numerator — propose int64 storage, int128 only in the analysis subtraction. Confirm max total #configs target (sets whether int64 suffices).
2. Do we ever need exact beyond the connected subtraction (i.e. is double OK for the $Y_{\ell m}$/`V_l` step)? Proposed yes; verify with an mpmath spot-check on the IR tail.
3. Keep storing the raw two-point $\sum s_{x_0}s_y$ (not connected) so Z / estimator choices stay free in analysis? Proposed YES (matches route (b) flexibility) — connected is formed in analysis from the stored $\sum s_{x_0}s_y$, $\sum s$.
4. eps operator as `int` end-to-end (currently `double`-returning) — switch `SpinTri::eps` to return `int`.
