* ==============================================================================
* F3. THE DESIGN: THE EFFECTIVE MINIMUM, THE COUNTERFACTUAL PAY AND THE BM ELASTICITY
* ==============================================================================
* Stage:    3. The empirical design (the methodology and the main results of the thesis)
* Purpose:  measures how much of the rise of the BM elasticity from the base year (ybase,
*           2013) to y1 (2024) the minimum wage caused by compressing pay. The
*           effective-minimum regressions of Lee (1999), as Autor, Manning and Smith
*           (2016) run them, on the labour markets (SETTINGS: market, regions within
*           sectors): how each percentile of a market's pay, as a distance from a
*           reference percentile of the same market and year (SETTINGS: ref, the 75th),
*           moves with the minimum wage as a distance from that reference (the effective
*           minimum), net of market effects, year effects and a trend for each market. From them, y1's pay with the real minimum held at its level of the
*           base year (the counterfactual); and the elasticity on that distribution,
*           beside the actual ones.
* Inputs:   auxiliary datasets/<pay>/F1_minimum_wage.dta, F2_axes.dta;
*           auxiliary datasets/<pay>/<market>/F1_bins.dta, F1_years.dta (F1, F2)
* Outputs:  in the folder of the pay measure and of the markets (<pay>/<market>),
*           auxiliary datasets: F3_points.dta, F3_last.dta, F3_coefficients.dta,
*           F3_info.dta, F3_cf_bins.dta, F3_cf_years.dta, F3_boot.dta, F3_band.dta;
*           graphs: F3_effects.pdf (the effect of the minimum by percentile),
*           F3_density.pdf (the pay distribution with and without the rise of the
*           minimum), F3_eps.pdf (the elasticity with and without it);
*           tables: F3_effects.csv (the figure's points), F3_average.csv (the table of
*           the results: the average elasticity, the minimum's share of its growth, with
*           the bootstrap's intervals; the decomposition), F3_numbers.csv (the other
*           numbers quoted in the text);
*           logs/<pay>/F3_design.log
* Used by:  the thesis (methodology and results); F4 (the robustness tests) reads
*           F3_points.dta, F3_last.dta, F3_coefficients.dta, F3_cf_bins.dta and
*           F3_cf_years.dta
* ------------------------------------------------------------------------------
* DETAILS
* ------------------------------------------------------------------------------
* The design, in five steps (the programs are in F_programs.do, shared with F4):
*   1 Markets and pay. One pay scale for every year: real pay (prices of pbase) as a
*     multiple of y1's real minimum (z, in logs; f3_scale). The points of each
*     market-year's pay: point i is the pay below which i / G of its workers are paid
*     (G = 200: every half percentile, 199 points; f3_points).
*   2 The regression, for each point q of market m's pay in year t (f3_pctreg):
*       z_mt(q) - z_mt(ref) = b1(q) e_mt + b2(q) e_mt^2 + a_m(q) + l_t(q) + d_m(q) t + u_mt(q),
*       e_mt = ln MW_t - z_mt(ref), the effective minimum,
*     market effects a_m, year effects l_t and a linear trend for each market d_m t
*     (SETTINGS: trends = 1), OLS, the market-years weighted by their
*     worker-years, standard errors clustered by market; the markets with at least nmin
*     worker-years in every year from y0 to y1 (a balanced panel). The effect of the
*     minimum wage at q is its average marginal effect, b1 + 2 b2 e at the worker-weighted
*     mean of e over the
*     market-years. With one national minimum, year effects are what separates the
*     minimum from the cycle; market effects take out the permanent differences in the
*     spread of pay between markets whose pay is low and markets whose pay is high; the
*     markets' trends take out the slow changes (the workforce's education and age, the
*     mix of firms) that move a market's pay level and its spread together over the
*     years, which the regression would otherwise read as the minimum's effect. The
*     percentiles above the reference, which the minimum should not move, are the test:
*     without the trends their estimates are negative and significant, with them close
*     to zero (F4 runs the regression without the trends).
*   3 The counterfactual (f3_pctcf; Lee's, and Autor, Manning and Smith's equation 3): the
*     regression of step 2 evaluated at the effective minimum of y1 less the real rise of
*     the minimum since the base year, the reference percentile, the effects, the trends
*     and the residual held: every point of each market's pay of y1 below the reference moves by
*       b1 e + b2 e^2 - [b1 (e - rise) + b2 (e - rise)^2].
*     Lowering the minimum raises nobody's pay, and nobody paid y1's minimum or more
*     falls below the base year's real minimum (Lee's censoring). Every market of the
*     definition gets it, with the coefficients of the regressions' markets; the markets
*     are added up.
*   4 The elasticity of three pay distributions: the base year's with its own kappa, and
*     y1's and y1's with the real minimum of the base year, both with the kappa of y1,
*     so that the last two differ only in the pay distribution (f3_scen); averaged over
*     the workers of y1, each at their own wage, and by wage band (f3_average).
*   5 The bootstrap (SETTINGS: boot draws, boot_seed): the uncertainty of the
*     counterfactual from the estimation of the regressions. In each draw the markets are
*     drawn with replacement (the regressions' clusters), the regressions of every point
*     below the reference are estimated again on the drawn markets (each drawn copy with
*     its own market effect), and their coefficients move the points of the ACTUAL
*     markets of y1 as in step 3. The pay of the base year and of y1, kappa and the
*     markets' points are held. From the draws: the 95% band (2.5th and 97.5th
*     percentiles, point by point) of the counterfactual density and elasticity, shaded
*     in the figures, and percentile intervals of the elasticity without the rise and of
*     the minimum's share (all workers and by band). The regressions of a draw are
*     computed from each market's cross-products, net of its market effect and trend (Mata), so a
*     draw takes about half a second; draw 0 (every market once) reproduces the point
*     estimates (checked in the log).
*
*   F3.1 the percentiles and the regressions
*        -> F3_points.dta (market, year and point: the pay of every market; s marks the
*           regressions' markets), F3_last.dta (market and point: y1's pay),
*           F3_coefficients.dta (point: b1, b2, the effect and its standard error),
*           F3_info.dta (the run's numbers)
*   F3.2 the effect of the minimum wage by percentile: the main design; and the three OLS
*        specifications (year effects; market and year effects; market and year effects
*        and the markets' trends) with each reference percentile (ref and refs_r: the
*        median, the 75th, the 90th) side by side, the figure that argues the choice
*        -> tables/F3_effects.csv, F3_effects_ols.csv; graphs/F3_effects.pdf,
*           F3_effects_ols.pdf; F3_effects_ols.dta
*   F3.3 y1's pay with the real minimum of the base year
*        -> F3_cf_bins.dta, F3_cf_years.dta (the pay bins and the kappa of the three
*           distributions)
*   F3.4 the bootstrap of the counterfactual (skipped with boot = 0)
*        -> F3_boot.dta (draw and band: the elasticity without the rise and the minimum's
*           share), F3_band.dta (point of pay: the 95% band of the density and the
*           elasticity without the rise)
*   F3.5 the pay distribution and the elasticity with and without the rise of the
*        minimum; the average elasticity and the minimum's share of its growth
*        -> graphs/F3_density.pdf, F3_eps.pdf; tables/F3_average.csv, F3_numbers.csv
*   F3.2 to F3.5 read only saved files, so each runs on its own after the header once
*   F3.1 has run (F3.4 and F3.5 after F3.3).
*
* --- Caveats ---
* - With one national minimum, e differs across markets only through the reference
*   percentile. Where the minimum bites deep the reference is itself lifted, so the
*   effects are measured against a reference that moves: the higher it is, the less so
*   (F4 runs the median and the 90th percentile).
* - The reference percentile is on both sides of the regression (the division bias of
*   Autor, Manning and Smith): F4 runs their answer, an instrumented regression, in two
*   versions.
* - The counterfactual leaves the reference percentile and everything above it as they
*   are.
* - Not causal estimates: nothing moves the minimum differently across markets.

clear all
set more off
version 17.0

* --- Folders, data and settings: set in the SETTINGS block of 00_Master.do ---
if "$dofiles" == "" | "$logs" == "" | "$auxdata" == "" | "$tables" == "" | "$graphs" == "" | "$y0" == "" | "$ybase" == "" | "$nmin" == "" | "$market" == "" | "$ref" == "" | "$c_ink" == "" | "$fig_w" == "" {
    di as error "Folders or settings not set: run the SETTINGS block at the top of 00_Master.do first"
    exit 198
}
local M   $market                                // the definition of the labour markets
foreach d in logs auxdata tables graphs {
    capture mkdir "${`d'}/$pay"
    if "`d'" != "logs" capture mkdir "${`d'}/$pay/`M'"
}
capture log close
log using "$logs/$pay/F3_design.log", replace text

local mw_file    "$auxdata/$pay/F1_minimum_wage.dta"  // input (F1): the minimum by year
local A          "$auxdata/$pay/`M'"                  // the markets' files (F1) and this file's
local T          "$tables/$pay/`M'"
local GR         "$graphs/$pay/`M'"
local yf         $y0                             // the first year of the data
local y0         $ybase                          // the base year and the last year
local y1         $y1
local pbase      $pbase                          // real pay in euros of this year
local hft        $hft                            // hours a month of a full-timer
local gstep      $gstep                          // g, G and eps are drawn at points this far apart (log points)
local bw         $bw                             // kernel bandwidth of the pay densities, log points
local nmin       $nmin                           // the markets with fewer worker-years in any year from y0 to y1 are left out of the regressions
local ref        $ref                            // the reference percentile
local spec       2                               // the specification of f3_pctreg: market and year effects, OLS ...
local trend = cond("$trends" == "1", "trend", "")    //   ... with a linear trend for each market (SETTINGS: trends)
local tr    = cond("$trends" == "1", "mkt#c.year", "")
local spname = cond("$trends" == "1", "market and year effects and market trends (OLS)", "market and year effects (OLS)")
local boot = cond("$boot" == "", 0, 0$boot)      // F3.4: the bootstrap's draws (0: none)
local bseed = cond("$boot_seed" == "", 20261202, 0$boot_seed)
local G          200                             // the points of each market-year's pay: every 1 / G of its workers (199 points)
local fstep      10                              // F3.2's figure: a point every fstep points (10: every 5 percentiles) ...
local flo        20                              //   ... from this point (20: the 10th percentile) ...
local fhi        180                             //   ... to this one (180: the 90th)
local ci         95                              // the intervals, percent
local refs_all   "$ref $refs_r"                  // F3.2's figure of the OLS specifications: every reference percentile
local refs_all : list uniq refs_all
local refs_all : list sort refs_all
local paylab : copy global paylab_$pay           // the figures' pay axis
local xlab       "`paylab' (`pbase' euros, log scale)"
local cf_name    "`y1' counterfactual"            // the name in the legends of y1's pay with the base year's minimum
run "$dofiles/F_programs.do"

foreach f in "`mw_file'" "`A'/F1_bins.dta" "`A'/F1_years.dta" {
    capture confirm file "`f'"
    if _rc {
        di as error "`f' not found: run F1_sample.do first"
        exit 601
    }
}
capture confirm integer number `ref'
if _rc | !inrange(0`ref', 10, 95) | mod(0`ref' * `G', 100) != 0 {
    di as error "ref (SETTINGS): `ref' is not a whole percentile from 10 to 95"
    exit 198
}
local ib = `ref' * `G' / 100                     // the reference's point
di as text "F3: pay $pay, markets `M', reference percentile `ref', `spname'"

* --- The real minimum of the base year and of y1 (log, monthly, euros of pbase) and its
*     rise ---
use year lrmw if inlist(year, `y0', `y1') using "`mw_file'", clear
quietly summarize lrmw if year == `y0', meanonly
local m0 = r(mean)
quietly summarize lrmw if year == `y1', meanonly
local m1 = r(mean)
local dl = `m1' - `m0'
di as text "The real minimum, `y0'-`y1': " %5.2f exp(`m0') / `hft' " to " %5.2f exp(`m1') / `hft' " euros an hour of `pbase' (+" %5.3f `dl' " log points)"
clear

* ------------------------------------------------------------------------------
* F3.1 THE PERCENTILES AND THE REGRESSIONS
* ------------------------------------------------------------------------------
tempfile FINE
f3_pctdata, market(`M') fine("`FINE'") out("`A'/F3_points.dta") nmin(`nmin') g(`G')
local nmk = r(markets)
local nmy = r(market_years)
di as text "Regressions: `nmk' markets, `nmy' market-years"
quietly use "`A'/F3_points.dta", clear
label data "F3: the points of the pay of each market and year (`M')"
quietly save "`A'/F3_points.dta", replace
* the workers of the regressions' markets among those of the definition's, y0 to y1
preserve
    quietly keep if i == `G' / 2
    quietly summarize tot, meanonly
    local nall = r(sum)
    quietly summarize tot if s, meanonly
    local cover = 100 * r(sum) / `nall'
restore
quietly keep if year == `y1'
keep mkt i z tot s
sort mkt i
label data "F3: the points of each market's pay of `y1'"
quietly save "`A'/F3_last.dta", replace
f3_pctreg, points("`A'/F3_points.dta") ref(`ref') spec(`spec') out("`A'/F3_coefficients.dta") g(`G') fstep(`fstep') flo(`flo') fhi(`fhi') `trend'
local km = r(kbar)
quietly use "`A'/F3_coefficients.dta", clear
label data "F3: the regressions of each percentile on the effective minimum (`M', reference `ref')"
quietly save "`A'/F3_coefficients.dta", replace
list pctile b1 b2 me se if mod(i, 20) == 0, noobs sep(0)
* --- the effective minimum of the regressions' market-years (worker-weighted), and the
*     run's numbers ---
quietly use mkt year i z tot mw s if s & i == `ib' using "`A'/F3_points.dta", clear
gen double e = mw - z
quietly summarize e [aw = tot], detail
local e_mean = r(mean)
local e_sd   = r(sd)
local e_p10  = r(p10)
local e_p90  = r(p90)
quietly summarize e [aw = tot] if year == `y0'
local e_0 = r(mean)
quietly summarize e [aw = tot] if year == `y1'
local e_1 = r(mean)
quietly reghdfe e [aw = tot], absorb(mkt year `tr') resid(re)
quietly summarize re [aw = tot]
local e_within = r(sd)
di as text "The effective minimum (log minimum less log `ref'th percentile), market-years weighted by workers: mean " %6.3f `km' ", sd " %5.3f `e_sd' " (net of the regressions' effects " %5.3f `e_within' "); mean in `y0' " %6.3f `e_0' ", in `y1' " %6.3f `e_1'
clear
quietly set obs 1
gen int ref = `ref'
gen long markets = `nmk'
gen long market_years = `nmy'
gen double cover = `cover'
gen double kbar = `km'
gen double e_mean = `e_mean'
gen double e_sd = `e_sd'
gen double e_within = `e_within'
gen double e_p10 = `e_p10'
gen double e_p90 = `e_p90'
gen double e_base = `e_0'
gen double e_last = `e_1'
label var ref          "Reference percentile"
label var markets      "Markets of the regressions"
label var market_years "Market-years of the regressions"
label var cover        "Their share of the worker-years of all the markets of the definition, `yf'-`y1' (%)"
label var kbar         "Effective minimum, worker-weighted mean over the market-years (the average marginal effect's point)"
label var e_mean       "... mean (the same)"
label var e_sd         "... standard deviation"
label var e_within     "... standard deviation net of the regressions' effects (market, year, the markets' trends)"
label var e_p10        "... 10th percentile"
label var e_p90        "... 90th percentile"
label var e_base       "... mean in `y0'"
label var e_last       "... mean in `y1'"
label data "F3: the run's numbers"
quietly save "`A'/F3_info.dta", replace

* ------------------------------------------------------------------------------
* F3.2 THE EFFECT OF THE MINIMUM WAGE BY PERCENTILE
* ------------------------------------------------------------------------------
capture confirm file "`A'/F3_coefficients.dta"
if _rc {
    di as error "`A'/F3_coefficients.dta not found: run F3.1 first"
    exit 601
}
quietly use i pctile me se if mod(i, `fstep') == 0 & inrange(i, `flo', `fhi') using "`A'/F3_coefficients.dta", clear
quietly set obs `=_N + 1'                              // the reference percentile itself: its distance to itself is zero
quietly replace pctile = `ref' in L
quietly replace me = 0 in L
quietly replace se = 0 in L
quietly drop if pctile > 100 * `fhi' / `G' | pctile < 100 * `flo' / `G'
local zc = invnormal(1 - (1 - `ci' / 100) / 2)
gen double lo = me - `zc' * se
gen double hi = me + `zc' * se
sort pctile
preserve
    keep pctile me se lo hi
    label var lo "Lower end of the `ci'% interval"
    label var hi "Upper end"
    format me se lo hi %9.3f
    list, noobs sep(0)
    export delimited using "`T'/F3_effects.csv", datafmt replace
restore

* Figure: the effect of the minimum wage along the pay distribution. Caption notes: after
*   Lee (1999) and Autor, Manning and Smith (2016). One regression per percentile: the log
*   distance of the percentile of a market's pay from the 75th percentile of the same
*   market and year, on the effective minimum (log minimum wage minus log 75th
*   percentile) and its square, with market effects, year effects and market-specific
*   linear trends (OLS), market-years weighted
*   by their workers; the line is the average marginal effect over the market-years (the
*   derivative at the worker-weighted mean effective
*   minimum, b1 + 2 b2 e. Shaded: 95% interval, standard errors clustered by market.
*   Vertical line: the reference percentile. Markets: regions within sectors (those with
*   at least 500 workers in every year); 2011-2024.
quietly summarize hi, meanonly
local ytop = ceil(4 * max(r(max), 0)) / 4
quietly summarize lo, meanonly
local ybot = floor(4 * min(r(min), 0)) / 4
bm_lab `ybot'(0.25)`ytop', format(%9.2f)
twoway (rarea lo hi pctile, fcolor("$c_ink%12") lwidth(none))                                   ///
       (line me pctile, lcolor("$c_ink") lwidth(1.1pt)),                                        ///
    yline(0, lcolor("$c_mid") lwidth(0.4pt)) xline(`ref', lcolor("$c_mid") lpattern(dash) lwidth(0.6pt)) ///
    yscale(range(`ybot' `ytop')) ylabel(`r(labels)') xlabel(10(10)90)                           ///
    xtitle("Percentile of pay") ytitle("Effect of the minimum wage")                            ///
    legend(order(2 "Effect of the minimum wage" 1 "`ci'% interval") rows(1) symxsize(6) symysize(2) keygap(1.2) colgap(3.5)) ///
    xsize($fig_ws) ysize(2.9)
bm_export using "`GR'/F3_effects.pdf"

* --- The three OLS specifications with each reference percentile (the figures' points
*     only; the main design's own estimates where they are the same) ---
tempfile EO E1
local first = 1
foreach rf of local refs_all {
    foreach v in 1 2 3 {
        local sp = cond(`v' == 1, 1, 2)
        local op = cond(`v' == 3, "trend", "")
        if `rf' == `ref' & "`op'" == "`trend'" & `sp' == `spec' {
            quietly use i pctile me se using "`A'/F3_coefficients.dta", clear
        }
        else {
            quietly f3_pctreg, points("`A'/F3_points.dta") ref(`rf') spec(`sp') out("`E1'") g(`G') fstep(`fstep') flo(`flo') fhi(`fhi') `op' figonly
            quietly use i pctile me se using "`E1'", clear
        }
        quietly keep if mod(i, `fstep') == 0 & inrange(i, `flo', `fhi')
        quietly set obs `=_N + 1'                        // the reference itself
        quietly replace pctile = `rf' in L
        quietly replace me = 0 in L
        quietly replace se = 0 in L
        gen byte isref = _n == _N
        gen int ref = `rf'
        gen byte v = `v'
        if !`first' append using "`EO'"
        quietly save "`EO'", replace
        local first = 0
    }
    di as text "  F3.2: reference percentile `rf' done, " c(current_time)
}
quietly use "`EO'", clear
drop i
gen double lo = me - `zc' * se
gen double hi = me + `zc' * se
label define f3_v 1 "Year effects" 2 "Market and year effects" 3 "Market and year effects, market trends", replace
label values v f3_v
label var ref   "Reference percentile"
label var v     "Specification (OLS)"
label var me    "Average marginal effect of the minimum wage"
label var se    "Its standard error (clustered by market)"
label var isref "The reference percentile itself"
sort ref v pctile
quietly save "`A'/F3_effects_ols.dta", replace
preserve
    decode v, gen(spec)
    keep ref spec pctile me se lo hi
    order ref spec pctile me se lo hi
    format me se lo hi %9.3f
    export delimited using "`T'/F3_effects_ols.csv", datafmt replace
restore
list ref v pctile me se if inlist(pctile, 10, 25, 50, 75, 80, 90) & !isref, noobs sepby(ref v)

* Figure: the effect of the minimum wage along the pay distribution under the three OLS
*   specifications, a panel per reference percentile. Caption notes: one regression per
*   percentile: the log distance of the percentile of a market's pay from the reference
*   percentile of the same market and year (the median, the 75th, the 90th) on the
*   generalized Kaitz index (log minimum wage minus log reference percentile) and its
*   square; the line is the average marginal effect over the market-years (the
*   derivative at the worker-weighted mean of the index). Light grey: year
*   effects; grey: market and year effects; black: market and year effects and
*   market-specific linear trends. Hollow circle: the reference percentile. Shaded: 95%
*   intervals, standard errors clustered by market. Markets: regions within sectors;
*   2011-2024.
local i = 0
foreach b of local refs_all {
    local ++i
    label define f3_ref `b' "(`=char(96 + `i')') Relative to P`b'", modify
}
label values ref f3_ref
local nb : word count `refs_all'
local c_1 "$c_s1"                                   // the three specifications: light grey, grey, black (SETTINGS)
local c_2 "$c_s2"
local c_3 "$c_s3"
quietly summarize hi, meanonly
local ytop = ceil(4 * max(r(max), 0)) / 4
quietly summarize lo, meanonly
local ybot = floor(4 * min(r(min), 0)) / 4
bm_lab `ybot'(0.25)`ytop', format(%9.2f)
local pl
forvalues v = 1/3 {
    local pl `"`pl' (rarea lo hi pctile if v == `v', fcolor("`c_`v''%10") lwidth(none))"'
}
forvalues v = 1/3 {
    local pl `"`pl' (line me pctile if v == `v', lcolor("`c_`v''") lwidth(1.1pt))"'
}
* measured on the figure: the y title's margin takes back the room Stata keeps for the
*   minus signs of the labels; the x title's margin and the legend's shift centre them
*   under the panels (by() centres them on the whole figure)
twoway `pl' (scatter me pctile if isref & v == 3, msymbol(Oh) mcolor("$c_ink") msize(medium) mlwidth(0.6pt)), ///
    by(ref, cols(`nb') iscale(1) note("") legend(off) imargin(1 3 1 1))                        ///
    yline(0, lcolor("$c_mid") lwidth(0.4pt)) yscale(range(`ybot' `ytop')) ylabel(`r(labels)')  ///
    xlabel(10(20)90) xtitle("Percentile of pay", margin(l=17.2)) ytitle("Effect of the minimum wage", margin(r=-8.7))           ///
    subtitle(, size(9pt))                                                                       ///
    name(f3e0, replace) nodraw
graph combine f3e0, iscale(1) name(f3e, replace) nodraw fysize(`=100 * 2.7 / 3')
bm_strip, keys(line lcolor("`c_1'") lwidth(1.1pt) | line lcolor("`c_2'") lwidth(1.1pt) | line lcolor("`c_3'") lwidth(1.1pt)) ///
    order(1 "Year effects" 2 "Market and year effects" 3 "Market and year effects, market trends") xsize($fig_w) ysize(3) height(0.3) shift(0.26)
graph combine f3e bm_strip, cols(1) iscale(1) imargin(zero) graphregion(margin(zero)) xsize($fig_w) ysize(3)
bm_export using "`GR'/F3_effects_ols.pdf"
graph drop f3e0 f3e bm_strip

* ------------------------------------------------------------------------------
* F3.3 THE PAY OF THE LAST YEAR WITH THE REAL MINIMUM OF THE BASE YEAR
* ------------------------------------------------------------------------------
foreach f in F3_last F3_coefficients {
    capture confirm file "`A'/`f'.dta"
    if _rc {
        di as error "`A'/`f'.dta not found: run F3.1 first"
        exit 601
    }
}
tempfile CF
f3_pctcf, co("`A'/F3_coefficients.dta") last("`A'/F3_last.dta") ref(`ref') dl(`dl') out("`CF'") g(`G')
f3_scen, market(`M') cf("`CF'") bins("`A'/F3_cf_bins.dta") years("`A'/F3_cf_years.dta")
di as text "The pay of `y1' with the real minimum of `y0': done"

* ------------------------------------------------------------------------------
* F3.4 THE BOOTSTRAP OF THE COUNTERFACTUAL
* ------------------------------------------------------------------------------
* each market's cross-products net of its market effect (and trend), and the regressions of a draw
capture mata: mata drop f3_prep() f3_draw()
mata:
void f3_prep(string scalar id, string scalar xv, string scalar wv, string scalar yv, string scalar tv)
{
    external real matrix f3_A, f3_B
    real colvector m, w, wj, sel, t
    real matrix X, Y, Xd, Yd, Z, ZZ
    real scalar j, nm, K
    m = st_data(., id)
    X = st_data(., xv)
    w = st_data(., wv)
    Y = st_data(., yv)
    if (tv != "") t = st_data(., tv)                    // the trend's variable: each market's own constant and trend are taken out
    nm = max(m)
    K = cols(X)
    f3_A = J(nm * K, K, 0)
    f3_B = J(nm * K, cols(Y), 0)
    for (j = 1; j <= nm; j++) {
        sel = selectindex(m :== j)
        wj = w[sel]
        Z = J(rows(sel), 1, 1)
        if (tv != "") Z = (Z, t[sel] :- mean(t[sel]))
        ZZ = invsym(cross(Z, wj, Z))
        Xd = X[sel, .] - Z * (ZZ * cross(Z, wj, X[sel, .]))
        Yd = Y[sel, .] - Z * (ZZ * cross(Z, wj, Y[sel, .]))
        f3_A[((j - 1) * K + 1)::(j * K), .] = Xd' * (Xd :* wj)
        f3_B[((j - 1) * K + 1)::(j * K), .] = Xd' * (Yd :* wj)
    }
}
real matrix f3_draw(real scalar d)
{
    external real matrix f3_A, f3_B
    real colvector c, u
    real matrix A, B
    real scalar j, nm, K
    K = cols(f3_A)
    nm = rows(f3_A) / K
    if (d == 0) c = J(nm, 1, 1)
    else {
        c = J(nm, 1, 0)
        u = ceil(runiform(nm, 1) * nm)
        for (j = 1; j <= nm; j++) c[u[j]] = c[u[j]] + 1
    }
    A = J(K, K, 0)
    B = J(K, cols(f3_B), 0)
    for (j = 1; j <= nm; j++) {
        if (c[j] > 0) {
            A = A + c[j] * f3_A[((j - 1) * K + 1)::(j * K), .]
            B = B + c[j] * f3_B[((j - 1) * K + 1)::(j * K), .]
        }
    }
    return((invsym(A) * B)[1::2, .])
}
end
if `boot' > 0 {
    foreach f in F3_points F3_last F3_coefficients F3_cf_bins F3_cf_years {
        capture confirm file "`A'/`f'.dta"
        if _rc {
            di as error "`A'/`f'.dta not found: run F3.1 and F3.3 first"
            exit 601
        }
    }
    tempfile S12 CO CF BB BS BC
    * the regressions' data: a row per market-year, a column per point below the reference
    quietly use if s using "`A'/F3_points.dta", clear
    bysort mkt year: egen double zb = max(cond(i == `ib', z, .))
    gen double k = mw - zb
    gen double y = z - zb
    quietly keep if i < `ib'
    keep mkt year i y k tot
    quietly reshape wide y, i(mkt year k tot) j(i)
    gen double k2 = k^2
    quietly tab year, gen(yd)
    drop yd1
    egen long mid = group(mkt)
    sort mid year
    unab yv : y1-y`=`ib' - 1'
    unab dv : yd*
    local tvar = cond("`trend'" != "", "year", "")
    mata: f3_prep("mid", "k k2 `dv'", "tot", "`yv'", "`tvar'")
    quietly summarize mid, meanonly
    di as text "Bootstrap: `boot' draws of the " r(max) " markets"
    * the pay of the base year and of y1 (held)
    quietly use if scen < 3 using "`A'/F3_cf_bins.dta", clear
    quietly save "`S12'"
    local YF "`A'/F3_cf_years.dta"
    set seed `bseed'
    local first = 1
    forvalues d = 0/`boot' {
        mata: st_matrix("f3b", f3_draw(`d'))
        clear
        quietly set obs `=`ib' - 1'
        gen int i = _n
        gen double b1 = f3b[1, _n]
        gen double b2 = f3b[2, _n]
        if `d' == 0 {                                   // draw 0: every market once, the point estimates
            preserve
                quietly use i b1 if i < `ib' using "`A'/F3_coefficients.dta", clear
                rename b1 b1_est
                tempfile CK
                quietly save "`CK'"
            restore
            quietly merge 1:1 i using "`CK'", nogen
            gen double dd = abs(b1 - b1_est)
            quietly summarize dd, meanonly
            di as text "Draw 0 against the estimates: largest difference in b1 " %9.2e r(max)
            drop b1_est dd
        }
        quietly save "`CO'", replace
        f3_pctcf, co("`CO'") last("`A'/F3_last.dta") ref(`ref') dl(`dl') out("`CF'") g(`G')
        quietly use "`CF'", clear
        gen double x = round(z + `m1', $bstep)
        gen int year = `y1'
        gen byte scen = 3
        drop z
        append using "`S12'"
        quietly save "`BB'", replace
        quietly bm_curves scen "`BB'" "`YF'" `bw' `gstep' common
        quietly keep if scen == 3
        keep x g eps
        gen int draw = `d'
        if !`first' append using "`BC'"
        quietly save "`BC'", replace
        quietly f3_average, bins("`BB'") years("`YF'") m1(`m1')
        keep band eps_cf share_log
        gen int draw = `d'
        if !`first' append using "`BS'"
        quietly save "`BS'", replace
        local first = 0
        if mod(`d', 25) == 0 di as text "  draw `d' of `boot', " c(current_time)
    }
    * the draws' statistics
    quietly use "`BS'", clear
    label var draw      "Draw (0: the point estimates)"
    label var band      "Workers (all, or the band of pay in y1)"
    label var eps_cf    "Elasticity without the rise of the minimum"
    label var share_log "The minimum's share of the growth of the elasticity, in logs"
    sort draw band
    label data "F3: the bootstrap of the counterfactual (markets drawn with replacement)"
    quietly save "`A'/F3_boot.dta", replace
    * the band of the curves: 2.5th and 97.5th percentiles, point by point
    quietly use "`BC'" if draw > 0, clear
    gen long xi = round(x / `gstep')
    local lq = (100 - `ci') / 2
    foreach v in g eps {
        bysort xi: egen double `v'_lo = pctile(`v'), p(`lq')
        bysort xi: egen double `v'_hi = pctile(`v'), p(`=100 - `lq'')
    }
    bysort xi: gen int nd = _N
    quietly by xi: keep if _n == 1
    quietly keep if nd >= 0.9 * `boot'
    keep xi g_lo g_hi eps_lo eps_hi nd
    gen double x = xi * `gstep'
    label var g_lo   "Density without the rise: 2.5th percentile of the draws"
    label var g_hi   "... 97.5th"
    label var eps_lo "Elasticity without the rise: 2.5th percentile"
    label var eps_hi "... 97.5th"
    drop nd
    order x xi
    label data "F3: the bootstrap's `ci'% band of the counterfactual's curves"
    quietly save "`A'/F3_band.dta", replace
}
else {
    capture erase "`A'/F3_boot.dta"
    capture erase "`A'/F3_band.dta"
    di as text "F3.4: no bootstrap (boot = 0)"
}

* ------------------------------------------------------------------------------
* F3.5 THE PAY DISTRIBUTION AND THE ELASTICITY WITH AND WITHOUT THE RISE OF THE MINIMUM
* ------------------------------------------------------------------------------
foreach f in F3_cf_bins F3_cf_years F3_info {
    capture confirm file "`A'/`f'.dta"
    if _rc {
        di as error "`A'/`f'.dta not found: run F3.1 and F3.3 first"
        exit 601
    }
}
* --- The curves of the three distributions ---
tempfile CUR
bm_curves scen "`A'/F3_cf_bins.dta" "`A'/F3_cf_years.dta" `bw' `gstep' common
quietly save "`CUR'"
local fixg   = 0                                    // the y axes of F2's figure, when F2 has run
local fixeps = 0
capture confirm file "$auxdata/$pay/F2_axes.dta"
if !_rc {
    quietly use "$auxdata/$pay/F2_axes.dta", clear
    local fixg   = gtop[1]
    local fixeps = etop[1]
}
quietly use "`CUR'", clear
bm_euroaxis
local xax `"`r(axis)'"'
quietly drop if !inrange(x, r(lo), r(hi))
keep scen x g eps
quietly reshape wide g eps, i(x) j(scen)
gen double shade = max(eps2, eps3)                  // the band from the dashed line up to y1's, where y1's is above
* the bootstrap's band of the counterfactual (F3.4), when it has run
local hasband = 0
capture confirm file "`A'/F3_band.dta"
if !_rc {
    gen long xi = round(x / `gstep')
    quietly merge 1:1 xi using "`A'/F3_band.dta", keepusing(g_lo g_hi eps_lo eps_hi) keep(master match) nogen
    drop xi
    local hasband = 1
}
sort x
* the two figures: a single panel, fig_ws wide; a line keyed by a line; the real minimum
*   wages of the base year and of y1 dashed in their year's colour and named on their
*   lines, at the top, in a strip of 6% of the axis's height left above its last label
bm_ycol `y0' $y0 $y1                                // the two years in their colours of the years' ramp, as in F2's figures
local cy0 "`r(rgb)'"
bm_ycol `y1' $y0 $y1
local cy1 "`r(rgb)'"
local mwl  `"xline(`m0', lcolor("`cy0'") lpattern(dash) lwidth(0.6pt)) xline(`m1', lcolor("`cy1'") lpattern(dash) lwidth(0.6pt))"'
* the legends: strips under the plot (bm_strip), each row centred under it; the plot is a
*   graph of its own of the same height in the two figures, so their plots are the same
local Ph = 2.5                                       // the height of the plot's graph and of a row of the legend, inches
local Lh = 0.2
local Ls = 0.2                                       // the legend's shift to the right: the plot's centre is right of the figure's
local k_y0 `"line lcolor("`cy0'") lwidth(1.1pt)"'       // the legends' keys
local k_y1 `"line lcolor("`cy1'") lwidth(1.1pt)"'
local k_cf `"line lcolor("`cy1'") lpattern(dash) lwidth(1.1pt)"'
local k_bd `"area fcolor("`cy1'%22") lwidth(none)"'
local k_ef `"area fcolor("$c_min%30") lwidth(none)"'

* Figure: the pay distribution with and without the rise of the minimum wage. Caption
*   notes: kernel density of the log real total hourly wage (Epanechnikov, bandwidth
*   0.05), axis labelled in 2015 euros; solid lines: the observed distributions of 2013
*   and 2024; dashed blue line: 2024 with the real minimum wage held at its level of
*   2013 (the counterfactual): every percentile of each market's pay of 2024 below the
*   75th moved by the estimated effect of the fall of its effective minimum, the markets
*   added up; vertical dashed lines: the real minimum wage of 2013 (orange) and of 2024
*   (blue); light blue band: the 95% interval of the counterfactual (bootstrap over the
*   markets, 1,000 draws).
quietly summarize g2, meanonly
local gmax = r(max)
foreach s in 1 3 {
    quietly summarize g`s', meanonly
    local gmax = max(`gmax', r(max))
}
bm_top `=max(`gmax', `fixg')'
local gtop = r(top)
bm_lab `r(labels)', format(`r(fmt)')
local yl `"`r(labels)'"'
local mwt `"text(`=1.045 * `gtop'' `=`m0' + 0.015' "Minimum" "wage `y0'", placement(se) justification(left) size(8pt) color("$c_dark")) text(`=1.045 * `gtop'' `=`m1' + 0.015' "Minimum" "wage `y1'", placement(se) justification(left) size(8pt) color("$c_dark"))"'
local bnd ""
local bleg ""
local o = 0
if `hasband' {
    local bnd `"(rarea g_lo g_hi x, fcolor("`cy1'%22") lwidth(none))"'
    local bleg `"1 "`ci'% interval""'
    local o = 1
}
twoway `bnd' (line g1 x, lcolor("`cy0'") lwidth(1.1pt))                                        ///
       (line g3 x, lcolor("`cy1'") lpattern(dash) lwidth(1.1pt))                                ///
       (line g2 x, lcolor("`cy1'") lwidth(1.1pt)),                                            ///
    `mwl' `mwt' `xax' yscale(range(0 `=1.06 * `gtop'')) ylabel(`yl') xtitle("`xlab'") ytitle("g(w)") ///
    legend(off) name(f3p0, replace) nodraw
graph combine f3p0, iscale(1) name(f3p, replace) nodraw fysize(`=100 * `Ph' / (`Ph' + `Lh')')
local H = `Ph' + `Lh'                               // one row: the two years, the counterfactual and its interval
if `hasband' bm_strip, keys(`k_y0' | `k_y1' | `k_cf' | `k_bd') order(1 "`y0'" 2 "`y1'" 3 "`cf_name'" 4 "`ci'% interval") xsize($fig_ws) ysize(`H') height(`Lh') shift(`Ls')
else         bm_strip, keys(`k_y0' | `k_y1' | `k_cf') order(1 "`y0'" 2 "`y1'" 3 "`cf_name'") xsize($fig_ws) ysize(`H') height(`Lh') shift(`Ls')
graph combine f3p bm_strip, cols(1) iscale(1) imargin(zero) graphregion(margin(zero)) xsize($fig_ws) ysize(`H')
bm_export using "`GR'/F3_density.pdf"
graph drop f3p0 f3p bm_strip

* Figure: the elasticity with and without the rise of the minimum wage. Caption notes:
*   eps = 2 kappa g / (1 + kappa G), g and G the density (Epanechnikov kernel, bandwidth
*   0.05) and the distribution of the log real total hourly wage, axis labelled in 2015
*   euros; solid lines: the observed distributions of 2013 and 2024, each with the kappa
*   of its year; dashed blue line: the counterfactual distribution, with the kappa of
*   2024; shaded red: where the curve of 2024 lies above the counterfactual; light blue band: the
*   95% interval of the counterfactual (bootstrap over the markets); vertical dashed
*   lines: the real minimum wage of 2013 (orange) and of 2024 (blue).
quietly summarize eps2, meanonly
local emax = r(max)
foreach s in 1 3 {
    quietly summarize eps`s', meanonly
    local emax = max(`emax', r(max))
}
bm_top `=max(`emax', `fixeps')'
local etop = r(top)
bm_lab `r(labels)', format(`r(fmt)')
local yl `"`r(labels)'"'
local mwt `"text(`=1.045 * `etop'' `=`m0' + 0.015' "Minimum" "wage `y0'", placement(se) justification(left) size(8pt) color("$c_dark")) text(`=1.045 * `etop'' `=`m1' + 0.015' "Minimum" "wage `y1'", placement(se) justification(left) size(8pt) color("$c_dark"))"'
local bnd ""
local bleg ""
local o = 0
if `hasband' {
    local bnd `"(rarea eps_lo eps_hi x, fcolor("`cy1'%22") lwidth(none))"'
    local bleg `"2 "`ci'% interval""'
    local o = 1
}
twoway (rarea eps3 shade x, fcolor("$c_min%30") lwidth(none)) `bnd'                             ///
       (line eps1 x, lcolor("`cy0'") lwidth(1.1pt))                                            ///
       (line eps3 x, lcolor("`cy1'") lpattern(dash) lwidth(1.1pt))                              ///
       (line eps2 x, lcolor("`cy1'") lwidth(1.1pt)),                                          ///
    `mwl' `mwt' `xax' yscale(range(0 `=1.06 * `etop'')) xtitle("`xlab'") ylabel(`yl')           ///
    ytitle("ε(w)") legend(off) name(f3p0, replace) nodraw
graph combine f3p0, iscale(1) name(f3p, replace) nodraw fysize(`=100 * `Ph' / (`Ph' + 2 * `Lh')')
local H = `Ph' + 2 * `Lh'                           // two rows: the lines, then the shaded areas
if `hasband' bm_strip, keys(`k_y0' | `k_y1' | `k_cf' | `k_bd' | `k_ef') order(1 "`y0'" 2 "`y1'" 3 "`cf_name'" 4 "`ci'% interval" 5 "Effect of the minimum wage") cols(3) xsize($fig_ws) ysize(`H') height(`=2 * `Lh'') shift(`Ls')
else         bm_strip, keys(`k_y0' | `k_y1' | `k_cf' | `k_ef') order(1 "`y0'" 2 "`y1'" 3 "`cf_name'" 4 "Effect of the minimum wage") cols(3) xsize($fig_ws) ysize(`H') height(`=2 * `Lh'') shift(`Ls')
graph combine f3p bm_strip, cols(1) iscale(1) imargin(zero) graphregion(margin(zero)) xsize($fig_ws) ysize(`H')
bm_export using "`GR'/F3_eps.pdf"
graph drop f3p0 f3p bm_strip

* --- The elasticity faced by the average worker's employer, and the minimum's share of its
*     growth, with the bootstrap's intervals (F3_average.csv: the table of the results and
*     the decomposition of its footnote) ---
f3_average, bins("`A'/F3_cf_bins.dta") years("`A'/F3_cf_years.dta") m1(`m1')
capture confirm file "`A'/F3_boot.dta"
if !_rc {
    preserve
        quietly use if draw > 0 using "`A'/F3_boot.dta", clear
        local lq = (100 - `ci') / 2
        quietly count if band == 9
        local nd = r(N)
        foreach v in eps_cf share_log {
            local vn = cond("`v'" == "eps_cf", "eps_cf", "share")
            bysort band: egen double `vn'_lo = pctile(`v'), p(`lq')
            bysort band: egen double `vn'_hi = pctile(`v'), p(`=100 - `lq'')
        }
        quietly by band: keep if _n == 1
        keep band eps_cf_lo eps_cf_hi share_lo share_hi
        gen int draws = `nd'
        tempfile CI
        quietly save "`CI'"
    restore
    quietly merge 1:1 band using "`CI'", nogen
    label var eps_cf_lo "The counterfactual's average elasticity: lower end of the `ci'% interval (bootstrap)"
    label var eps_cf_hi "... upper end"
    label var share_lo  "The minimum's share in logs: lower end of the `ci'% interval (bootstrap)"
    label var share_hi  "... upper end"
    label var draws     "Bootstrap draws"
    format eps_cf_lo eps_cf_hi share_lo share_hi %9.3f
    order band workers eps_base eps_cf eps_cf_lo eps_cf_hi eps_last share_log share_lo share_hi
    gen byte ord = cond(band == 9, 0, band)
    sort ord
    drop ord
    list band eps_cf eps_cf_lo eps_cf_hi share_log share_lo share_hi, noobs sep(0) abbreviate(14)
}
list band workers eps_base eps_cf eps_last share_log, noobs sep(0) abbreviate(14)
list band share_points points points_k0 share_points_k0 share_log_k0, noobs sep(0) abbreviate(16)
quietly summarize eps_base if band == 9, meanonly
local a_b = r(mean)
quietly summarize eps_cf if band == 9, meanonly
local a_c = r(mean)
quietly summarize eps_last if band == 9, meanonly
local a_l = r(mean)
export delimited using "`T'/F3_average.csv", datafmt replace

* --- The other numbers quoted in the text (F3_numbers.csv) ---
tempname hn
tempfile NUM
postfile `hn' str110 item double value using "`NUM'", replace
* the run
quietly use "`A'/F3_info.dta", clear
post `hn' ("Reference percentile") (ref[1])
post `hn' ("Markets of the regressions") (markets[1])
post `hn' ("Market-years of the regressions") (market_years[1])
post `hn' ("Their share of the worker-years of all the markets, `yf'-`y1' (%)") (cover[1])
post `hn' ("Effective minimum (log minimum less log reference percentile): worker-weighted mean") (kbar[1])
post `hn' ("... mean") (e_mean[1])
post `hn' ("... standard deviation") (e_sd[1])
post `hn' ("... standard deviation net of the regressions' effects") (e_within[1])
post `hn' ("... 10th percentile") (e_p10[1])
post `hn' ("... 90th percentile") (e_p90[1])
post `hn' ("... mean in `y0'") (e_base[1])
post `hn' ("... mean in `y1'") (e_last[1])
post `hn' ("Real hourly minimum wage, `y0' (euros of `pbase')") (exp(`m0') / `hft')
post `hn' ("Real hourly minimum wage, `y1' (euros of `pbase')") (exp(`m1') / `hft')
post `hn' ("Real rise of the minimum wage, `y0'-`y1' (log points)") (`dl')
* the effect at the 10th, 25th and 50th percentiles
quietly use "`A'/F3_coefficients.dta", clear
foreach p in 10 25 50 {
    quietly summarize me if i == `p' * `G' / 100, meanonly
    post `hn' ("Average marginal effect of the minimum wage at the `p'th percentile") (r(mean))
}
* the workers paid below y1's real minimum, and in the bands above it, in each distribution
quietly use "`A'/F3_cf_bins.dta", clear
gen double r = x - `m1'
gen byte bd = cond(r < $floor_lo, 0, cond(r < ln(1.25), 1, cond(r < ln(1.5), 2, cond(r < ln(2), 3, 4))))
gen byte b0 = x - `m0' < $floor_lo
preserve
    collapse (sum) n, by(scen b0)
    bysort scen: egen double N = total(n)
    gen double sh = 100 * n / N
    quietly summarize sh if scen == 3 & b0 == 1, meanonly
    local below0 = cond(r(N) > 0, r(mean), 0)
restore
collapse (sum) n, by(scen bd)
bysort scen: egen double N = total(n)
gen double sh = 100 * n / N
local nm1 "`y0'"
local nm2 "`y1'"
local nm3 "`y1' with the real minimum of `y0'"
forvalues s = 1/3 {
    quietly summarize sh if scen == `s' & bd == 0, meanonly
    post `hn' ("Workers paid below the `y1' real minimum (%): `nm`s''") (cond(r(N) > 0, r(mean), 0))
}
post `hn' ("Workers paid below the `y0' real minimum (%): `nm3'") (`below0')
forvalues s = 1/3 {
    quietly summarize sh if scen == `s' & bd == 2, meanonly
    post `hn' ("Workers paid 1.25 to 1.5 times the `y1' real minimum (%): `nm`s''") (r(mean))
    quietly summarize sh if scen == `s' & bd == 4, meanonly
    post `hn' ("Workers paid above twice the `y1' real minimum (%): `nm`s''") (r(mean))
}
* kappa
quietly use "`A'/F3_cf_years.dta", clear
quietly summarize kappa if scen == 1, meanonly
post `hn' ("kappa of the markets' workers, `y0'") (r(mean))
quietly summarize kappa if scen == 2, meanonly
post `hn' ("kappa of the markets' workers, `y1'") (r(mean))
* the peaks of the density and of the elasticity; the elasticity where it peaks in y1
quietly use "`CUR'", clear
sort scen x
by scen: egen double epk = max(eps)
by scen: egen double xpk = min(cond(eps == epk, x, .))   // the wage where each curve's elasticity peaks
quietly summarize xpk if scen == 2, meanonly
local xpk = r(mean)
forvalues s = 1/3 {
    quietly summarize g if scen == `s', meanonly
    post `hn' ("Peak of the density: `nm`s''") (r(max))
    quietly summarize epk if scen == `s', meanonly
    post `hn' ("Peak of the elasticity: `nm`s''") (r(mean))
    quietly summarize xpk if scen == `s', meanonly
    post `hn' ("Real hourly wage at that peak (euros of `pbase'): `nm`s''") (exp(r(mean)) / `hft')
    quietly summarize eps if scen == `s' & abs(x - `xpk') < 1e-6, meanonly
    post `hn' ("Elasticity at the wage where it peaks in `y1': `nm`s''") (r(mean))
}
post `hn' ("The wage where the elasticity peaks in `y1', as a multiple of the `y1' minimum") (exp(`xpk' - `m1'))
* the rise of the average elasticity in two steps, and monopsony power, 1 / eps
post `hn' ("Average elasticity: rise without the rise of the minimum, `y0'-`y1' (%)") (100 * (`a_c' / `a_b' - 1))
post `hn' ("Average elasticity: rise the minimum adds (%)") (100 * (`a_l' / `a_c' - 1))
post `hn' ("Fall of 1 / elasticity of the average worker's employer, `y0'-`y1' (%)") (100 * (1 - `a_b' / `a_l'))
post `hn' ("1 / elasticity with the real minimum of `y0' over the actual one, `y1'") (`a_l' / `a_c')
postclose `hn'
quietly use "`NUM'", clear
format value %9.3f
list, noobs sep(0)
export delimited using "`T'/F3_numbers.csv", datafmt replace

log close
