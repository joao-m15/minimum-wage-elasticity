* ==============================================================================
* F5. EMPLOYMENT: WHERE THE JOBS BELOW EACH NEW MINIMUM GO, AND THE MARKET'S ELASTICITY
* ==============================================================================
* Stage:    5. The employment effects of the rises of the minimum (Cengiz, Dube, Lindner
*           and Zipperer 2019), on the labour markets of the design (F3)
* Purpose:  each year, the change of the number of jobs in each band of pay around the
*           new minimum, on the share of the market's workers the rise reaches (the
*           dose); the jobs that leave the pay below the new minimum and those that appear
*           at and above it, and the change of all jobs; and how the change of all jobs
*           varies with the market's elasticity (the thesis's formula, with the market's
*           own kappa) in the year before the rise.
* Inputs:   auxiliary datasets/<pay>/F1_minimum_wage.dta, F1_sample.dta;
*           auxiliary datasets/<pay>/<market>/F1_bins.dta (F1)
* Outputs:  in the folder of the pay measure and of the markets (<pay>/<market>),
*           auxiliary datasets: F5_panel.dta, F5_kappa.dta, F5_eps.dta, F5_curve.dta;
*           tables: F5_bins.csv, F5_gradient.csv;
*           graphs: F5_employment.pdf;
*           logs/<pay>/F5_employment.log
* Used by:  the thesis (the results on employment)
* ------------------------------------------------------------------------------
* DETAILS
* ------------------------------------------------------------------------------
* The markets: SETTINGS market (regions within sectors), those with at least nmin
*   worker-years in every year from y0 to y1 (F3's).
* The bands of pay, relative to the new minimum of year t, in NOMINAL terms (the minimum
*   binds on what a worker is paid in euros: a worker on the old minimum without a raise
*   is below the new one, whatever prices did): the workers of t against t's minimum;
*   those of t-1 against the same minimum, their pay over t-1's minimum less the rise.
*   Bands (multiples of the new minimum): below 0.90, 0.90 to the minimum (floor_lo:
*   0.9945 times it), then bins of 0.10 from the minimum (1.0-1.1, ..., 1.7-1.8), and
*   above 1.8. The pay measure is SETTINGS pay.
* The regression, for each band k (Cengiz et al.'s, with one national minimum):
*     100 x (N_mkt - N_mk,t-1) / N_m,t-1 = b_k Dose_mt + a_m + l_t + u_mkt,
*   Dose_mt = 100 x the share of the market's workers of t-1 paid at least the old
*   minimum and below the new one (0 in the years without a rise). Market-years weighted
*   by the market's mean employment, standard errors clustered by market. The effects
*   are quoted per 100 affected workers (the workers of t-1 between the old and the new
*   minimum): the outcome is in % of the market's workers of t-1 and, in the
*   regressions, the dose is a share of them, so b_k is the change of the jobs of the
*   band for every 100 affected workers. Summed over
*   the bands, the outcome is the market's employment growth (the total); the running
*   sum adds the bands from the bottom. The placebo: next year's dose beside this year's.
* The elasticity: for each market and year, kappa from its own flows (the chain's rule,
*   bm_years: moves up the pay ladder over exits; ages up to kagemax) and its own pay
*   distribution, eps(w) = 2 kappa g(w) / (1 + kappa G(w)), averaged over its workers.
*   The rise of t meets the elasticity of t-1, the year before it.
* The gradient: the total on the dose, the dose x the elasticity of t-1 and the
*   elasticity: the effect of a rise with dose D in a market whose elasticity was e is
*   (b + c e) D. Reported: c (the change of the jobs per 100 affected workers per unit of
*   elasticity) and b + c e, the jobs per 100 affected workers, at the 10th, 50th and 90th
*   percentiles of the elasticity. Checks: the placebo (next year's dose and
*   its product with the elasticity of the year before that rise); the dose x the
*   market's share at the minimum in y0 to ybase held (the bite); without the rise of
*   nopan (header); a wild-cluster bootstrap p of c (Rademacher weights by market, the
*   null imposed, wboot draws).
*
*   F5.1 the panel: the bands, the changes, the dose
*        -> F5_panel.dta
*   F5.2 the elasticity of each market and year with its own kappa
*        -> F5_kappa.dta, F5_eps.dta
*   F5.3 the regressions
*        -> tables/F5_bins.csv, F5_gradient.csv; F5_curve.dta
*   F5.4 the figure
*        -> graphs/F5_employment.pdf
*   Each part reads only saved files, so it runs on its own after the header once the
*   parts before it have run.
*
* --- Caveats ---
* - One national minimum: the effects come from comparing markets the rise reaches more
*   with markets it reaches less; what all markets share in a year is in the year effects.
* - Across markets the elasticity is high where pay bunches at the minimum, so the
*   gradient overlaps with the size of the bite (the check holding the bite).

clear all
set more off
version 17.0

* --- Folders, data and settings: set in the SETTINGS block of 00_Master.do ---
if "$dofiles" == "" | "$logs" == "" | "$auxdata" == "" | "$tables" == "" | "$graphs" == "" | "$y0" == "" | "$ybase" == "" | "$y1" == "" | "$nmin" == "" | "$market" == "" | "$kagemax" == "" {
    di as error "Folders or settings not set: run the SETTINGS block at the top of 00_Master.do first"
    exit 198
}
local M   $market                                // the definition of the labour markets (the design's)
foreach d in logs auxdata tables graphs {
    capture mkdir "${`d'}/$pay"
    if "`d'" != "logs" capture mkdir "${`d'}/$pay/`M'"
}
capture log close
log using "$logs/$pay/F5_employment.log", replace text

local mw_file "$auxdata/$pay/F1_minimum_wage.dta"   // input (F1): the minimum by year
local smp     "$auxdata/$pay/F1_sample.dta"          // input (F1): the worker-years (the flows behind kappa)
local A       "$auxdata/$pay/`M'"                    // the markets' files (F1)
local AE      "`A'"                                  // this file's
local TE      "$tables/$pay/`M'"
local GE      "$graphs/$pay/`M'"
local y0      $y0                                    // the first year of the data (the first change is y0 -> y0 + 1)
local yb      $ybase                                 // the bite (exposure check): the share at the minimum over y0 to yb
local y1      $y1
local nmin    $nmin
local bw      $bw
local gstep   $gstep
local nopan   2020                                   // the check without this year's rise (the pandemic)
local wboot   999                                    // the wild-cluster bootstrap's draws
local seed    20261202
local ci      95
run "$dofiles/F_programs.do"

foreach f in "`mw_file'" "`smp'" "`A'/F1_bins.dta" {
    capture confirm file "`f'"
    if _rc {
        di as error "`f' not found: run F1_sample.do first"
        exit 601
    }
}
* the clean worker-years must carry this definition's market code (a file of an F1 run
*   before the definition was added would not; Stata would then read another variable by
*   abbreviation)
quietly describe using "`smp'", varlist
local smpvars "`r(varlist)'"
if !`: list posof "m_`M'" in smpvars' {
    di as error "`smp' has no variable m_`M': run F1_sample.do again"
    exit 111
}
* the bands of pay relative to the new minimum (log points)
capture program drop f5_band
program define f5_band
    args z b
    gen byte `b' = cond(`z' < ln(0.90), 1, cond(`z' < $floor_lo, 2, 3))
    forvalues j = 1/8 {
        quietly replace `b' = 3 + `j' if `z' >= ln(1 + `j' / 10)
    }
end
local bl_1 "<0.9"
local bl_2 "0.9-1.0"
local bl_3 "1.0-1.1"
local bl_4 "1.1-1.2"
local bl_5 "1.2-1.3"
local bl_6 "1.3-1.4"
local bl_7 "1.4-1.5"
local bl_8 "1.5-1.6"
local bl_9 "1.6-1.7"
local bl_10 "1.7-1.8"
local bl_11 ">1.8"
local nb 11

* ------------------------------------------------------------------------------
* F5.1 THE PANEL
* ------------------------------------------------------------------------------
tempfile MK NX B NOW FAF EE
* --- the markets: at least nmin worker-years in every year ---
quietly use mkt year n if inrange(year, `y0', `y1') using "`A'/F1_bins.dta", clear
collapse (sum) N = n, by(mkt year)
bysort mkt: egen double mn = min(N)
bysort mkt: gen ny = _N
quietly keep if mn >= `nmin' & ny == `y1' - `y0' + 1
keep mkt
quietly duplicates drop
quietly save "`MK'"
local nmk = _N
di as text "Markets: `nmk'"
* --- the rise of each next year (nominal, log points) ---
quietly use year lmw dlmw using "`mw_file'", clear
sort year
gen double dl_next = lmw[_n+1] - lmw
keep year dl_next
quietly save "`NX'"
quietly use mkt year x n if inrange(year, `y0', `y1') using "`A'/F1_bins.dta", clear
quietly merge m:1 mkt using "`MK'", keep(match) nogen
quietly save "`B'"
* the bite: the share at the minimum's band, mean over y0 to yb
preserve
    gen double atm = n * (x >= $floor_lo & x < $floor_hi)
    quietly keep if inrange(year, `y0', `yb')
    collapse (sum) atm n, by(mkt year)
    gen double sh = 100 * atm / n
    collapse (mean) E = sh, by(mkt)
    quietly save "`EE'"
restore
* the workers of t, against t's minimum
f5_band x b
collapse (sum) n1 = n, by(mkt year b)
quietly save "`NOW'"
* the workers of t-1, against t's minimum; the dose
quietly use "`B'", clear
quietly merge m:1 year using "`NX'", keep(match) nogen
gen double z = x - dl_next
f5_band z b
gen double fa = n * (x >= $floor_lo & z < $floor_lo)
preserve
    collapse (sum) fa n, by(mkt year)
    gen double dose = 100 * fa / n
    quietly replace year = year + 1
    keep mkt year dose
    quietly save "`FAF'"
restore
collapse (sum) n0 = n, by(mkt year b)
quietly replace year = year + 1
quietly merge 1:1 mkt year b using "`NOW'", nogen
quietly keep if inrange(year, `y0' + 1, `y1')
fillin mkt year b
quietly replace n0 = 0 if missing(n0)
quietly replace n1 = 0 if missing(n1)
drop _fillin
bysort mkt year: egen double N0 = total(n0)
gen double dn = 100 * (n1 - n0) / N0
keep mkt year b dn N0
quietly reshape wide dn, i(mkt year N0) j(b)
gen double dntot = 0
forvalues k = 1/`nb' {
    quietly replace dntot = dntot + dn`k'
    label var dn`k' "Change of the jobs paid `bl_`k'' x the new minimum, % of the market's workers of t-1"
}
label var dntot "Change of all jobs (the market's employment growth), %"
quietly merge 1:1 mkt year using "`FAF'", keep(match) nogen
quietly merge m:1 mkt using "`EE'", keep(match) nogen
quietly merge m:1 year using "`mw_file'", keepusing(dlmw) keep(match) nogen
sort mkt year
by mkt: gen double lead = dose[_n+1] if year[_n+1] == year + 1
bysort mkt: egen double w = mean(N0)
label var dose "Dose: % of the market's workers of t-1 between the old and the new minimum"
label var lead "Next year's dose (the placebo)"
label var E    "The market's share at the minimum, `y0'-`yb' (%)"
label var w    "Weight: the market's mean employment"
label var N0   "The market's workers of t-1"
label data "F5: the change of the jobs in each band of pay around the new minimum, market and year"
quietly save "`AE'/F5_panel.dta", replace

* ------------------------------------------------------------------------------
* F5.2 THE ELASTICITY OF EACH MARKET AND YEAR, WITH ITS OWN KAPPA
* ------------------------------------------------------------------------------
capture confirm file "`AE'/F5_panel.dta"
if _rc {
    di as error "`AE'/F5_panel.dta not found: run F5.1 first"
    exit 601
}
tempfile MK2 BN
quietly use mkt using "`AE'/F5_panel.dta", clear
quietly duplicates drop
quietly save "`MK2'"
* kappa of each market and year (the flows of t-1 -> t), the chain's rule
quietly use year m_`M' out ee ee_kn ee_up en atfloor if inrange(year, `y0' - 1, `y1' - 1) & !missing(m_`M') using "`smp'", clear
rename m_`M' mkt
quietly merge m:1 mkt using "`MK2'", keep(match) nogen
bm_years mkt, up(ee_up)
quietly keep if inrange(year, `y0', `y1' - 1)
keep mkt year kappa
label data "F5: kappa of each market and year (its own flows)"
quietly save "`AE'/F5_kappa.dta", replace
quietly summarize kappa, detail
di as text "kappa of the market-years: median " %5.3f r(p50) ", 10th-90th percentile " %5.3f r(p10) "-" %5.3f r(p90)
* the elasticity curve of each market and year with its own kappa, its mean over the workers
quietly use mkt year x n if inrange(year, `y0', `y1' - 1) using "`A'/F1_bins.dta", clear
quietly merge m:1 mkt using "`MK2'", keep(match) nogen
quietly save "`BN'"
bm_curves mkt "`BN'" "`AE'/F5_kappa.dta" `bw' `gstep'
gen double eg = eps * g
collapse (sum) eg g, by(mkt year)
gen double eps_m = eg / g
keep mkt year eps_m
label var eps_m "The market's elasticity (own kappa), mean over its workers"
label data "F5: the elasticity of each market and year (2 kappa g / (1 + kappa G), its own kappa)"
quietly save "`AE'/F5_eps.dta", replace

* ------------------------------------------------------------------------------
* F5.3 THE REGRESSIONS
* ------------------------------------------------------------------------------
foreach f in F5_panel F5_eps {
    capture confirm file "`AE'/`f'.dta"
    if _rc {
        di as error "`AE'/`f'.dta not found: run F5.1 and F5.2 first"
        exit 601
    }
}
quietly use "`AE'/F5_panel.dta", clear
preserve
    quietly use "`AE'/F5_eps.dta", clear
    quietly replace year = year + 1                  // the elasticity of the year before the rise
    tempfile EP
    quietly save "`EP'"
restore
quietly merge 1:1 mkt year using "`EP'", keep(master match) nogen
rename eps_m e
sort mkt year
by mkt: gen double e_lead = e[_n+1] if year[_n+1] == year + 1   // the elasticity of the year before next year's rise
quietly summarize dose [aw = w] if dlmw > 0
di as text "The average rise: " %4.2f r(mean) "% of the market's workers between the old and the new minimum (the affected workers)"
* the estimates are quoted per 100 affected workers: the outcomes are in % of the market's
*   workers of t-1, the dose (and next year's) from here on as a share of them
foreach v in dose lead {
    quietly replace `v' = `v' / 100
}
local zc = invnormal(1 - (1 - `ci' / 100) / 2)
* --- the bands: effect, running sum, placebo ---
gen double c0 = 0
forvalues k = 1/`nb' {
    gen double c`k' = c`=`k'-1' + dn`k'
}
tempname h
tempfile R
postfile `h' byte k str10 band double(b se cb cse pb pse pcb pcse) using "`R'"
forvalues k = 1/`nb' {
    quietly reghdfe dn`k' dose [aw = w], absorb(mkt year) vce(cluster mkt)
    local b = _b[dose]
    local s = _se[dose]
    quietly reghdfe c`k' dose [aw = w], absorb(mkt year) vce(cluster mkt)
    local cb = _b[dose]
    local cs = _se[dose]
    quietly reghdfe dn`k' dose lead [aw = w], absorb(mkt year) vce(cluster mkt)
    local pb = _b[lead]
    local ps = _se[lead]
    quietly reghdfe c`k' dose lead [aw = w], absorb(mkt year) vce(cluster mkt)
    post `h' (`k') ("`bl_`k''") (`b') (`s') (`cb') (`cs') (`pb') (`ps') (_b[lead]) (_se[lead])
}
postclose `h'
preserve
    quietly use "`R'", clear
    label var band "Pay, multiples of the new minimum"
    label var b    "Change of the jobs in the band per 100 affected workers (between the old and the new minimum)"
    label var se   "Its standard error"
    label var cb   "Running sum up to the band (the last: all jobs)"
    label var cse  "Its standard error"
    label var pb   "Placebo (next year's rise): the band"
    label var pse  "Its standard error"
    label var pcb  "Placebo: running sum"
    label var pcse "Its standard error"
    format b se cb cse pb pse pcb pcse %9.3f
    list band b se cb cse pb pcb, noobs
    export delimited using "`TE'/F5_bins.csv", datafmt replace
    quietly save "`R'", replace
restore
* --- the gradient in the elasticity ---
gen double de = dose * e
gen double le = lead * e_lead
gen double dE = dose * E
_pctile e [aw = w] if dlmw > 0, percentiles(1 10 50 90 99)
local e01 = r(r1)
local e10 = r(r2)
local e50 = r(r3)
local e90 = r(r4)
local e99 = r(r5)
tempname g
tempfile GR
postfile `g' str60 check double(slope se p at10 at50 at90 N) using "`GR'"
capture program drop f5_grad
program define f5_grad
    args h lab e10 e50 e90
    local s = _b[de]
    local se = _se[de]
    local p = 2 * ttail(e(df_r), abs(_b[de] / _se[de]))
    foreach q in 10 50 90 {
        quietly lincom dose + `e`q'' * de
        local a`q' = r(estimate)
    }
    post `h' ("`lab'") (`s') (`se') (`p') (`a10') (`a50') (`a90') (e(N))
    di as text %-40s "`lab'" " slope " %6.3f `s' " (" %5.3f `se' "), p " %5.3f `p' " | jobs per 100 affected workers at eps p10, p50, p90: " %5.2f `a10' ", " %5.2f `a50' ", " %5.2f `a90'
end
quietly reghdfe dntot dose de e [aw = w], absorb(mkt year) vce(cluster mkt)
f5_grad `g' "Main" `e10' `e50' `e90'
* the curve of the figure: the jobs per 100 affected workers along the elasticity, 1st to 99th percentile
preserve
    clear
    quietly set obs 41
    gen double x = `e01' + (`e99' - `e01') * (_n - 1) / 40
    gen double b = .
    gen double se = .
    forvalues i = 1/41 {
        local xx = x[`i']
        quietly lincom dose + `xx' * de
        quietly replace b = r(estimate) in `i'
        quietly replace se = r(se) in `i'
    }
    label var x  "The market's elasticity, year before the rise"
    label var b  "Change of all jobs per 100 affected workers"
    label var se "Its standard error"
    label data "F5: the change of all jobs per 100 affected workers along the market's elasticity (linear)"
    quietly save "`AE'/F5_curve.dta", replace
restore
quietly reghdfe dntot dose de e lead le e_lead [aw = w], absorb(mkt year) vce(cluster mkt)
local lp = 2 * ttail(e(df_r), abs(_b[le] / _se[le]))
post `g' ("Placebo: next year's rise x its elasticity") (_b[le]) (_se[le]) (`lp') (.) (.) (.) (e(N))
di as text %-40s "Placebo: next year's rise x its eps" " slope " %6.3f _b[le] " (" %5.3f _se[le] "), p " %5.3f `lp'
quietly reghdfe dntot dose de e dE [aw = w], absorb(mkt year) vce(cluster mkt)
f5_grad `g' "Holding the bite (dose x share at the minimum)" `e10' `e50' `e90'
quietly reghdfe dntot dose de e [aw = w] if year != `nopan', absorb(mkt year) vce(cluster mkt)
f5_grad `g' "Without the rise of `nopan'" `e10' `e50' `e90'
* --- the wild-cluster bootstrap of the slope (the main regression) ---
foreach v in dntot dose de e {
    quietly reghdfe `v' [aw = w], absorb(mkt year) resid(r_`v')
}
quietly regress r_dntot r_dose r_de r_e [aw = w], noconstant vce(cluster mkt)
local t0 = _b[r_de] / _se[r_de]
quietly regress r_dntot r_dose r_e [aw = w], noconstant
quietly predict double fit0, xb
gen double u0 = r_dntot - fit0
set seed `seed'
local exc = 0
forvalues bb = 1/`wboot' {
    quietly {
        tempvar v ys
        gen double `v' = cond(runiform() < 0.5, -1, 1)
        bysort mkt (year): replace `v' = `v'[1]
        gen double `ys' = fit0 + `v' * u0
        regress `ys' r_dose r_de r_e [aw = w], noconstant vce(cluster mkt)
        if abs(_b[r_de] / _se[r_de]) >= abs(`t0') local ++exc
        drop `v' `ys'
    }
    if mod(`bb', 250) == 0 di as text "  wild bootstrap: draw `bb' of `wboot', " c(current_time)
}
local pw = (`exc' + 1) / (`wboot' + 1)
post `g' ("Main: wild-cluster bootstrap p") (.) (.) (`pw') (.) (.) (.) (.)
di as text "Wild-cluster bootstrap p of the slope: " %5.3f `pw'
postclose `g'
quietly use "`GR'", clear
label var check "Regression"
label var slope "Change of the jobs per 100 affected workers per unit of elasticity"
label var se    "Its standard error"
label var p     "p-value"
label var at10  "Change of all jobs per 100 affected workers at the 10th percentile of the elasticity"
label var at50  "... at the median"
label var at90  "... at the 90th percentile"
label var N     "Market-years"
format slope se p at10 at50 at90 %9.3f
export delimited using "`TE'/F5_gradient.csv", datafmt replace

* ------------------------------------------------------------------------------
* F5.4 THE FIGURE
* ------------------------------------------------------------------------------
* Figure: employment after the rises of the minimum. Caption notes: (a) the change of the
*   number of jobs in each band of the total hourly wage relative to the new minimum
*   (nominal) per 100 affected workers (a worker of the year before paid between the old and
*   the new minimum): the coefficients of the fraction affected;
*   bars: the bands, below 0.9, in bins of 0.10 from 0.9 to 1.8 times the minimum and
*   above 1.8, with 95% intervals; line: their running sum, with its 95% band;
*   last bar: all jobs; dashed red line: the new minimum. (b) the change of all jobs
*   per 100 affected workers, by the market's elasticity in the year before the rise
*   (eps = 2 kappa g / (1 + kappa G) with the market's own kappa, mean over its
*   workers), linear, with its 95% band, from the 1st to the 99th percentile of the
*   elasticity. Markets: regions within sectors; market and year effects; standard
*   errors clustered by market.
foreach f in F5_curve {
    capture confirm file "`AE'/`f'.dta"
    if _rc {
        di as error "`AE'/`f'.dta not found: run F5.3 first"
        exit 601
    }
}
capture confirm file "`TE'/F5_bins.csv"
if _rc {
    di as error "`TE'/F5_bins.csv not found: run F5.3 first"
    exit 601
}
quietly import delimited using "`TE'/F5_bins.csv", clear
quietly expand 2 if k == `nb', gen(tot)
quietly replace k = `nb' + 1 if tot
quietly replace b = cb if tot
quietly replace se = cse if tot
quietly replace cb = . if tot
quietly replace cse = . if tot
gen double lo = b - `zc' * se
gen double hi = b + `zc' * se
gen double clo = cb - `zc' * cse
gen double chi = cb + `zc' * cse
forvalues k = 1/`nb' {
    label define f5_kb `k' "`=subinstr("`bl_`k''", "-", "–", .)'", modify   // en dashes in the ranges
}
label define f5_kb `=`nb' + 1' "Total", modify
label values k f5_kb
quietly summarize lo, meanonly
local ylo = floor(min(r(min), 0) / 50) * 50
quietly summarize hi, meanonly
local yhi = ceil(max(r(max), 0) / 50) * 50
local H  = 3.4                                        // the figure's height, and its legends' (inches): each panel's legend is a strip under it (bm_strip)
local lh = 0.3
local fy = 100 * (1 - `lh' / `H')
* the two plots are set to the same box, and their y titles to the same distance from
*   their axes (0.32 inches), by measuring the figure: Stata keeps too much room for labels
*   with a minus sign or an en dash, taken back with negative margins on the titles (y
*   titles: r; panel (a)'s x title: t); panel (b)'s x title is set lower by the height of
*   panel (a)'s slanted labels (titlegap); panel (a), whose labels need more room on its
*   right, gets the wider cell (fxsize); the figure's side margins are the left margin of
*   panel (a)'s y title and an empty title on panel (b)'s right; the legend is centred
*   under the two plots (shift); panel (b)'s y title is kept 0.55 inches from panel
*   (a)'s plot (its left margin)
bm_lab `ylo'(50)`yhi', format(%4.0f)
twoway (bar b k if k <= `nb', barwidth(0.7) fcolor("$c_light") lcolor("$c_mid") lwidth(0.4pt))            ///
       (bar b k if k > `nb', barwidth(0.7) fcolor("$c_ink%60") lcolor("$c_ink") lwidth(0.4pt))           ///
       (rcap lo hi k, lcolor("$c_ink") lwidth(0.6pt) msize(small))                                         ///
       (rarea clo chi k, fcolor("$c_ink%15") lwidth(none))                                                ///
       (connected cb k, lcolor("$c_ink") mcolor("$c_ink") msymbol(O) msize(small) lwidth(1.1pt)),      ///
    yline(0, lcolor("$c_mid") lwidth(0.4pt)) xline(2.5, lcolor("$c_min") lpattern(dash) lwidth(0.6pt))     ///
    xline(`=`nb' + 0.5', lcolor("$c_mid") lwidth(0.4pt))                                                    ///
    xlabel(1(1)`=`nb' + 1', valuelabel angle(45) labsize(7pt)) ylabel(`r(labels)')         ///
    yscale(range(`ylo' `yhi')) xtitle("Wage relative to the new minimum", margin(t=-3.2)) ytitle("Jobs per 100 affected workers", margin(l=1.5 r=-6.6)) ///
    title("(a) Jobs by wage", size(10pt))                                                                    ///
    legend(off) name(f5a, replace) nodraw fxsize(90.92)
quietly use "`AE'/F5_curve.dta", clear
gen double l = b - `zc' * se
gen double u = b + `zc' * se
quietly summarize l, meanonly
local ylo = floor(min(r(min), 0) / 10) * 10
quietly summarize u, meanonly
local yhi = ceil(max(r(max), 0) / 10) * 10
bm_lab `ylo'(10)`yhi', format(%3.0f)
twoway (rarea l u x, fcolor("$c_ink%15") lwidth(none))                                                    ///
       (line b x, lcolor("$c_ink") lwidth(1.1pt)),                                                         ///
    yline(0, lcolor("$c_mid") lwidth(0.4pt)) xlabel(, format(%3.1f)) ylabel(`r(labels)')  ///
    yscale(range(`ylo' `yhi')) xscale(titlegap(11.7pt)) xtitle("Market's elasticity, year before the rise") ytitle("Total jobs per 100 affected workers", margin(l=6 r=-1.28)) r1title("0", color(none) size(4pt)) ///
    title("(b) Total change by the market's elasticity", size(10pt))                                         ///
    legend(off) name(f5b, replace) nodraw
bm_strip, keys(area fcolor("$c_light") lcolor("$c_mid") lwidth(0.4pt) | area fcolor("$c_ink%60") lcolor("$c_ink") lwidth(0.4pt) | cline lcolor("$c_ink") lwidth(1.1pt) & mcolor("$c_ink") msymbol(O) msize(small) | line lcolor("$c_ink") lwidth(1.1pt) | area fcolor("$c_ink%15") lwidth(none)) ///
    order(1 "Jobs in the bin" 2 "Total" 3 "Running sum" 4 "Linear in the elasticity" 5 "`ci'% interval") xsize($fig_w) ysize(`H') height(`lh') shift(0.22)
graph combine f5a f5b, cols(2) iscale(1) imargin(1 1 0 0) name(f5row, replace) nodraw fysize(`fy')
graph combine f5row bm_strip, cols(1) iscale(1) imargin(zero) graphregion(margin(zero)) xsize($fig_w) ysize(`H')
bm_export using "`GE'/F5_employment.pdf"
graph drop f5a f5b f5row bm_strip

log close
