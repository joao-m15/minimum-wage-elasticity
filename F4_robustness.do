* ==============================================================================
* F4. ROBUSTNESS: THE MAIN DESIGN WITH ONE THING CHANGED AT A TIME
* ==============================================================================
* Stage:    4. Robustness
* Purpose:  tests of the main design (F3), each changing one thing and nothing else:
*           (1) kappa from every job-to-job move, instead of the moves up the pay ladder
*               by rank;
*           (2) the specification of the effective-minimum regressions: year effects only
*               (Lee's); market and year effects without the markets' trends; and the two
*               instrumented regressions that answer the division bias of Autor, Manning
*               and Smith (2016), the split-sample IV and 2SLS, each with and without the
*               markets' trends, instead of OLS;
*           (3) the reference percentile: the others of SETTINGS refs_r (the median, the
*               90th) and refs_n (the 70th and the 80th, next to the main one), instead
*               of ref (the 75th);
*           (4) the labour markets: SETTINGS market_r (skill cells within sectors),
*               instead of regions within sectors.
*           For each test: the effect of the minimum wage by percentile; the minimum's
*           share of the growth of the elasticity faced by the average worker's employer,
*           for all workers and by wage band (the last column of the thesis's table of
*           results); the pay distribution and the elasticity with and without the rise
*           of the minimum (its two figures).
*           And the out-of-sample test of the main design: its regressions estimated on
*           the years up to osplit only predict the changes of the later years.
* Inputs:   auxiliary datasets/<pay>/F1_minimum_wage.dta, F2_axes.dta; for the main
*           definition of the markets, <market>/F1_bins.dta, F1_years.dta,
*           F3_points.dta, F3_last.dta, F3_coefficients.dta, F3_cf_bins.dta,
*           F3_cf_years.dta; for the other definition, <market_r>/F1_bins.dta,
*           F1_years.dta (F1, F2, F3)
* Outputs:  in the folder of the pay measure and of the main markets (<pay>/<market>),
*           tables: F4_shares.csv (the table: a row per wage band, a column per test),
*           F4_averages.csv (the averages behind it), F4_effects.csv (the effects by
*           percentile of every test), F4_first_stage.csv, F4_out_of_sample.csv;
*           graphs: F4_effects_specifications.pdf, F4_effects_references.pdf,
*           F4_grid_trends.pdf, F4_grid_notrends.pdf, F4_grid_choices.pdf, F4_grid_robustness.pdf (the grids: a row per test;
*           left the pay distribution, right the elasticity), F4_eps_kappa.pdf (the
*           elasticity under the other kappa), F4_out_of_sample.pdf;
*           auxiliary datasets: F4_<test>_coefficients.dta, F4_<test>_cf_bins.dta,
*           F4_<test>_cf_years.dta, F4_first_stage.dta;
*           logs/<pay>/F4_robustness.log
* Used by:  the thesis (the robustness section)
* ------------------------------------------------------------------------------
* DETAILS
* ------------------------------------------------------------------------------
*   F4.1 the tests: the steps of the main design (the programs of F_programs.do that F3
*        runs) with the one change
*        -> F4_<test>_coefficients.dta, F4_<test>_cf_bins.dta, F4_<test>_cf_years.dta
*           (test: kappa, year, notrend, split_tr, split_nt, iv_tr, iv_nt, p<ref>,
*           markets); F4_first_stage.dta;
*           tables/F4_first_stage.csv
*   F4.2 the effects by percentile: the specifications with the main reference, with and
*        without the markets' trends; the references side by side
*        -> tables/F4_effects.csv; graphs/F4_effects_specifications.pdf,
*           F4_effects_references.pdf
*   F4.3 the table and the grids, of the tests whose files are on disk
*        -> tables/F4_shares.csv, F4_averages.csv; graphs/F4_grid_trends.pdf,
*           F4_grid_notrends.pdf, F4_grid_choices.pdf, F4_eps_kappa.pdf
*   F4.4 the out-of-sample test
*        -> tables/F4_out_of_sample.csv; graphs/F4_out_of_sample.pdf
*   F4.2 and F4.3 read only the files of F4.1 (and F3's), so each runs on its own after
*   the header; F4.1 and F4.4 read F1's and F3's files.
*
* --- What each test changes ---
* (1) kappa. F1 marks a job-to-job move as up when the worker's rank in the pay
*     distribution of the new job's year is above her rank in that of the old job's year,
*     and takes the other moves as reallocations; here every job-to-job move counts,
*     whatever its direction: kappa from p_ee / p_en (F1's yearly flows; bm_years without
*     up()), the textbook measure, with no rule for which moves are up. The pay
*     distributions are the main design's; only the kappa of the base year and of y1
*     change, so only the elasticity is drawn (a figure of its own, on its own scale:
*     with every move counted kappa is about twice as high).
* (2) The specification (f3_pctreg, with the main reference and markets):
*     year   year effects only, OLS (Lee's): markets whose pay is low are compared with
*            markets whose pay is high, and these may differ in the spread of their pay
*            anyway; the percentiles above the reference, which the minimum should not
*            move, show it.
*     notrend market and year effects, OLS, without the linear trend of each market (run
*            when the main design has the trends, SETTINGS: trends = 1). Without them the
*            slow changes that move a market's pay level and its spread together stay in
*            the regression, and the percentiles above the reference show them: their
*            estimates are negative and significant.
*     The division bias: the reference percentile is on both sides of the regression, so
*     any noise in it moves the outcome and the effective minimum together. Two answers:
*     split  the split sample: the workers of each market-year are split at random in two
*            halves (the worker-years of each pay bin by a binomial draw, seed in the
*            header); each half's percentiles are regressed on its own effective minimum,
*            instrumented by that of the other half and its square; the two halves
*            stacked, each with its own market and year effects. The sampling errors of
*            the two halves are independent.
*     iv     2SLS: the effective minimum and its square instrumented by the market's own
*            effective minimum of the year before and its square. It also takes out any
*            shock to the reference that lasts one year. The first year has no year
*            before it, so these regressions start a year later.
*     Each is run with market and year effects with the markets' trends (split_tr, iv_tr)
*     and without them (split_nt, iv_nt). With the trends the 2SLS instrument is much
*     weaker (the effective minimum of the year before mostly predicts the market's trend)
*     and gives larger effects; the split sample is strong either way.
*     (Autor, Manning and Smith's instruments, the minimum wage itself across states, do
*     not exist with one national minimum: the year effects absorb it.)
* (3) The reference percentile. It should be high enough for the minimum not to reach it
*     and low enough for what is above it not to matter. The counterfactual moves the
*     points below the reference only, so its reach changes with it.
* (4) The markets. The percentiles, the regressions and the counterfactual on the markets
*     of market_r; the three distributions are those of the workers in these markets,
*     with their own kappa.
* The out-of-sample test: the counterfactual takes the relation between the percentiles
*   and the effective minimum as stable over the years. The regression with market and
*   year effects (without the markets' trends: a trend fitted on the first years cannot
*   be carried over the later ones) is estimated on the years up to osplit (header) only,
*   and its coefficients predict
*   how much each market's percentile moved, relative to the reference, from osplit to
*   y1: b1 e + b2 e^2 at y1's effective minimum minus the same at osplit's. The actual
*   changes are regressed on the predicted ones across the markets (weighted by their
*   worker-years of y1, robust standard errors): a slope near one and a high R2 say that
*   the earlier rises predict what the later ones did. The year effects are common to all
*   markets and go into the constant.

clear all
set more off
version 17.0

* --- Folders, data and settings: set in the SETTINGS block of 00_Master.do ---
if "$dofiles" == "" | "$logs" == "" | "$auxdata" == "" | "$tables" == "" | "$graphs" == "" | "$y0" == "" | "$ybase" == "" | "$nmin" == "" | "$market" == "" | "$market_r" == "" | "$ref" == "" | "$refs_r" == "" | "$c_ink" == "" | "$fig_w" == "" {
    di as error "Folders or settings not set: run the SETTINGS block at the top of 00_Master.do first"
    exit 198
}
local M   $market                                // the main definition of the labour markets
local MR  $market_r                              // the other one (test 4)
foreach d in logs auxdata tables graphs {
    capture mkdir "${`d'}/$pay"
    if "`d'" != "logs" capture mkdir "${`d'}/$pay/`M'"
}
capture log close
log using "$logs/$pay/F4_robustness.log", replace text

local mw_file    "$auxdata/$pay/F1_minimum_wage.dta"  // input (F1): the minimum by year
local A          "$auxdata/$pay/`M'"                  // the main market's files (F1, F3) and this file's
local T          "$tables/$pay/`M'"
local GR         "$graphs/$pay/`M'"
local yf         $y0                             // the first year of the data
local y0         $ybase                          // the base year and the last year
local y1         $y1
local pbase      $pbase                          // real pay in euros of this year
local hft        $hft                            // hours a month of a full-timer
local gstep      $gstep                          // g, G and eps are drawn at points this far apart (log points)
local bw         $bw                             // kernel bandwidth of the pay densities, log points
local nmin       $nmin                           // the markets with fewer worker-years in any year are left out of the regressions
local ref        $ref                            // the main reference percentile
local refs_r     "$refs_r"                       // the other ones (test 3)
local refs_n     "$refs_n"                       //   ... and those next to the main one (the table and the grid of the tests only)
local seed       20261201                        // the split sample's random halves
local osplit     2018                            // F4.4: the out-of-sample test estimates on the years up to this one and predicts the change from it to y1
local opanels    "20 40 60 100"                  // F4.4's figure: the points of its panels (20: the 10th percentile, 40 the 20th, 60 the 30th, 100 the median)
local G          200                             // the points of each market-year's pay (F3's)
local fstep      10                              // the figures of the effects: a point every fstep points (10: every 5 percentiles) ...
local flo        20                              //   ... from this point (20: the 10th percentile) ...
local fhi        180                             //   ... to this one (180: the 90th)
local ci         95                              // the intervals of the figures, percent
local refs_x : list refs_r | refs_n              // every other reference percentile, in order
local refs_x : list sort refs_x
local t_refs_r                                   // the tests of refs_r only (the figure of the effects by reference): p50, p90
foreach r of local refs_r {
    local t_refs_r "`t_refs_r' p`r'"
}
local t_refs                                     // the tests of the reference percentiles: p50, p70, p80, p90
foreach r of local refs_x {
    local t_refs "`t_refs' p`r'"
    local n_p`r' "Reference: `r'th percentile"
    local g_p`r' "Reference: P`r'"
}
local trend = cond("$trends" == "1", "trend", "")    // the main design's regressions have a trend for each market (SETTINGS: trends)
local t_spec = cond("`trend'" != "", "year notrend split_tr split_nt iv_tr iv_nt", "year split_nt iv_nt")   // the tests of the specification
local tests      "kappa `t_spec' `t_refs' markets"    // every test, in the order of the table
local grid_trends   "split_tr iv_tr"             // the tests of the grids: the instrumented regressions with the trends ...
local grid_notrends "year notrend split_nt iv_nt" //   ... the specifications without them ...
local grid_choices  "`t_refs_r' markets"         //   ... and the other choices (kappa's test has a figure of its own: only its elasticity changes, and on another scale)
local t_split = cond("`trend'" != "", "split_tr", "split_nt")   // the split-sample IV of the main specification
local grid_robust   "kappa markets `t_refs' `t_split'" //   ... and the grid of the thesis's robustness section, in its order: the other kappa (its elasticity on a scale of its own), the other markets, every reference percentile, the split-sample IV
local n_main     "Main design"                   // their names in the table ...
local n_kappa    "Kappa from all job-to-job moves"
local n_year     "Year effects only (OLS)"
local n_notrend  "Market and year effects, no market trends (OLS)"
local n_split_tr "Split-sample IV, market trends"
local n_split_nt "Split-sample IV, no market trends"
local n_iv_tr    "2SLS (the effective minimum of the year before), market trends"
local n_iv_nt    "2SLS (the effective minimum of the year before), no market trends"
local n_markets  "Markets: `MR'"
local g_kappa    "κ from all job-to-job moves"   // ... and in the grids
local g_year     "Year effects only"
local g_notrend  "No market trends"
local g_split_tr "Split-sample IV, trends"
local g_split_nt "Split-sample IV, no trends"
local g_iv_tr    "2SLS, trends"
local g_iv_nt    "2SLS, no trends"
local g_markets  = cond("`MR'" == "cell_sector", "Skill cell × sector markets", cond("`MR'" == "region_sector_qual", "Region × sector × qualification markets", "Region × sector markets"))
local s_year     1                               // the specification of each test (f3_pctreg) ...
local s_notrend  2
local s_split_tr 3
local s_split_nt 3
local s_iv_tr    4
local s_iv_nt    4
local o_year     ""                              //   ... and whether it has the markets' trends
local o_notrend  ""
local o_split_tr "`trend'"
local o_split_nt ""
local o_iv_tr    "`trend'"
local o_iv_nt    ""
local paylab : copy global paylab_$pay           // the figures' pay axis
local xlab       "`paylab' (`pbase' euros, log scale)"
local cf_name    "`y1' counterfactual"            // the name in the legends of y1's pay with the base year's minimum
run "$dofiles/F_programs.do"
bm_ycol `y0' $y0 $y1                                // the base year and the last year in their colours of the years' ramp, as in F2's and F3's figures
local cy0 "`r(rgb)'"
bm_ycol `y1' $y0 $y1
local cy1 "`r(rgb)'"

foreach f in "`mw_file'" "`A'/F1_bins.dta" "`A'/F1_years.dta" "`A'/F3_points.dta" "`A'/F3_last.dta" "`A'/F3_coefficients.dta" "`A'/F3_cf_bins.dta" "`A'/F3_cf_years.dta" "$auxdata/$pay/`MR'/F1_bins.dta" "$auxdata/$pay/`MR'/F1_years.dta" {
    capture confirm file "`f'"
    if _rc {
        di as error "`f' not found: run F1_sample.do and F3_design.do first"
        exit 601
    }
}
foreach r in `ref' `refs_r' `refs_n' {
    capture confirm integer number `r'
    if _rc | !inrange(0`r', 10, 95) | mod(0`r' * `G', 100) != 0 {
        di as error "ref, refs_r, refs_n (SETTINGS): `r' is not a whole percentile from 10 to 95"
        exit 198
    }
}
if `: list ref in refs_x' {
    di as error "refs_r, refs_n (SETTINGS): `ref' is the main reference percentile"
    exit 198
}

* --- The real minimum of the base year and of y1 (log, monthly, euros of pbase) and its
*     rise, as F3 ---
use year lrmw if inlist(year, `y0', `y1') using "`mw_file'", clear
quietly summarize lrmw if year == `y0', meanonly
local m0 = r(mean)
quietly summarize lrmw if year == `y1', meanonly
local m1 = r(mean)
local dl = `m1' - `m0'
clear

* ------------------------------------------------------------------------------
* F4.1 THE TESTS: THE MAIN DESIGN WITH ONE CHANGE
* ------------------------------------------------------------------------------
tempfile FINE SPLIT CF PTS LAST FS
tempname hf
postfile `hf' str8 test str10 regressor double F using "`FS'", replace
* --- (1) kappa from every job-to-job move: the main design's distributions, the other
*     kappa ---
quietly use year kappa p_ee p_en if inlist(year, `y0', `y1') using "`A'/F1_years.dta", clear
gen double r = p_ee / p_en                               // every job-to-job move counts (bm_years without up())
gen double kappa_all = .
mata: bm_kappa_rows("r", "kappa_all")
drop r
format kappa kappa_all p_ee p_en %6.3f
di as text _n "(1) kappa: from the moves up the pay ladder (kappa) and from every job-to-job move (kappa_all)"
list, noobs sep(0)
quietly summarize kappa_all if year == `y0', meanonly
local k0 = r(mean)
quietly summarize kappa_all if year == `y1', meanonly
local k1 = r(mean)
quietly use "`A'/F3_cf_years.dta", clear
quietly replace kappa = cond(scen == 1, `k0', `k1')
quietly save "`A'/F4_kappa_cf_years.dta", replace
quietly use "`A'/F3_cf_bins.dta", clear
quietly save "`A'/F4_kappa_cf_bins.dta", replace

* --- (2) the other specifications, (3) the other reference percentiles: the main
*     design's markets and points ---
f3_scale, market(`M') out("`FINE'")
f3_split, fine("`FINE'") points("`A'/F3_points.dta") out("`SPLIT'") seed(`seed') g(`G')
foreach t in `t_spec' `t_refs' {
    local sp = 2
    local rf = `ref'
    local op "`trend'"
    if `: list t in t_spec' {
        local sp = `s_`t''
        local op "`o_`t''"
    }
    else local rf = substr("`t'", 2, .)
    di as text _n "{hline 78}" _n "`n_`t''" _n "{hline 78}"
    f3_pctreg, points("`A'/F3_points.dta") ref(`rf') spec(`sp') out("`A'/F4_`t'_coefficients.dta") split("`SPLIT'") g(`G') fstep(`fstep') flo(`flo') fhi(`fhi') `op'
    local km = r(kbar)
    local F1 = r(F1)
    local F2 = r(F2)
    di as text "Mean effective minimum (the average marginal effect's point) " %6.3f `km'
    if inlist(`sp', 3, 4) {
        di as text "First-stage F of the effective minimum and of its square: " %9.1f `F1' " and " %9.1f `F2'
        post `hf' ("`t'") ("e") (`F1')
        post `hf' ("`t'") ("e squared") (`F2')
    }
    f3_pctcf, co("`A'/F4_`t'_coefficients.dta") last("`A'/F3_last.dta") ref(`rf') dl(`dl') out("`CF'") g(`G')
    f3_scen, market(`M') cf("`CF'") bins("`A'/F4_`t'_cf_bins.dta") years("`A'/F4_`t'_cf_years.dta")
}
postclose `hf'
quietly use "`FS'", clear
gen str50 name = ""
foreach t of local t_spec {
    quietly replace name = "`n_`t''" if test == "`t'"
}
label var test      "Test"
label var name      "Specification"
label var regressor "The instrumented regressor"
label var F         "First-stage F of the instruments (clustered by market)"
order test name regressor F
label data "F4: the first stages of the instrumented specifications"
quietly save "`A'/F4_first_stage.dta", replace
format F %12.1f
list, noobs sepby(test)
export delimited using "`T'/F4_first_stage.csv", datafmt replace

* --- (4) the other markets ---
di as text _n "{hline 78}" _n "`n_markets'" _n "{hline 78}"
f3_pctdata, market(`MR') fine("`FINE'") out("`PTS'") nmin(`nmin') g(`G')
di as text "Regressions: " r(markets) " markets, " r(market_years) " market-years"
quietly use mkt year i z tot s if year == `y1' using "`PTS'", clear
drop year
quietly save "`LAST'"
f3_pctreg, points("`PTS'") ref(`ref') spec(2) out("`A'/F4_markets_coefficients.dta") g(`G') fstep(`fstep') flo(`flo') fhi(`fhi') `trend'
di as text "Mean effective minimum (the average marginal effect's point) " %6.3f r(kbar)
f3_pctcf, co("`A'/F4_markets_coefficients.dta") last("`LAST'") ref(`ref') dl(`dl') out("`CF'") g(`G')
f3_scen, market(`MR') cf("`CF'") bins("`A'/F4_markets_cf_bins.dta") years("`A'/F4_markets_cf_years.dta")

* ------------------------------------------------------------------------------
* F4.2 THE EFFECTS BY PERCENTILE
* ------------------------------------------------------------------------------
foreach t in `t_spec' `t_refs' markets {
    capture confirm file "`A'/F4_`t'_coefficients.dta"
    if _rc {
        di as error "`A'/F4_`t'_coefficients.dta not found: run F4.1 first"
        exit 601
    }
}
tempfile EF
local j = 0
foreach t in main `t_spec' `t_refs' markets {
    local ++j
    local f = cond("`t'" == "main", "`A'/F3_coefficients.dta", "`A'/F4_`t'_coefficients.dta")
    local rf = cond(`: list t in t_refs', substr("`t'", 2, .), "`ref'")
    quietly use i pctile me se if mod(i, `fstep') == 0 & inrange(i, `flo', `fhi') using "`f'", clear
    quietly set obs `=_N + 1'                          // the reference percentile itself: its distance to itself is zero
    quietly replace pctile = `rf' in L
    quietly replace me = 0 in L
    quietly replace se = 0 in L
    gen byte isref = _n == _N
    quietly drop if pctile > 100 * `fhi' / `G' | pctile < 100 * `flo' / `G'
    gen byte tn = `j'
    gen str8 test = "`t'"
    gen str50 name = "`n_`t''"
    gen int ref = `rf'
    if `j' > 1 append using "`EF'"
    quietly save "`EF'", replace
}
local zc = invnormal(1 - (1 - `ci' / 100) / 2)
gen double lo = me - `zc' * se
gen double hi = me + `zc' * se
sort tn pctile
quietly save "`EF'", replace
preserve
    keep test name ref pctile me se lo hi
    order test name ref pctile me se lo hi
    label var test "Test (main: the main design)"
    label var name "What it changes in the main design"
    label var ref  "Reference percentile"
    label var me   "Average marginal effect of the minimum wage"
    label var se   "Its standard error (clustered by market)"
    label var lo   "Lower end of the `ci'% interval"
    label var hi   "Upper end"
    format me se lo hi %9.3f
    export delimited using "`T'/F4_effects.csv", datafmt replace
restore
list test pctile me se if inlist(pctile, 10, 20, 30, 40, 50, 60, 70, 80, 90), noobs sepby(test)

* Figure: the effect of the minimum wage along the pay distribution under the
*   specifications, (a) with and (b) without the markets' trends. Caption notes: as the
*   thesis's figure of the effects (reference: the 75th percentile), every specification
*   with market and year effects: by OLS (black; in panel (a) the main specification),
*   by the split-sample IV (each half of a market-year's workers instrumented by the
*   other half; grey, short dashes) and by 2SLS (the market's own effective minimum of
*   the year before and its square; dark grey, dashes); panel (b) also with year effects only
*   (Lee's, OLS; light grey). Shaded: 95% intervals, standard errors clustered by market.
quietly use "`EF'", clear
gen str6 role = cond(inlist(test, "main", "notrend"), "ols", cond(substr(test, 1, 5) == "split", "split", cond(substr(test, 1, 2) == "iv", "iv", cond(test == "year", "year", ""))))
gen byte panel = cond(inlist(test, "split_tr", "iv_tr") | (test == "main" & "`trend'" != ""), 1, 2) if role != ""
quietly keep if !missing(panel)
label define f4_pn 1 "(a) With market trends" 2 "(b) Without market trends", replace
if "`trend'" == "" label define f4_pn 2 "Market and year effects", modify
label values panel f4_pn
sort panel role pctile
local c_ols   "$c_ink"
local c_split "$c_mid"
local c_iv    "$c_dark"
local c_year  "$c_s1"
local p_ols   "solid"
local p_split "shortdash"
local p_iv    "dash"
local p_year  "solid"
local r_ols   "OLS"
local r_split "Split-sample IV"
local r_iv    "2SLS"
local r_year  "Year effects only (OLS)"
local pl
local lg
local roles "ols split iv year"
foreach r of local roles {
    local pl `"`pl' (rarea lo hi pctile if role == "`r'", fcolor("`c_`r''%10") lwidth(none))"'
}
local j = 0
foreach r of local roles {
    local ++j
    local pl `"`pl' (line me pctile if role == "`r'", lcolor("`c_`r''") lpattern(`p_`r'') lwidth(1.1pt))"'
    local lg `"`lg' `=4 + `j'' "`r_`r''""'
}
quietly summarize hi, meanonly
local ytop = ceil(4 * max(r(max), 0)) / 4
quietly summarize lo, meanonly
local ybot = floor(4 * min(r(min), 0)) / 4
bm_lab `ybot'(0.25)`ytop', format(%9.2f)
twoway `pl', by(panel, cols(2) iscale(1) note("") legend(position(6)) imargin(1 4 1 2))       ///
    yline(0, lcolor("$c_mid") lwidth(0.4pt)) xline(`ref', lcolor("$c_mid") lpattern(dash) lwidth(0.6pt)) ///
    yscale(range(`ybot' `ytop')) ylabel(`r(labels)') xlabel(10(20)90)                           ///
    xtitle("Percentile of pay") ytitle("Effect of the minimum wage") subtitle(, size(9pt))     ///
    legend(order(`lg') rows(1) symxsize(16pt) symysize(2pt) keygap(2pt) colgap(7pt))            ///
    xsize($fig_w) ysize(3.3)
bm_export using "`GR'/F4_effects_specifications.pdf"

* Figure: the effect of the minimum wage along the pay distribution, a panel per
*   reference percentile. Caption notes: as the thesis's figure of the effects (market
*   and year effects, OLS), with each percentile and the minimum wage measured against
*   the median, the 75th percentile (the main design) and the 90th of the same market and
*   year. Hollow circle: the reference percentile. Shaded: 95% intervals, standard errors
*   clustered by market.
quietly use "`EF'", clear
quietly keep if test == "main" | strpos(" `t_refs_r' ", " " + test + " ") > 0
local allrefs : list ref | refs_r
local allrefs : list sort allrefs
local i = 0
foreach b of local allrefs {
    local ++i
    label define f4_ref `b' "(`=char(96 + `i')') Relative to P`b'", modify
}
label values ref f4_ref
local nb : word count `allrefs'
sort ref pctile
quietly summarize hi, meanonly
local ytop = ceil(4 * max(r(max), 0)) / 4
quietly summarize lo, meanonly
local ybot = floor(4 * min(r(min), 0)) / 4
bm_lab `ybot'(0.25)`ytop', format(%9.2f)
twoway (rarea lo hi pctile, fcolor("$c_ink%12") lwidth(none))                                   ///
       (line me pctile, lcolor("$c_ink") lwidth(1.1pt))                                         ///
       (scatter me pctile if isref, msymbol(Oh) mcolor("$c_ink") msize(medium) mlwidth(0.6pt)), ///
    by(ref, cols(`nb') iscale(1) note("") legend(position(6)) imargin(1 3 1 1))                 ///
    yline(0, lcolor("$c_mid") lwidth(0.4pt)) yscale(range(`ybot' `ytop')) ylabel(`r(labels)')   ///
    xlabel(10(20)90) xtitle("Percentile of pay") ytitle("Effect of the minimum wage")            ///
    subtitle(, size(9pt))                                                                        ///
    legend(order(2 "Effect of the minimum wage" 1 "`ci'% interval" 3 "Reference percentile") rows(1) symxsize(16pt) symysize(2pt) keygap(2pt) colgap(7pt)) ///
    xsize($fig_w) ysize(3.0)
bm_export using "`GR'/F4_effects_references.pdf"

* ------------------------------------------------------------------------------
* F4.3 THE TABLE AND THE GRIDS
* ------------------------------------------------------------------------------
local have
foreach t of local tests {                               // the tests whose files are on disk
    capture confirm file "`A'/F4_`t'_cf_bins.dta"
    local a = _rc
    capture confirm file "`A'/F4_`t'_cf_years.dta"
    if `a' | _rc di as text "No files of the test `t' in `A': it is left out of the table and the grids"
    else local have "`have' `t'"
}
local tests "`have'"
if "`tests'" == "" {
    di as error "No test's files in `A': run F4.1 first"
    exit 601
}
* --- The elasticity faced by the average worker's employer in each test, and the
*     minimum's share of its growth (the main design's first) ---
tempfile AVG
local i = 0
foreach t in main `tests' {
    local B = cond("`t'" == "main", "`A'/F3_cf_bins.dta", "`A'/F4_`t'_cf_bins.dta")
    local Y = cond("`t'" == "main", "`A'/F3_cf_years.dta", "`A'/F4_`t'_cf_years.dta")
    f3_average, bins("`B'") years("`Y'") m1(`m1')
    keep band workers eps_base eps_cf eps_last share_log
    gen byte tn = `i'
    gen str12 test = "`t'"
    gen str50 name = "`n_`t''"
    if `i' > 0 append using "`AVG'"
    quietly save "`AVG'", replace
    local ++i
}
gen byte ord = cond(band == 9, 0, band)
sort tn ord
label var test "Test"
label var name "What it changes in the main design"
order tn test name band workers eps_base eps_cf eps_last share_log
preserve
    drop tn ord
    format workers %9.1f
    format eps_* share_log %9.3f
    export delimited using "`T'/F4_averages.csv", datafmt replace
restore
* the table: a row per wage band, a column per test: the minimum's share of the growth of
*   the elasticity, percent (in logs)
keep ord band test share_log
quietly replace share_log = 100 * share_log
quietly reshape wide share_log, i(ord band) j(test) string
rename share_log* *
sort ord
drop ord
order band main `tests'
foreach t in main `tests' {
    label var `t' "`n_`t'': the minimum's share of the growth of the elasticity (%)"
    format `t' %9.1f
}
list, noobs sep(0) abbreviate(10)
export delimited using "`T'/F4_shares.csv", datafmt replace

* Figures: the grids, a row per test. Caption notes: each row repeats the thesis's
*   figures of the pay distribution (left) and of the elasticity (right) with and without
*   the rise of the minimum wage, with one thing changed in the main design.
*   F4_grid_trends: the split-sample IV and 2SLS with the markets' trends.
*   F4_grid_notrends: without the markets' trends: year effects only; market and year
*   effects by OLS, by the split-sample IV and by 2SLS. F4_grid_choices: the median and the 90th percentile as the reference;
*   labour markets of skill cells within sectors. F4_grid_robustness (the thesis's
*   appendix): the tests of its robustness section, in its order: kappa from every
*   job-to-job move (the same pay distribution; its elasticity is about twice as high,
*   so that panel has a vertical scale of its own), the other markets, every other
*   reference percentile (refs_r and refs_n), the split-sample IV. Left:
*   kernel density of the log real total hourly wage (Epanechnikov, bandwidth 0.05);
*   right: eps = 2 kappa g / (1 + kappa G). Solid lines: 2013 (orange) and 2024 (blue);
*   dashed blue line: 2024 with the real minimum wage of 2013; shaded: where the
*   elasticity of 2024 lies above it; vertical dashed lines: the real minimum wage of 2013
*   (orange) and of 2024 (blue). All panels on the same axes.
local top = 0                                           // one y axis for the two grids: at least the thesis's figures'
local k_only "kappa"
local gtests "`grid_trends' `grid_notrends' `grid_choices' `grid_robust'"
local gtests : list uniq gtests
local gtests : list gtests - k_only                     // the other kappa's elasticity has an axis of its own
local gtests : list gtests & tests
foreach t of local gtests {
    quietly bm_curves scen "`A'/F4_`t'_cf_bins.dta" "`A'/F4_`t'_cf_years.dta" `bw' `gstep' common
    bm_euroaxis
    quietly drop if !inrange(x, r(lo), r(hi))
    foreach v in g eps {
        quietly summarize `v', meanonly
        local top = max(`top', r(max))
    }
}
capture confirm file "$auxdata/$pay/F2_axes.dta"
if !_rc {
    quietly use "$auxdata/$pay/F2_axes.dta", clear
    local top = max(`top', gtop[1], etop[1])
}
bm_top `top'
local ytop = r(top)
bm_lab `r(labels)', format(`r(fmt)')
local ylabs `"`r(labels)'"'
foreach gr in trends notrends choices {
    local gt "`grid_`gr''"
    local gt : list gt & tests
    if "`gt'" == "" continue
    tempfile GD
    local i = 0
    foreach t of local gt {
        local ++i
        bm_curves scen "`A'/F4_`t'_cf_bins.dta" "`A'/F4_`t'_cf_years.dta" `bw' `gstep' common
        keep scen x g eps
        quietly reshape wide g eps, i(x) j(scen)
        gen byte tn = `i'
        if `i' > 1 append using "`GD'"
        quietly save "`GD'", replace
    }
    bm_euroaxis
    local xax `"`r(axis)'"'
    quietly drop if !inrange(x, r(lo), r(hi))
    quietly expand 2, gen(me)                           // me = 0: the density; 1: the elasticity
    forvalues s = 1/3 {
        gen double v`s' = cond(me, eps`s', g`s')
    }
    gen double shade = max(v2, v3) if me == 1          // the band from the dashed line up to y1's, where y1's is above
    gen byte panel = (tn - 1) * 2 + me + 1
    capture label drop f4_pan
    local i = 0
    foreach t of local gt {
        local ++i
        label define f4_pan `=2 * `i' - 1' "(`=char(96 + 2 * `i' - 1)') `g_`t'': g(w)" `=2 * `i'' "(`=char(96 + 2 * `i')') `g_`t'': ε(w)", add
    }
    label values panel f4_pan
    sort panel x
    quietly gen byte nokey = .
    local nt : word count `gt'
    twoway (rarea v3 shade x if me == 1, fcolor("$c_min%30") lwidth(none))                      ///
           (line v1 x, lcolor("`cy0'") lwidth(1.1pt))                                          ///
           (line v3 x, lcolor("`cy1'") lpattern(dash) lwidth(1.1pt))                            ///
           (line v2 x, lcolor("`cy1'") lwidth(1.1pt))                                         ///
           (line nokey x, lcolor("`cy0'") lpattern(dash) lwidth(0.6pt))                        ///
           (line nokey x, lcolor("`cy1'") lpattern(dash) lwidth(0.6pt)),                      ///
        by(panel, cols(2) iscale(1) note("") legend(position(6)) imargin(1 4 1 2))              ///
        xline(`m0', lcolor("`cy0'") lpattern(dash) lwidth(0.6pt))                              ///
        xline(`m1', lcolor("`cy1'") lpattern(dash) lwidth(0.6pt))                             ///
        `xax' yscale(range(0 `ytop')) ylabel(`ylabs') xtitle("`xlab'") ytitle("")              ///
        subtitle(, size(9pt))                                                                   ///
        legend(order(2 "`y0'" 4 "`y1'" 3 "`cf_name'" 1 "Effect of the minimum wage" 5 "Minimum wage, `y0'" 6 "Minimum wage, `y1'") rows(2) symxsize(16pt) symysize(3pt)) ///
        xsize($fig_w) ysize(`=0.9 + 1.55 * `nt'')
    bm_export using "`GR'/F4_grid_`gr'.pdf"
}
* --- the grid of the thesis's robustness section: drawn panel by panel and put together
*     (graph combine), so that the elasticity under the other kappa has its own axis ---
local gt "`grid_robust'"
local gt : list gt & tests
if "`gt'" != "" {
    local nt : word count `gt'
    local rh = 1.15                                     // the height of a row, inches: seven rows fit a page
    local H  = 0.9 + `rh' * `nt'                        // the figure's height
    local lf = 100 * 0.4 / `H'                          // the legend's share of it, percent: two rows of 0.2 inches, as in the other figures
    local fb = round(100 / `nt' + 4.2, 0.1)             // the last row's share of the panels' height: higher than the others by the labels of the wage, so that every row's plot comes out the same height (set by trial)
    bm_lab 0(`=`ytop' / 2')`ytop', format(%9.1f)        // three labels a panel: the rows are low
    local ylabs `"`r(labels)'"'
    local i = 0
    local pn
    foreach t of local gt {
        local ++i
        bm_curves scen "`A'/F4_`t'_cf_bins.dta" "`A'/F4_`t'_cf_years.dta" `bw' `gstep' common
        keep scen x g eps
        quietly reshape wide g eps, i(x) j(scen)
        bm_euroaxis
        local xax `"`r(axis)'"'
        quietly drop if !inrange(x, r(lo), r(hi))
        gen double shade = max(eps2, eps3)
        sort x
        local etop = `ytop'                             // the elasticity's axis: the grids' common one ...
        local elab `"`ylabs'"'
        if `: list t in k_only' {                       //   ... except under the other kappa
            local emax = 0
            forvalues s = 1/3 {
                quietly summarize eps`s', meanonly
                local emax = max(`emax', r(max))
            }
            bm_top `emax'
            local etop = r(top)
            bm_lab 0(`=`etop' / 2')`etop', format(%9.1f)   // one decimal, as the other panels: the same width of the axis
            local elab `"`r(labels)'"'
        }
        local xl = cond(`i' < `nt', "xlabel(, nolabels)", "fysize(`fb')")   // the wage is labelled under the last row only, which is that much higher
        local com `"xline(`m0', lcolor("`cy0'") lpattern(dash) lwidth(0.6pt)) xline(`m1', lcolor("`cy1'") lpattern(dash) lwidth(0.6pt)) `xax' `xl' xtitle("") ytitle("") legend(off) nodraw"'
        twoway (line g1 x, lcolor("`cy0'") lwidth(1.1pt))                                      ///
               (line g3 x, lcolor("`cy1'") lpattern(dash) lwidth(1.1pt))                        ///
               (line g2 x, lcolor("`cy1'") lwidth(1.1pt)),                                    ///
            `com' yscale(range(0 `ytop')) ylabel(`ylabs')                                       ///
            title("(`=char(96 + 2 * `i' - 1)') `g_`t'': g(w)", size(9pt)) name(f4r`=2 * `i' - 1', replace)
        twoway (rarea eps3 shade x, fcolor("$c_min%30") lwidth(none))                           ///
               (line eps1 x, lcolor("`cy0'") lwidth(1.1pt))                                    ///
               (line eps3 x, lcolor("`cy1'") lpattern(dash) lwidth(1.1pt))                      ///
               (line eps2 x, lcolor("`cy1'") lwidth(1.1pt)),                                  ///
            `com' yscale(range(0 `etop')) ylabel(`elab')                                        ///
            title("(`=char(96 + 2 * `i')') `g_`t'': ε(w)", size(9pt)) name(f4r`=2 * `i'', replace)
        local pn "`pn' f4r`=2 * `i' - 1' f4r`=2 * `i''"
    }
    * the legend, a strip under the panels (bm_strip): the lines, then the area and the minima; it and the x title are centred under the panels, 0.26 inches right of the figure's centre (measured on the figure)
    bm_strip, keys(line lcolor("`cy0'") lwidth(1.1pt) | line lcolor("`cy1'") lwidth(1.1pt) | line lcolor("`cy1'") lpattern(dash) lwidth(1.1pt) | area fcolor("$c_min%30") lwidth(none) | line lcolor("`cy0'") lpattern(dash) lwidth(0.6pt) | line lcolor("`cy1'") lpattern(dash) lwidth(0.6pt)) ///
        order(1 "`y0'" 2 "`y1'" 3 "`cf_name'" 4 "Effect of the minimum wage" 5 "Minimum wage, `y0'" 6 "Minimum wage, `y1'") cols(3) xsize($fig_w) ysize(`H') height(`=`H' * `lf' / 100') shift(0.26) name(f4rl)
    graph combine `pn', cols(2) iscale(1) imargin(1 4 1 2) b1title("`xlab'", size(10pt) margin(l=8.9)) name(f4rg, replace) nodraw
    graph combine f4rg f4rl, cols(1) iscale(1) imargin(zero) graphregion(margin(zero)) xsize($fig_w) ysize(`H')
    bm_export using "`GR'/F4_grid_robustness.pdf"
    graph drop `pn' f4rg f4rl
}

* Figure: the elasticity with and without the rise of the minimum wage, kappa from every
*   job-to-job move. Caption notes: as the thesis's figure of the elasticity, with kappa
*   computed from all job-to-job moves over the exits (the textbook measure) instead of
*   the moves up the pay ladder only; the pay distributions are the same. Solid lines:
*   2013 (orange) and 2024 (blue), each with the kappa of its year; dashed blue line: 2024
*   with the real minimum wage of 2013, kappa of 2024; shaded: where the curve of 2024
*   lies above it; vertical dashed lines: the real minimum wage of 2013 (orange) and of 2024
*   (blue).
if `: list posof "kappa" in tests' {
    bm_curves scen "`A'/F4_kappa_cf_bins.dta" "`A'/F4_kappa_cf_years.dta" `bw' `gstep' common
    bm_euroaxis
    local xax `"`r(axis)'"'
    quietly drop if !inrange(x, r(lo), r(hi))
    keep scen x eps
    quietly reshape wide eps, i(x) j(scen)
    gen double shade = max(eps2, eps3)
    sort x
    local emax = 0
    forvalues s = 1/3 {
        quietly summarize eps`s', meanonly
        local emax = max(`emax', r(max))
    }
    bm_top `emax'
    local etop = r(top)
    bm_lab `r(labels)', format(`r(fmt)')
    local yl `"`r(labels)'"'
    local mwt `"text(`=1.045 * `etop'' `=`m0' + 0.015' "Minimum" "wage `y0'", placement(se) justification(left) size(8pt) color("$c_dark")) text(`=1.045 * `etop'' `=`m1' + 0.015' "Minimum" "wage `y1'", placement(se) justification(left) size(8pt) color("$c_dark"))"'
    twoway (rarea eps3 shade x, fcolor("$c_min%30") lwidth(none))                               ///
           (line eps1 x, lcolor("`cy0'") lwidth(1.1pt))                                        ///
           (line eps3 x, lcolor("`cy1'") lpattern(dash) lwidth(1.1pt))                          ///
           (line eps2 x, lcolor("`cy1'") lwidth(1.1pt)),                                      ///
        xline(`m0', lcolor("`cy0'") lpattern(dash) lwidth(0.6pt)) xline(`m1', lcolor("`cy1'") lpattern(dash) lwidth(0.6pt)) ///
        `mwt' `xax' yscale(range(0 `=1.06 * `etop'')) xtitle("`xlab'") ylabel(`yl') ytitle("ε(w)") ///
        legend(order(2 "`y0'" 4 "`y1'" 3 "`cf_name'" 1 "Effect of the minimum wage") rows(1) symxsize(6) symysize(2) keygap(1.2) colgap(3.5)) ///
        xsize($fig_ws) ysize(2.9)
    bm_export using "`GR'/F4_eps_kappa.pdf"
}

* ------------------------------------------------------------------------------
* F4.4 THE OUT-OF-SAMPLE TEST
* ------------------------------------------------------------------------------
capture confirm file "`A'/F3_points.dta"
if _rc {
    di as error "`A'/F3_points.dta not found: run F3.1 first"
    exit 601
}
local ib = `ref' * `G' / 100
quietly use if s using "`A'/F3_points.dta", clear
bysort mkt year: egen double zb = max(cond(i == `ib', z, .))
gen double k  = mw - zb
gen double k2 = k^2
gen double y  = z - zb
quietly summarize k if i == `ib' [aw = tot], meanonly
local km = r(mean)                                       // the average marginal effect: the derivative at the worker-weighted mean of e
tempfile OS PR
tempname ho
postfile `ho' int i double(pctile slope se r2 me_early me_all sd_act) using "`OS'", replace
local first = 1
forvalues i = `flo'(`fstep')`=`ib' - 1' {
    quietly reghdfe y k k2 [aw = tot] if i == `i' & year <= `osplit', absorb(mkt year)
    local c1 = _b[k]
    local c2 = _b[k2]
    quietly reghdfe y k k2 [aw = tot] if i == `i', absorb(mkt year)
    local a1 = _b[k]
    local a2 = _b[k2]
    preserve
        quietly keep if i == `i' & inlist(year, `osplit', `y1')
        keep mkt year y k tot
        quietly reshape wide y k tot, i(mkt) j(year)
        gen double act  = y`y1' - y`osplit'
        gen double pred = (`c1' * k`y1' + `c2' * k`y1'^2) - (`c1' * k`osplit' + `c2' * k`osplit'^2)
        quietly regress act pred [aw = tot`y1'], vce(robust)
        local sl = _b[pred]
        local ss = _se[pred]
        local r2 = e(r2)
        quietly summarize act [aw = tot`y1']
        post `ho' (`i') (100 * `i' / `G') (`sl') (`ss') (`r2') (`c1' + 2 * `km' * `c2') (`a1' + 2 * `km' * `a2') (r(sd))
        if `: list i in opanels' {
            keep mkt act pred tot`y1'
            rename tot`y1' tot
            gen int i = `i'
            if !`first' append using "`PR'"
            quietly save "`PR'", replace
            local first = 0
        }
    restore
}
postclose `ho'
quietly use "`OS'", clear
label var pctile   "Percentile"
label var slope    "Slope of the actual change `osplit'-`y1' on the predicted one, across the markets"
label var se       "Its standard error (robust)"
label var r2       "R2"
label var me_early "Average marginal effect of the minimum wage, estimated on `yf'-`osplit'"
label var me_all   "The same, estimated on `yf'-`y1'"
label var sd_act   "Standard deviation of the actual change across the markets"
format slope se r2 me_early me_all sd_act %9.3f
list pctile slope se r2 me_early me_all sd_act, noobs
export delimited pctile slope se r2 me_early me_all sd_act using "`T'/F4_out_of_sample.csv", datafmt replace

* Figure: the out-of-sample test. Caption notes: each circle a market (regions within
*   sectors), its size the market's workers in 2024; horizontal axis: the change from 2018
*   to 2024 of the percentile's log distance from the 75th percentile predicted by the
*   effective-minimum regressions with market and year effects (no market trends) estimated on 2011-2018 only;
*   vertical axis: the actual change; dashed line: the 45-degree line. Slopes and R2 in
*   the text (F4_out_of_sample.csv).
quietly use "`PR'", clear
local j = 0
foreach i of local opanels {
    local ++j
    local p = 100 * `i' / `G'
    local p : display %3.0f `p'
    local p = trim("`p'")
    local sfx = cond(`p' == 50, "Median", "`p'th percentile")
    label define f4_os `i' "(`=char(96 + `j')') `sfx'", modify
}
label values i f4_os
quietly summarize act, meanonly
local lo = r(min)
local hi = r(max)
quietly summarize pred, meanonly
local rg = max(`hi', r(max)) - min(`lo', r(min))
local st = cond(`rg' > 0.6, 0.2, cond(`rg' > 0.3, 0.1, 0.05))     // the step of the axes' labels
local lo = floor(min(`lo', r(min)) / `st') * `st'
local hi = ceil(max(`hi', r(max)) / `st') * `st'
bm_lab `lo'(`st')`hi', format(`=cond(`st' >= 0.1, "%9.1f", "%9.2f")')
twoway (function y = x, range(`lo' `hi') lcolor("$c_mid") lpattern(dash) lwidth(0.6pt))          ///
       (scatter act pred [aw = tot], msymbol(Oh) mcolor("$c_ink") msize(vsmall) mlwidth(0.4pt)), ///
    by(i, cols(2) iscale(1) note("") legend(off) imargin(1 4 1 2))                              ///
    xscale(range(`lo' `hi')) yscale(range(`lo' `hi')) xlabel(`r(labels)') ylabel(`r(labels)')  ///
    xtitle("Predicted change, `osplit'-`y1' (estimated on `yf'-`osplit')") ytitle("Actual change, `osplit'-`y1'") ///
    subtitle(, size(9pt)) xsize($fig_w) ysize(5.6)
bm_export using "`GR'/F4_out_of_sample.pdf"

log close
