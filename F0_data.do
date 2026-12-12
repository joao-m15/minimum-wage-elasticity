* ==============================================================================
* F0. THE DATA: THE WORKER-YEARS AND THE VARIABLES THE CHAIN USES
* ==============================================================================
* Stage:    0. Data
* Purpose:  loads the raw data keeping, from the start, only the worker-years with base
*           pay and at least hmin normal hours a month, hmin_pt for the part-timers
*           (SETTINGS), and only the variables and the years the chain uses, so that the
*           later files are light and fast; checks that it has one row per worker and
*           year; relabels the regions; saves them for F1. Also describes the years from
*           desc_y0 (2002): the minimum wage, the share of workers at the minimum and the
*           Kaitz index (a table and the descriptive figure).
* Inputs:   $data (datasets/QP.dta)
* Outputs:  auxiliary datasets/F0_data.dta; tables/F0_years.csv; graphs/F0_minimum_wage.pdf
* Used by:  F1 (every pay measure)
* ------------------------------------------------------------------------------
* DETAILS
* ------------------------------------------------------------------------------
*   F0.1 the variables kept: the worker and the firm (w_id, f_id), the year, the parts of
*        pay (rbase, base pay; rextra, overtime pay; prest_reg and prest_irreg, regular and
*        irregular payments; rganho, earnings), normal and overtime hours (hnormais,
*        hextra), full-time or part-time (reg_dur), the minimum wage and the price index
*        (min_wage; inflation, 2015 = 1), the sector (sect_comp4), gender, age, education
*        (hab_comp3), the qualification level
*        (nqual1) and the NUTS II region of the establishment (nut2_est, relabelled: the
*        file gives it the labels of another variable). Only the years from y0 - 1 to y1
*        (SETTINGS) are loaded, and saved for F1 sorted by worker and year: the year before
*        the first is kept for the moves into it. Stops if a worker has more than one row
*        in a year.
*        -> auxiliary datasets/F0_data.dta
*   F0.2 every year from desc_y0 (header: 2002) to y1: the minimum wage (nominal and in
*        prices of pbase) and, on the monthly base pay of the full-timers, the share of
*        worker-years at the minimum and the Kaitz index (the figure: the minimum wage on
*        the left; the share
*        and the Kaitz index together on the right, one on each y axis; the Troika
*        program shaded). The figure motivates the thesis: the minimum wage has mattered
*        more and more since the Troika program. It starts in 2002 because the file has
*        every year from then on (2001 is missing) and the years before the program show
*        what came before: the minimum rose about half as fast
*        -> tables/F0_years.csv; graphs/F0_minimum_wage.pdf (the descriptive figure)
*   Each part runs on its own after the header: both read the raw data.
* The Kaitz index and the share at the minimum are on monthly base pay, the pay the
*   minimum is a floor on: the Kaitz index is the monthly minimum over the median monthly
*   base wage (rbase); the share at the minimum, the worker-years whose monthly base pay
*   is the minimum itself, from 0.9945 to 1.01 times it (atmin_hi, header): room for
*   rounding, and no more. The wider bin of the BM pay bins, up to 1.0455 times the
*   minimum, also takes the round wages just above it (500 euros when the minimum was 485,
*   850 when it was 820) and reads 8 to 11 points higher.
* The file has one row per worker and year (1986-2024, without 1990 and 2001) and comes
*   without floors on hours or pay. The restriction, applied as the file is read, so that
*   every statistic of the chain comes after it, is Oliveira's (2023): at least hmin (120)
*   normal hours in the month for a full-timer and hmin_pt (60) for a part-timer (reg_dur
*   = 2; the file has it from 2000), with base pay in the month. There is no floor on pay.
*   The descriptive table and figure (F0.2) compare monthly base pay with the monthly
*   minimum, a full-timer's, so they take the full-timers only.
* Education (F1's skill cells), from hab_comp3: basic education or less (codes 1 to 4: up
*   to the 3rd cycle, 9 years of schooling), secondary or post-secondary (5, 6), higher
*   education (7 to 10); 11 (other) and 12 (not known) are in no cell.

clear all
set more off
version 17.0

* --- Folders, data and settings: set in the SETTINGS block of 00_Master.do ---
if "$dofiles" == "" | "$data" == "" | "$logs" == "" | "$auxdata" == "" | "$tables" == "" | "$graphs" == "" | "$y0" == "" | "$hmin" == "" | "$hmin_pt" == "" | "$pbase" == "" | "$c_ink" == "" | "$fig_w" == "" {
    di as error "Folders or settings not set: run the SETTINGS block at the top of 00_Master.do first"
    exit 198
}
capture log close
log using "$logs/F0_data.log", replace text

local vars     "year w_id f_id rbase rextra prest_reg prest_irreg rganho hnormais hextra reg_dur min_wage inflation sect_comp4 female age hab_comp3 nqual1 nut2_est"   // the variables kept
local out_file "$auxdata/F0_data.dta"     // output: the years of the analysis, for F1
local y0       $y0                        // the first and the last year of the analysis
local y1       $y1
local pbase    $pbase                     // real pay in prices of this year
local desc_y0  2002                       // F0.2: the first year of the descriptive table and figure
local tr_y0    2011                       // F0.2: the Troika program (May 2011 to May 2014), shaded in the figure: its first ...
local tr_y1    2013                       //   ... and its last October observation (the minimum frozen at 485 euros)
local atmin_hi 1.01                       // F0.2, the share at the minimum: base pay from 0.9945 (floor_lo) to atmin_hi times the monthly minimum
local keep     "((reg_dur == 2 & hnormais >= $hmin_pt) | (reg_dur != 2 & hnormais >= $hmin)) & rbase > 0 & !missing(hnormais, rbase, min_wage)"   // the worker-years kept: base pay in the month and the floor on normal hours, the full-timers' or the part-timers' (reg_dur = 2)
local keep_ft  "reg_dur != 2 & hnormais >= $hmin & rbase > 0 & !missing(hnormais, rbase, min_wage)"   // F0.2: the full-timers among them
run "$dofiles/F_programs.do"

capture confirm file "$data"
if _rc {
    di as error "$data not found: set the data file in the SETTINGS block of 00_Master.do"
    exit 601
}

* ------------------------------------------------------------------------------
* F0.1 THE VARIABLES KEPT; THE YEARS OF THE ANALYSIS SAVED FOR F1
* ------------------------------------------------------------------------------
use `vars' if inrange(year, `y0' - 1, `y1') & `keep' using "$data", clear
quietly compress
sort w_id year
capture by w_id year: assert _N == 1
if _rc {
    di as error "$data has more than one row for some worker and year: the chain needs one"
    duplicates report w_id year
    exit 459
}
bm_rlabel nut2_est
label var age       "Age"
label var hab_comp3 "Education (hab_comp3)"
label var nqual1    "Qualification level (nqual1)"
label var nut2_est  "NUTS II region of the establishment"
label var min_wage  "Monthly minimum wage (euros, October)"
quietly count
di as text "The data kept, `=`y0' - 1'-`y1': " %12.0fc r(N) " worker-years (one per worker and year) with base pay and at least $hmin normal hours, $hmin_pt for the part-timers"
quietly count if reg_dur == 2
di as text "Part-timers among them: " %12.0fc r(N)
quietly count if missing(rextra, prest_reg, prest_irreg, rganho, hextra, inflation, sect_comp4, female, age, hab_comp3, nqual1, nut2_est)
di as text "With a missing value in a kept variable: " r(N)
label data "F0: data of the F chain, `=`y0' - 1'-`y1' (the floor on normal hours applied)"
save "`out_file'", replace
describe, short

* ------------------------------------------------------------------------------
* F0.2 THE YEARS FROM DESC_Y0: THE MINIMUM WAGE, THE SHARE AT THE MINIMUM, THE KAITZ INDEX
* ------------------------------------------------------------------------------
use year rbase hnormais reg_dur min_wage inflation if inrange(year, `desc_y0', `y1') & `keep_ft' using "$data", clear
drop hnormais reg_dur
quietly summarize inflation if year == `pbase', meanonly
if r(N) == 0 {
    di as error "No worker-years in `pbase': pbase (SETTINGS) must be a year of the data"
    exit 459
}
local ipb = r(mean)                                     // the price index of pbase
gen double xb  = ln(rbase / min_wage)
gen byte atmin = xb >= $floor_lo & xb < ln(`atmin_hi')   // base pay at the minimum
drop xb
collapse (count) n = rbase (mean) mw = min_wage inflation atmin (p50) base50 = rbase, by(year)
sort year
gen double rmw   = mw * `ipb' / inflation               // the real minimum, euros of pbase
gen double kaitz = mw / base50                          // the monthly minimum over the median monthly base wage
quietly replace atmin = 100 * atmin
drop inflation
order year n mw rmw base50 kaitz atmin
label var n      "Worker-years"
label var mw     "Monthly minimum wage (euros)"
label var rmw    "Monthly minimum wage (euros of `pbase')"
label var base50 "Median monthly base wage (euros)"
label var kaitz  "Kaitz index: the monthly minimum over the median monthly base wage"
label var atmin  "Worker-years with base pay at the monthly minimum (%)"
format n %12.0fc
format mw rmw base50 %9.1f
format atmin %9.2f
format kaitz %9.3f
list, noobs sep(0) abbreviate(12)
export delimited using "$tables/F0_years.csv", datafmt replace

* Figure: the minimum wage and its bite. Caption notes: the full-time worker-years of the
*   data (at least 120 normal hours a month). (a)
*   The monthly minimum wage in October of each year, in euros (nominal, dashed) and in
*   2015 euros (real: deflated by the consumer price index). (b) Left axis: the share of
*   worker-years with monthly base pay at the minimum wage (from 0.9945 to 1.01 times it),
*   in percent; right axis (grey, dashed): the Kaitz index, the monthly minimum wage over
*   the median monthly base wage (the two measures of panel B of Oliveira's (2023) Figure
*   1). Shaded: the Troika program (May 2011 to May 2014), when the minimum was frozen at
*   485 euros; the observations are those of October.
quietly summarize year, meanonly
local xa = r(min)
local xb = r(max)
local xmid = round((`xa' + `xb') / 2)                    // the labelled years: the first, the middle and the last one and the two half-way between them, with a small tick at every year
local xax `"xscale(range(`=`xa' - 0.5' `=`xb' + 0.5')) xlabel(`xa' `=round((`xa' + `xmid') / 2)' `xmid' `=round((`xmid' + `xb') / 2)' `xb') xmtick(`xa'(1)`xb') xtitle("")"'
local mk  "msize(2pt) lwidth(0.9pt)"
local t0  = `tr_y0' - 0.5                               // the Troika program's band: its October observations, tr_y0 to tr_y1
local t1  = `tr_y1' + 0.5
local ys   2.5                                           // the figure's height, inches
local wa   2.665                                         // the width of panel (a), inches: panel (b), with an axis on each side, takes the rest of
                                                         //   fig_w, which makes the two plot areas equally wide (2.37 inches each)
* --- (a) the minimum wage, real and nominal: each line named beside its first years; the
*     axis labelled every st_a euros ---
local st_a 100
local lo = .
local hi = .
foreach v in rmw mw {
    quietly summarize `v', meanonly
    local lo = min(`lo', r(min))
    local hi = max(`hi', r(max))
}
local ylo = floor(`lo' / `st_a') * `st_a'
local yhi = ceil(`hi' / `st_a') * `st_a'
bm_lab `ylo'(`st_a')`yhi', format(%9.0fc)
local yl `"`r(labels)'"'
local gap = 0.035 * (`yhi' - `ylo')
quietly summarize rmw if year == `xa', meanonly
local yr = r(mean) + 1.6 * `gap'
quietly summarize mw if year == `xa' + 3, meanonly
local yn = r(mean) - `gap'
twoway (scatteri `yhi' `t0' `yhi' `t1', recast(area) base(`ylo') fcolor("$c_pale") lcolor("$c_pale") lwidth(none)) ///
       (connected rmw year, lcolor("$c_ink") mcolor("$c_ink") msymbol(O) `mk')                              ///
       (connected mw year, lcolor("$c_dark") lpattern(dash) mcolor("$c_dark") msymbol(Oh) mlwidth(0.7pt) `mk'),            ///
    text(`yr' `xa' "Real" "(`pbase' prices)", placement(ne) justification(left) size(8pt) color("$c_ink")) ///
    text(`yn' `=`xa' + 3' "Nominal", placement(se) size(8pt) color("$c_dark"))                              ///
    text(`=`yhi' - `gap'' `=(`t0' + `t1') / 2' "Troika" "program", placement(s) size(8pt) color("$c_dark"))  ///
    yscale(range(`ylo' `yhi')) ylabel(`yl') ytitle("") `xax'                                                ///
    subtitle("(a) Monthly minimum wage (euros)") legend(off) name(f0_1, replace) nodraw fxsize(`=100 * `wa' / `ys'')   // fxsize: percent of the figure's smaller side, its height
* --- (b) the share at the minimum (left axis; black, filled, as the first series of panel
*     a) and the Kaitz index (right axis; grey, hollow, as the second), each line named
*     on the plot: the share above its first years, the index below its years after the
*     program. The axes are labelled every st_l percent and every st_r of the index, with
*     the same number of steps (the shorter one extended downwards), so that their ticks
*     line up ---
local st_l 5
local st_r 0.05
quietly summarize atmin, meanonly
local i0 = floor(r(min) / `st_l')
local i1 = ceil(r(max) / `st_l')
quietly summarize kaitz, meanonly
local j0 = floor(r(min) / `st_r' + 1e-9)
local j1 = ceil(r(max) / `st_r' - 1e-9)
local ns = max(`i1' - `i0', `j1' - `j0')
local i0 = `i1' - `ns'
local j0 = `j1' - `ns'
local ln
local rn
forvalues s = 0/`ns' {
    local ln "`ln' `=(`i0' + `s') * `st_l''"
    local rn "`rn' `=round((`j0' + `s') * `st_r', 0.0001)'"
}
local ylo = `i0' * `st_l'
local yhi = `i1' * `st_l'
local klo = `j0' * `st_r'
local khi = `j1' * `st_r'
bm_lab `ln', format(%9.0f)
local yl `"`r(labels)'"'
bm_lab `rn', format(%9.2f)
local kl `"`r(labels)'"'
quietly summarize atmin if year <= `xa' + 6, meanonly    // the share's name: two lines above the line's first years, just clear of its rise
local ya = r(max) + 0.025 * (`yhi' - `ylo')
quietly summarize kaitz if year > `tr_y1', meanonly      // the index's name: below the line, after the program (on the right axis's scale)
local yk = r(min) - 0.035 * (`khi' - `klo')
twoway (scatteri `yhi' `t0' `yhi' `t1', recast(area) base(`ylo') fcolor("$c_pale") lcolor("$c_pale") lwidth(none)) ///
       (connected atmin year, yaxis(1) lcolor("$c_ink") mcolor("$c_ink") msymbol(O) `mk')                   ///
       (connected kaitz year, yaxis(2) lcolor("$c_dark") lpattern(dash) mcolor("$c_dark") msymbol(Oh) mlwidth(0.7pt) `mk'), ///
    yscale(range(`ylo' `yhi') axis(1)) ylabel(`yl', axis(1)) ytitle("Share at the minimum (%)", axis(1)) ///
    yscale(range(`klo' `khi') axis(2)) ylabel(`kl', axis(2) tposition(inside) labgap(3pt)) ytitle("Kaitz index", axis(2)) `xax' ///
    text(`ya' `=`xa' + 0.8' "Share at the" "minimum", placement(ne) justification(left) size(8pt) color("$c_ink")) ///
    text(`yk' `=`tr_y1' + 1.3' "Kaitz index", yaxis(2) placement(se) justification(left) size(8pt) color("$c_dark")) ///
    subtitle("(b) Bite of the minimum wage") legend(off) name(f0_2, replace) nodraw
graph combine f0_1 f0_2, rows(1) iscale(1) imargin(2 4 0 0) xsize($fig_w) ysize(`ys')
bm_export using "$graphs/F0_minimum_wage.pdf"
graph drop f0_1 f0_2

log close
