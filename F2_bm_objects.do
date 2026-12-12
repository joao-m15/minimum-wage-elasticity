* ==============================================================================
* F2. THE BM OBJECTS: THE WHOLE ECONOMY, THE SECTORS AND THE REGIONS
* ==============================================================================
* Stage:    2. BM objects
* Purpose:  for the pay measure in force (SETTINGS: pay), the density of pay and the
*           Burdett-Mortensen elasticity along the pay distribution, every year from y0 to
*           y1: of the whole economy as one labour market, with tables by year and by
*           percentile; and of each sector and each region, the two parts of the labour
*           markets of the design (regions within sectors), a panel each.
* Inputs:   auxiliary datasets/<pay>/F1_economy_bins.dta, F1_economy_years.dta,
*           F1_minimum_wage.dta, F1_sector_bins.dta, F1_sector_years.dta,
*           F1_region_bins.dta, F1_region_years.dta (F1)
* Outputs:  graphs/<pay>/F2_density_eps.pdf; graphs/<pay>/grids/F2_sectors_density.pdf,
*           F2_sectors_eps.pdf, F2_regions_density.pdf, F2_regions_eps.pdf;
*           tables/<pay>/F2_years.csv, F2_percentiles.csv; auxiliary datasets/<pay>/
*           F2_axes.dta (the y axes of the economy's figure, for F3's and F4's)
* Used by:  the thesis (the data section's figure and table, the appendix grids); F3 and
*           F4 read F2_axes.dta
* ------------------------------------------------------------------------------
* DETAILS
* ------------------------------------------------------------------------------
*   F2.1 the density of pay and the elasticity against the real hourly wage, side by side,
*        one line per year
*        -> graphs/<pay>/F2_density_eps.pdf
*   F2.2 tables
*        -> tables/<pay>/F2_years.csv: by year: worker-years, the hourly minimum, the share
*           at the minimum, the Kaitz index, percentiles and spreads of pay, the flows and
*           kappa, g and eps at the 10th percentile, and the peaks of g and of eps with the
*           pay where they are
*        -> tables/<pay>/F2_percentiles.csv: by year and percentile (10, 50, 90): pay, g, G,
*           kappa and eps
*   F2.3 the density and the elasticity of each sector and of each region, a panel per
*        unit on common axes, one line per year
*        -> graphs/<pay>/grids/F2_sectors_*.pdf, F2_regions_*.pdf
*   Each part reads only F1's files, so each runs on its own after the header. With
*   economy_only = 1 (the master sets it for the pay measure of figpay) the file stops
*   after F2.2.
*
* --- Sample and measures ---
* Worker-years: F1's (sectors 1-25, ages agemin-agemax), y0 to y1.
* Pay (the figures): the log real hourly wage of the pay measure, in euros of pbase (F1),
*   on a log scale labelled in euros an hour (bm_euroaxis). F1's pay is measured against
*   the year's minimum (x = ln(hourly wage x hft) - ln(monthly minimum)); adding the
*   year's log real minimum (bm_realbins) moves a year's curve sideways and leaves each
*   worker's G, g, kappa and eps as they are. The tables keep F1's pay, against the
*   minimum, and give the real hourly wage beside it.
* G, g, kappa and eps: F_programs.do. kappa from the year's flows (F1: the moves up the
*   pay ladder by pay rank, mass moves as stays, aligned on the year the moves end in). g
*   and G are drawn at points every gstep log points from the lowest yearly 1st percentile
*   to the highest yearly 99th.
* F2.3: the units' pay on the wide axis (bm_euroaxis, wide: 2.2-43 euros an hour), every
*   panel on the same axes; kappa of the unit and year, from its own workers' flows (F1).
* F2.2: share at the minimum = the worker-years with an hourly wage of 0.9945-1.0455
*   times the hourly minimum (bm_floor); spread_bottom = p50 - p10, spread_top = p90 -
*   p70; g_p10 and eps_p10 at the 10th percentile (G = 0.10); the peaks: the highest g and
*   the highest eps on the curves' points, the real hourly wage there and that wage as a
*   multiple of the year's minimum.

clear all
set more off
version 17.0

* --- Folders, data and settings: set in the SETTINGS block of 00_Master.do ---
if "$dofiles" == "" | "$logs" == "" | "$auxdata" == "" | "$tables" == "" | "$graphs" == "" | "$y0" == "" | "$bw" == "" | "$c_ink" == "" | "$fig_w" == "" {
    di as error "Folders or settings not set: run the SETTINGS block at the top of 00_Master.do first"
    exit 198
}
if !inlist("$pay", "rganho", "base") {
    di as error `"pay (SETTINGS) must be rganho or base, not "$pay""'
    exit 198
}
foreach d in logs tables graphs {
    capture mkdir "${`d'}/$pay"
}
capture log close
log using "$logs/$pay/F2_bm_objects.log", replace text

local bin_file "$auxdata/$pay/F1_economy_bins.dta"    // input (F1): year x pay bin
local yr_file  "$auxdata/$pay/F1_economy_years.dta"   // input (F1): year: share at the minimum, flows, kappa
local mw_file  "$auxdata/$pay/F1_minimum_wage.dta"    // input (F1): the minimum by year
local y0       $y0                               // the first and the last year
local y1       $y1
local pbase    $pbase                            // real pay in euros of this year
local hft      $hft                              // hours a month of a full-timer
local bstep    $bstep                            // F1's pay bins (log points): real pay stays on them
local gstep    $gstep                            // g, G and eps are drawn at points this far apart (log points)
local bw       $bw                               // kernel bandwidth of the pay densities, log points
local pcts     "10 50 90"                        // F2.2: the percentiles of the percentile table
local paylab : copy global paylab_$pay           // the figures' pay axis
local xlab     "`paylab' (`pbase' euros, log scale)"
run "$dofiles/F_programs.do"

foreach f in bin_file yr_file mw_file {
    capture confirm file "``f''"
    if _rc {
        di as error "``f'' not found: run F1_sample.do first"
        exit 601
    }
}

* ------------------------------------------------------------------------------
* F2.1 THE DENSITY OF PAY AND THE ELASTICITY AGAINST THE REAL HOURLY WAGE
* ------------------------------------------------------------------------------
tempfile mk bins curves
bm_realbins econ "`bin_file'" "`mw_file'" `bstep' "`bins'" "`mk'"
bm_curves econ "`bins'" "`yr_file'" `bw' `gstep'
quietly merge m:1 econ year using "`mk'", keepusing(xmin) nogen
sort econ year x
quietly save "`curves'"
* --- the y axes of the figure: the round tops that hold every year's g and eps, saved for
*     F3's and F4's figures ---
quietly summarize g, meanonly
bm_top `r(max)'
local gtop = r(top)
quietly summarize eps, meanonly
bm_top `r(max)'
local etop = r(top)
preserve
    clear
    quietly set obs 1
    gen double gtop = `gtop'
    gen double etop = `etop'
    label var gtop "Top of the y axis of g in the curve figures"
    label var etop "Top of the y axis of eps in the curve figures"
    quietly save "$auxdata/$pay/F2_axes.dta", replace
restore

* Figure: the density of pay and the BM elasticity in the whole economy, (a) g(w) and (b)
*   eps(w) side by side. Caption notes: workers aged 18-64 in the private business sector
*   (sectors 1-25). w: log real total hourly wage (base pay, regular payments and
*   overtime pay over normal plus overtime hours; 2015 euros, consumer price index; with
*   pay = base, the base hourly wage), labelled in euros an hour; g(w), its kernel density
*   (Epanechnikov, bandwidth 0.05); eps(w) = 2 kappa g(w) / (1 + kappa G(w)), kappa from
*   the year's flows. One line per year: orange (2011) through grey to blue (2024).
use "`curves'", clear
bm_plot_econ, panels(g eps) xtitle("`xlab'") gtop(`gtop') etop(`etop') file("$graphs/$pay/F2_density_eps.pdf")

* ------------------------------------------------------------------------------
* F2.2 TABLES: BY YEAR AND BY PERCENTILE
* ------------------------------------------------------------------------------
* --- The peaks of g and of eps each year, on the curves' points (pay against the year's
*     minimum, so the pay at the peak is a multiple of it) ---
tempfile pk
bm_curves econ "`bin_file'" "`yr_file'" `bw' `gstep'
foreach m in g eps {
    bysort year (`m' x): gen double `m'_peak   = `m'[_N]
    by year: gen double `m'_peak_x = x[_N]
}
by year: keep if _n == 1
keep econ year g_peak g_peak_x eps_peak eps_peak_x
quietly save "`pk'"

* --- Year ---
bm_p10 econ "`bin_file'" "`yr_file'" `bw'
quietly merge 1:1 econ year using "`yr_file'", keepusing(n_wy n_out p_ee p_en share_up) nogen
quietly merge 1:1 econ year using "`pk'", nogen
quietly merge m:1 year using "`mw_file'", keepusing(lrmw) keep(master match) nogen
gen double rmw_hour     = exp(lrmw) / `hft'
gen double g_peak_eur   = exp(g_peak_x + lrmw) / `hft'
gen double g_peak_rel   = exp(g_peak_x)
gen double eps_peak_eur = exp(eps_peak_x + lrmw) / `hft'
gen double eps_peak_rel = exp(eps_peak_x)
label var rmw_hour     "Hourly minimum wage of a full-timer (euros of `pbase')"
label var g_peak       "Highest density of pay"
label var g_peak_eur   "Real hourly wage where the density peaks (euros of `pbase')"
label var g_peak_rel   "The same, as a multiple of the minimum"
label var eps_peak     "Highest BM elasticity"
label var eps_peak_eur "Real hourly wage where the elasticity peaks (euros of `pbase')"
label var eps_peak_rel "The same, as a multiple of the minimum"
drop econ lrmw g_peak_x eps_peak_x
order year n_wy n_out rmw_hour share_atmin kaitz p10 p50 p70 p90 spread_bottom spread_top p_ee p_en share_up kappa ///
    g_p10 kfac eps_p10 markdown_p10 g_peak g_peak_eur g_peak_rel eps_peak eps_peak_eur eps_peak_rel
sort year
format share_atmin kaitz p10-markdown_p10 g_peak g_peak_rel eps_peak eps_peak_rel %9.4f
format rmw_hour g_peak_eur eps_peak_eur %9.2f
list year rmw_hour kappa p50 g_peak g_peak_rel eps_peak eps_peak_eur, noobs sep(0) abbreviate(13)
export delimited using "$tables/$pay/F2_years.csv", datafmt replace

* --- Year x percentile ---
bm_pct econ "`bin_file'" "`yr_file'" `bw' "`pcts'"
quietly merge m:1 year using "`mw_file'", keepusing(lrmw) keep(master match) nogen
gen double wage = exp(x + lrmw) / `hft'
label var wage "Real hourly wage there (euros of `pbase')"
drop econ lrmw markdown
order year pct x wage g G kappa eps
sort year pct
format x g G kappa eps %9.4f
format wage %9.2f
export delimited using "$tables/$pay/F2_percentiles.csv", datafmt replace

* --- The master, for the pay measure of figpay: the economy only ---
if "$economy_only" == "1" {
    di as text "economy_only = 1 (SETTINGS' figpay): F2 stops after the economy's figure and tables"
    log close
    exit
}

* ------------------------------------------------------------------------------
* F2.3 THE DENSITY AND THE ELASTICITY OF EACH SECTOR AND OF EACH REGION
* ------------------------------------------------------------------------------
* Figures, for the sectors and for the regions: the density of pay (g) and the BM
*   elasticity along the pay distribution (eps), a panel per unit, one line per year.
*   Caption notes: workers aged 18-64, by their firm's sector (13 groups) or by the NUTS
*   II region of their establishment (seven regions; the Azores have no workers in the
*   data in 2023 and 2024). w: log real total hourly wage (2015 euros), labelled in
*   euros an hour; g(w): kernel density of w (Epanechnikov, bandwidth 0.05); eps(w) = 2
*   kappa g(w) / (1 + kappa G(w)), kappa from the unit's own flows in the year. All panels
*   on the same axes. One line per year, orange (2011) through grey to blue (2024).
capture mkdir "$graphs/$pay/grids"                   // the grids have a folder of their own
foreach u in sector region {
    local U = cond("`u'" == "sector", "sectors", "regions")
    capture confirm file "$auxdata/$pay/F1_`u'_bins.dta"
    if _rc {
        di as error "$auxdata/$pay/F1_`u'_bins.dta not found: run F1_sample.do first"
        exit 601
    }
    tempfile bins_r
    bm_realbins `u' "$auxdata/$pay/F1_`u'_bins.dta" "`mw_file'" `bstep' "`bins_r'"
    bm_curves `u' "`bins_r'" "$auxdata/$pay/F1_`u'_years.dta" `bw' `gstep'
    if "`u'" == "sector" bm_slabel
    else bm_rlabel region
    sort `u' year x
    bm_plot_years `u' g, cols(3) ytitle("g(w)") xtitle("`xlab'") file("$graphs/$pay/grids/F2_`U'_density.pdf")
    bm_plot_years `u' eps, cols(3) ytitle("ε(w)") xtitle("`xlab'") file("$graphs/$pay/grids/F2_`U'_eps.pdf")
}

log close
