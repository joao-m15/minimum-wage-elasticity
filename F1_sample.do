* ==============================================================================
* F1. THE SAMPLE: THE HOURLY WAGE, THE RESTRICTIONS, THE FLOWS AND THE LABOUR MARKETS
* ==============================================================================
* Stage:    1. Cleaning
* Purpose:  from F0's data and for the pay measure in force (SETTINGS: pay), measures the
*           flows behind kappa, builds the hourly wage, applies the sample restrictions
*           (sectors, ages), codes the labour markets, and saves the clean
*           worker-years, the pay bins and the yearly flows of the whole economy, of the
*           sectors and of the regions, and the pay bins of each market of the main
*           definition (SETTINGS: market) and of F4's other one (market_r).
* Inputs:   auxiliary datasets/F0_data.dta (F0)
* Outputs:  in the pay measure's folders (auxiliary datasets/<pay>, tables/<pay>):
*           F1_sample.dta, F1_minimum_wage.dta, F1_economy_bins.dta, F1_economy_years.dta,
*           F1_minimum_pay.dta (the pay of the workers on the minimum, by year);
*           F1_sector_bins.dta, F1_sector_years.dta, F1_region_bins.dta, F1_region_years.dta;
*           for each definition of the markets, <market>/F1_bins.dta, F1_years.dta,
*           F1_markets.dta; tables/<pay>/F1_counts.csv, F1_minimum_pay.csv
* Used by:  F2 (the economy's, the sectors' and the regions' files), F3 and F4 (the
*           markets' files), F5 (the clean worker-years and the main markets' files)
* ------------------------------------------------------------------------------
* DETAILS
* ------------------------------------------------------------------------------
*   F1.1 the minimum wage and the price index by year
*        -> F1_minimum_wage.dta
*   F1.2 the cleaning. On every worker-year of F0's data (every sector and age): the
*        job-to-job moves and the exits; the hourly wage. Then the BM worker-years:
*        sectors 1-25; the mass moves; the moves up the pay ladder; ages agemin-agemax,
*        pay, education and gender known; the codes of the labour markets
*        -> F1_sample.dta
*   F1.3 the whole economy, the sectors, the regions and each definition of the labour
*        markets: pay bins and yearly flows (kappa)
*        -> F1_economy_bins.dta, F1_economy_years.dta, F1_minimum_pay.dta; F1_sector_*,
*           F1_region_* (bins, years); <market>/F1_bins.dta, F1_years.dta (the markets
*           pooled), F1_markets.dta; tables/<pay>/F1_counts.csv, F1_minimum_pay.csv
*   Each part runs on its own after the header: F1.1 and F1.2 read F0's file, F1.3 reads
*   F1.2's. With economy_only = 1 (the master sets it for the pay measure of figpay, which
*   only gets the economy's figure of F2), F1.3 stops after the economy's files.
*
* --- Pay ---
* F0's data hold only the worker-years with base pay and at least hmin (120) normal hours
*   in the month, hmin_pt (60) for the part-timers (SETTINGS): Oliveira's (2023) rule.
*   There is no floor on pay and no worker-year is left out as an outlier.
* The hourly wage (thw, bm_wage), by pay measure (SETTINGS: pay):
*   rganho   earnings, rganho (base pay, regular payments and overtime pay; without the
*            irregular payments), over total hours: the total hourly wage of the thesis
*   base     base pay (rbase) over normal hours (hnormais): the pay the minimum binds on
* The workers on the minimum (onmw): hourly base pay in the minimum's bin, whatever the pay
*   measure. F1_minimum_pay.dta gives, by year, percentiles of their pay in the measure in
*   force (x): in total pay they sit above the minimum (supplements on top of base pay).
* The pay of the analysis: the log real hourly wage (lrthw), thw over the price index
*   (inflation), in prices of pbase. For the BM objects it is measured against the hourly
*   minimum of a full-timer (the monthly minimum over hft hours): x = ln(thw x hft) - ln
*   (monthly minimum), binned to bstep log points, so a worker paid the minimum sits at 0;
*   F2 and F3 turn x into real pay by adding the year's log real minimum (lrmw, F1.1).
*
* --- Sample ---
* The file has one row per worker and year. Kept: the years y0 - 1 to y1 (F0; the BM
*   objects and the design use y0 to y1, the year before only gives the moves into y0)
*   and the floor on hours (F0); then sectors 1-25 of sect_comp4 (the others, public
*   administration, education, health and social work and the like, mostly have tabulated
*   pay); ages agemin-agemax (18-64, Oliveira's), with pay, education and gender known.
*   Only the worker-years aged up to kagemax (55) give the moves and the exits behind
*   kappa, so that retirement does not drive the exits.
*
* --- Flows and kappa (F_programs.do argues the rules) ---
* On every worker-year of F0's data, every sector and age: j2j, the worker is at another
*   firm in t + 1; exit_qp, the worker is not in F0's data in t + 1. Then, among the
*   worker-years of sectors 1-25: the mass moves (a block of workers changing firm ID
*   together, bm_mass) become stays; each remaining move is up (ee_up) when the worker's
*   rank in the pay distribution of t + 1 at the new job is above her rank in that of t
*   at the old job (ranks over all worker-years of sectors 1-25 with pay, every age), a
*   move between two jobs in the minimum's bin not up; the moves to jobs outside sectors
*   1-25 or without pay have no known direction. kappa (bm_years): from the moves up and
*   the exits of the worker-years aged agemin to kagemax, aligned on the year the moves
*   end in, so y0's comes from the moves from y0 - 1 to y0.
* Saved beside it (kappa_pay; no do-file uses it): a move is up (ee_up_pay) when the
*   worker's real pay at the new job in t + 1 is above her real pay at the old job in t,
*   whatever the two jobs' ranks; everything else as above. F4's test of kappa takes
*   every job-to-job move instead (p_ee over p_en, both in the yearly files).
*
* --- The labour markets ---
*   sector    the sector, 13 groups of sect_comp4 (bm_sgroup)
*   region    the NUTS II region of the establishment (nut2_est; the few worker-years
*             outside the seven regions are in no market by region). The Azores have no
*             worker-years in 2023 and 2024.
*   cell      skill cell: education (educ3, from hab_comp3: 1 basic education or less,
*             codes 1-4; 2 secondary or post-secondary, 5 and 6; 3 higher education, 7-10)
*             x gender x age (18-29, 30-44, 45 and older), 18 cells (bm_codes)
*   qual      the qualification tier, from QP's qualification level (nqual1): 1 highly
*             qualified (levels 1-4), 2 qualified (level 5), 3 low-qualified (levels 6-7);
*             trainees and apprentices (level 8) and the worker-years without a level are
*             in no tier, so in no market by qualification.
*   The definitions: region_sector = 100 x region + sector (the main one);
*   cell_sector = 100 x cell + sector (F4's other one);
*   region_sector_qual = 10 x (100 x region + sector) + qual. For each one asked for
*   (SETTINGS: market, market_r), its folder holds the pay bins of every market and year
*   (F1_bins.dta: mkt, year, x, n), the flows and kappa of the worker-years in its
*   markets, pooled (F1_years.dta: kappa, and kappa_pay), and the list of the markets with
*   their parts and names (F1_markets.dta).

clear all
set more off
version 17.0

* --- Folders, data and settings: set in the SETTINGS block of 00_Master.do ---
if "$dofiles" == "" | "$logs" == "" | "$auxdata" == "" | "$tables" == "" | "$y0" == "" | "$kagemax" == "" | "$market" == "" {
    di as error "Folders or settings not set: run the SETTINGS block at the top of 00_Master.do first"
    exit 198
}
if !inlist("$pay", "rganho", "base") {
    di as error `"pay (SETTINGS) must be rganho or base, not "$pay""'
    exit 198
}
foreach d in logs auxdata tables {
    capture mkdir "${`d'}/$pay"
}
capture log close
log using "$logs/$pay/F1_sample.log", replace text

local in_file  "$auxdata/F0_data.dta"                 // input: from F0
local mw_file  "$auxdata/$pay/F1_minimum_wage.dta"    // F1.1 output: the minimum and the price index by year
local out_file "$auxdata/$pay/F1_sample.dta"          // F1.2 output: the clean worker-years
local y0       $y0                                    // the first and the last year of the analysis
local y1       $y1
local pbase    $pbase                                 // real pay in prices of this year
local hft      $hft                                   // hours a month of a full-timer
local agemin   $agemin                                // youngest and oldest age kept
local agemax   $agemax
local kagemax  $kagemax                               // the oldest age whose moves and exits count for kappa
local bstep    $bstep                                 // pay binned to this width (log points)
local regions  "11, 15, 16, 17, 18, 20, 30"           // the codes of the seven NUTS II regions
local mlist "$market $market_r"                        // the definitions of the markets built: the main one and F4's other one
local mlist : list uniq mlist
local p_cell_sector        "cell sector"              // the parts of each definition of the markets
local p_region_sector_qual "region sector qual"
local p_region_sector      "region sector"
local only = "$economy_only" == "1"                   // the economy's files only (the pay measure of figpay)
local payname = cond("$pay" == "rganho", "total hourly wage", "base hourly wage")
run "$dofiles/F_programs.do"
di as text "Pay measure: $pay (`payname')"
foreach M of local mlist {
    if !inlist("`M'", "cell_sector", "region_sector_qual", "region_sector") {
        di as error `"market, market_r (SETTINGS): "`M'" is not one of region_sector, cell_sector, region_sector_qual"'
        exit 198
    }
}

capture confirm file "`in_file'"
if _rc {
    di as error "`in_file' not found: run F0_data.do first"
    exit 601
}

* ------------------------------------------------------------------------------
* F1.1 THE MINIMUM WAGE AND THE PRICE INDEX BY YEAR
* ------------------------------------------------------------------------------
use year min_wage inflation using "`in_file'", clear
collapse (mean) mw = min_wage inflation, by(year)
sort year
quietly summarize inflation if year == `pbase', meanonly
if r(N) == 0 {
    di as error "pbase (SETTINGS) must be one of the years `=`y0' - 1'-`y1'"
    exit 459
}
local ipb = r(mean)                                     // the price index of pbase
gen double lmw  = ln(mw)
gen double dlmw = lmw - lmw[_n-1]                       // ln MW_t - ln MW_t-1
gen double lrmw = lmw - ln(inflation / `ipb')
label var mw        "Monthly minimum wage (euros, October)"
label var inflation "Price index (2015 = 1)"
label var lmw       "Log monthly minimum wage"
label var dlmw      "Rise from the year before (log points)"
label var lrmw      "Log real monthly minimum wage (euros of `pbase')"
gen double rmw_hour = exp(lrmw) / `hft'
format rmw_hour %9.2f
list year mw dlmw rmw_hour, noobs sep(0)
drop rmw_hour
save "`mw_file'", replace

* ------------------------------------------------------------------------------
* F1.2 THE CLEANING: THE FLOWS, THE HOURLY WAGE, THE RESTRICTIONS, THE MARKETS' CODES
* ------------------------------------------------------------------------------
use "`in_file'", clear
quietly summarize inflation if year == `pbase', meanonly
local ipb = r(mean)                                     // the price index of pbase

* --- The flows, on every worker-year of F0's data (every sector and age) ---
sort w_id year
by w_id: gen byte j2j = (f_id[_n+1] != f_id) if year[_n+1] == year + 1
gen byte exit_qp = missing(j2j) if year < `y1'
label var j2j     "Job-to-job move t -> t+1 (1 = other firm, 0 = same firm)"
label var exit_qp "Not in F0's data in t+1"

* --- The hourly wage, real and against the minimum ---
bm_onmw, hft(`hft')
bm_wage, pay($pay) ipb(`ipb') hft(`hft') bstep(`bstep')
label var thw   "Hourly wage (euros): `payname'"
label var lrthw "Log real `payname' (prices of `pbase')"
label var x     "Pay: log (`payname' x `hft') minus the log monthly minimum wage (binned)"
drop rbase rextra prest_reg prest_irreg rganho hnormais hextra hours reg_dur

* --- The BM worker-years: sectors 1-25, the mass moves, the moves up the ladder, ages ---
quietly keep if inrange(sect_comp4, 1, 25)
bm_mass
bm_floor x
* --- each worker-year's rank in the year's pay distribution (all worker-years of sectors
*     1-25 with pay): the share paid less plus half of those paid the same ---
sort year x
by year: gen long n_y = sum(!missing(x))
by year: replace n_y = n_y[_N]
by year: gen long i_y = _n if !missing(x)               // the worker-years without pay come last
by year x: gen long last = i_y[_N] if !missing(x)
by year x: gen long nr = _N if !missing(x)
gen double rank = (last - nr / 2) / n_y
drop n_y i_y last nr
sort w_id year
by w_id: gen double rank_n    = rank[_n+1]    if j2j == 1 & year[_n+1] == year + 1
by w_id: gen double lrthw_n   = lrthw[_n+1]   if j2j == 1 & year[_n+1] == year + 1
by w_id: gen byte   atfloor_n = atfloor[_n+1] if j2j == 1 & year[_n+1] == year + 1
gen byte ee_kn = j2j == 1 & !missing(rank_n)
gen byte ee_up = ee_kn & rank_n > rank & !(atfloor == 1 & atfloor_n == 1)   // both jobs in the minimum's bin: not up (the pile's midpoint rank moves with its size)
gen byte ee_up_pay = ee_kn & lrthw_n > lrthw & !missing(lrthw)              // up by real pay, whatever the ranks (kappa_pay)
gen byte educ3 = cond(inrange(hab_comp3, 1, 4), 1, cond(inlist(hab_comp3, 5, 6), 2, cond(inrange(hab_comp3, 7, 10), 3, .)))
quietly keep if !missing(x, educ3, age, female) & inrange(age, `agemin', `agemax')
* --- kappa's moves and exits: those of the worker-years aged up to kagemax ---
gen byte kflow = age <= `kagemax'
foreach v in ee_kn ee_up ee_up_pay {
    quietly replace `v' = 0 if !kflow
}
quietly count if ee_kn
local n_kn = r(N)
quietly count if ee_up
di as text "Moves up the pay ladder (by rank): " %4.1f 100 * r(N) / `n_kn' "% of the job-to-job moves with a known direction"
quietly count if ee_up_pay
di as text "Moves to a job with higher real pay: " %4.1f 100 * r(N) / `n_kn' "%"

* --- The codes of the labour markets ---
bm_codes
bm_clabel `agemax'
bm_slabel
gen byte region = nut2_est if inlist(nut2_est, `regions')
bm_rlabel region
gen byte qual   = cond(inrange(nqual1, 1, 4), 1, cond(nqual1 == 5, 2, cond(inlist(nqual1, 6, 7), 3, .)))
bm_qlabel qual
label define educ3_lbl 1 "Basic education or less" 2 "Secondary or post-secondary" 3 "Higher education", replace
label values educ3 educ3_lbl
label var educ3  "Education (from hab_comp3)"
label var cell   "Skill cell: education x gender x age"
label var sector "Sector (13 groups of sect_comp4)"
label var region "NUTS II region of the establishment"
label var qual   "Qualification tier (from nqual1)"
gen long m_cell_sector        = cell * 100 + sector
gen long m_region_sector_qual = (region * 100 + sector) * 10 + qual
gen long m_region_sector      = region * 100 + sector
label var m_cell_sector        "Market: skill cell x sector (100 x cell + sector)"
label var m_region_sector_qual "Market: region x sector x qualification"
label var m_region_sector      "Market: region x sector (100 x region + sector)"
gen byte econ = 1
gen byte out  = (!missing(j2j) | exit_qp == 1) & kflow
gen byte ee   = j2j == 1 & kflow
gen byte en   = exit_qp == 1 & kflow
label var econ      "The whole economy"
label var atfloor   "Pay in the minimum's bin (0.9945-1.0455 times the minimum)"
label var out       "The outcome in t+1 is observed (ages up to `kagemax': kappa's worker-years)"
label var ee        "Job-to-job move t -> t+1 (mass moves are stays; ages up to `kagemax')"
label var ee_kn     "Job-to-job move with a known direction"
label var ee_up     "Job-to-job move up the pay ladder (by pay rank)"
label var ee_up_pay "Job-to-job move to a job with higher real pay"
label var en        "Exit from QP t -> t+1 (ages up to `kagemax')"
keep year w_id f_id thw lrthw x atfloor onmw female age hab_comp3 educ3 nqual1 qual cell sector region econ out ee ee_kn ee_up ee_up_pay en ///
    m_cell_sector m_region_sector_qual m_region_sector
order year w_id f_id thw lrthw x atfloor onmw female age hab_comp3 educ3 nqual1 qual cell sector region
quietly compress
sort w_id year
label data "F1: clean worker-years ($pay; sectors 1-25, ages `agemin'-`agemax'), `=`y0' - 1'-`y1'"
save "`out_file'", replace

* ------------------------------------------------------------------------------
* F1.3 THE ECONOMY AND EACH DEFINITION OF THE MARKETS: PAY BINS, FLOWS AND KAPPA
* ------------------------------------------------------------------------------
capture confirm file "`out_file'"
if _rc {
    di as error "`out_file' not found: run F1.2 first"
    exit 601
}
* --- f1_years u file: the flows and kappa of the worker-years in memory by unit u and
*     year, saved to file: kappa from the moves up the pay ladder (bm_years, up(ee_up)),
*     and kappa_pay, from the moves to a job with higher real pay (up(ee_up_pay)) ---
capture program drop f1_years
program define f1_years
    args u file
    tempfile K
    preserve
        quietly bm_years `u', up(ee_up_pay)
        rename (kappa share_up) (kappa_pay share_up_pay)
        keep `u' year kappa_pay share_up_pay
        quietly save "`K'"
    restore
    quietly bm_years `u', up(ee_up)
    quietly merge 1:1 `u' year using "`K'", nogen
    quietly keep if year >= $y0
    label var kappa_pay    "BM kappa from the moves to a job with higher real pay"
    label var share_up_pay "Share of the job-to-job moves t-1 -> t with a known direction that raise real pay"
    sort `u' year
    quietly save "`file'", replace
end

use "`out_file'", clear
* --- The counts quoted in the text: the worker-years, workers and firms of the analysis
*     (F1_counts.csv) ---
preserve
    quietly keep if inrange(year, `y0', `y1')
    keep w_id f_id
    local n_wy = _N
    bysort w_id: gen byte first = _n == 1
    quietly count if first
    local n_w = r(N)
    drop first
    bysort f_id: gen byte first = _n == 1
    quietly count if first
    local n_f = r(N)
    clear
    quietly set obs 3
    gen str60 item = ""
    gen double n = .
    quietly replace item = "Worker-years, `y0'-`y1'" in 1
    quietly replace item = "Workers, `y0'-`y1'" in 2
    quietly replace item = "Firms, `y0'-`y1'" in 3
    quietly replace n = `n_wy' in 1
    quietly replace n = `n_w' in 2
    quietly replace n = `n_f' in 3
    format n %12.0fc
    list, noobs sep(0)
    export delimited using "$tables/$pay/F1_counts.csv", datafmt replace
restore
* --- The whole economy ---
preserve
    f1_years econ "$auxdata/$pay/F1_economy_years.dta"
    use "$auxdata/$pay/F1_economy_years.dta", clear
    bm_elabel
    label data "F1: the whole economy by year: the share at the minimum, the flows and kappa"
    quietly save "$auxdata/$pay/F1_economy_years.dta", replace
    format share_atmin p_ee p_en share_up kappa share_up_pay kappa_pay %6.3f
    list year n_wy share_atmin p_ee p_en share_up kappa share_up_pay kappa_pay, noobs sep(0) abbreviate(12)
restore
preserve
    quietly keep if year >= `y0'
    contract econ year x, freq(n)
    sort econ year x
    bm_elabel
    label var x "Pay: log (`payname' x `hft') minus the log monthly minimum wage (binned)"
    label var n "Worker-years"
    label data "F1: the whole economy's pay bins by year"
    quietly save "$auxdata/$pay/F1_economy_bins.dta", replace
restore
* --- The pay of the workers on the minimum (hourly base pay in the minimum's bin), by year ---
preserve
    quietly keep if onmw == 1 & !missing(x) & year >= `y0'
    collapse (count) n = x (p25) p25 = x (p50) p50 = x (p75) p75 = x (p90) p90 = x, by(year)
    label var n   "Worker-years on the minimum (hourly base pay in the minimum's bin)"
    label var p25 "Their pay (x, log points from the minimum): 25th percentile"
    label var p50 "Their pay: median"
    label var p75 "Their pay: 75th percentile"
    label var p90 "Their pay: 90th percentile"
    label data "F1: the pay (`payname') of the workers on the minimum, by year"
    quietly save "$auxdata/$pay/F1_minimum_pay.dta", replace
    * the same as multiples of the hourly minimum (F1_minimum_pay.csv)
    foreach v in p25 p50 p75 p90 {
        quietly replace `v' = exp(`v')
    }
    label var p25 "Their pay as a multiple of the minimum: 25th percentile"
    format p25 p50 p75 p90 %6.3f
    list, noobs sep(0)
    export delimited using "$tables/$pay/F1_minimum_pay.csv", datafmt replace
restore
if `only' {
    di as text "economy_only = 1 (SETTINGS' figpay): F1 stops after the economy's files"
    log close
    exit
}

* --- The sectors and the regions (F2's grids) ---
foreach u in sector region {
    preserve
        quietly keep if !missing(`u')
        f1_years `u' "$auxdata/$pay/F1_`u'_years.dta"
    restore
    preserve
        quietly keep if !missing(`u') & year >= `y0'
        contract `u' year x, freq(n)
        sort `u' year x
        label var x "Pay: log (`payname' x `hft') minus the log monthly minimum wage (binned)"
        label var n "Worker-years"
        label data "F1: the pay bins by `u' and year"
        quietly save "$auxdata/$pay/F1_`u'_bins.dta", replace
    restore
}

* --- Each definition of the labour markets ---
foreach M of local mlist {
    capture mkdir "$auxdata/$pay/`M'"
    * the flows and kappa of the worker-years in its markets, pooled
    preserve
        quietly keep if !missing(m_`M')
        f1_years econ "$auxdata/$pay/`M'/F1_years.dta"
    restore
    * the pay bins of each market and year
    preserve
        quietly keep if !missing(m_`M') & year >= `y0'
        rename m_`M' mkt
        contract mkt year x, freq(n)
        sort mkt year x
        label var mkt "Market (`M')"
        label var x   "Pay: log (`payname' x `hft') minus the log monthly minimum wage (binned)"
        label var n   "Worker-years"
        label data "F1: the pay bins of each market (`M') and year"
        quietly save "$auxdata/$pay/`M'/F1_bins.dta", replace
    restore
    * the markets, their parts and their names
    preserve
        quietly keep if !missing(m_`M') & year >= `y0'
        gen long n = 1
        collapse (sum) n, by(m_`M' `p_`M'')
        rename m_`M' mkt
        quietly gen str244 name = ""
        foreach p of local p_`M' {
            decode `p', gen(part)
            quietly replace name = name + cond(name == "", "", ", ") + part
            drop part
        }
        label var mkt  "Market (`M')"
        label var name "The market"
        label var n    "Worker-years, `y0'-`y1'"
        sort mkt
        label data "F1: the markets (`M')"
        quietly save "$auxdata/$pay/`M'/F1_markets.dta", replace
        quietly count
        local nm = r(N)
        quietly summarize n, meanonly
        di as text "`M': " `nm' " markets, " %12.0fc r(sum) " worker-years in `y0'-`y1'"
    restore
}

log close
