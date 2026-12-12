* ==============================================================================
* MASTER: THE MINIMUM WAGE, THE COMPRESSION OF PAY AND THE BM ELASTICITY (F CHAIN)
* ==============================================================================
* Runs the F chain: six do-files, each numbered by its stage, with its outputs (logs/,
*   tables/, graphs/, auxiliary datasets/) under the same number. The chain produces what
*   the thesis shows, section by section, and nothing else.
*
*   F0_data.do          DATA. The raw data, from the start only the worker-years with base
*                       pay and at least hmin normal hours a month (hmin_pt for the
*                       part-timers), with only the variables and the years the chain
*                       uses, saved for the later files; and the descriptive figure of
*                       every year of the file (the minimum wage, the share at the
*                       minimum, the Kaitz index)
*   F1_sample.do        DATA. The cleaning: the flows behind kappa (of the workers aged up
*                       to kagemax); the hourly wage of the pay measure in force; the
*                       sample restrictions (sectors, ages); the labour markets and
*                       their pay bins
*   F2_bm_objects.do    DATA. The density of pay and the BM elasticity along the pay
*                       distribution, every year: of the whole economy, with tables; of
*                       each sector and of each region, the two parts of the labour
*                       markets (appendix grids)
*   F3_design.do        METHODOLOGY AND RESULTS. The effective-minimum regressions of Lee
*                       (1999) and Autor, Manning and Smith (2016) on the labour markets
*                       (regions within sectors): each percentile of a market's pay,
*                       against a reference percentile of the same market and year (ref,
*                       the 75th), on the minimum wage against that percentile, with
*                       market and year effects and market-specific trends (OLS); the
*                       effects by percentile; the
*                       last year's pay with the real minimum of the base year (the
*                       counterfactual) and its elasticity; the bootstrap over the markets
*                       (the band of the counterfactual, the intervals of the table);
*                       the elasticity faced by the average worker's employer and the
*                       minimum's share of its growth (the decomposition)
*   F4_robustness.do    ROBUSTNESS. The main design with one thing changed at a time:
*                       kappa from every job-to-job move; the other specifications of the
*                       regressions (year effects only; without the markets' trends; the
*                       split-sample IV; 2SLS); the
*                       other reference percentiles (refs_r: the median, the 90th; refs_n:
*                       the 70th and the 80th, next to the main one); the
*                       other definition of the markets (market_r: skill cells within
*                       sectors). One table, the effects by percentile, two grids of
*                       figures; and the out-of-sample test of the main design
*   F5_employment.do    RESULTS, EMPLOYMENT. The employment effects of the rises (Cengiz,
*                       Dube, Lindner and Zipperer 2019) on the same markets: the change
*                       of the jobs in each band of pay around the new minimum and of all
*                       jobs, and how the change of all jobs varies with the market's
*                       elasticity (its own kappa) in the year before the rise
*   F_programs.do       routines shared by the do-files (run by each of them, not by this
*                       master): among them the steps of the design, which F3 and F4 both
*                       run
*   scheme-thesis.scheme  the look of every figure (the house style: frame, ticks inside,
*                       no grid, text in points), set in SETTINGS, with gsize-9-pt.style and
*                       linewidth-halfpt.style and the colours (SETTINGS). Figures are drawn
*                       at print size (the width of the page's text, 6.3 inches, or 5
*                       for a single panel) without titles or notes (each figure's
*                       caption is written as a comment where it is drawn), saved as PDFs
*                       in Times New Roman, to be placed in the thesis without scaling
*
* Rebuilt on 2 December 2026 around the percentile (effective-minimum) design, which
*   became the main one. The chain before it (the design on the shares of the pay bins
*   and markets' exposure, with its robustness tests and Oliveira's method; the percentile
*   design as F3.5) is in Thesis/_old/F_chain_2026-12-02_before_percentile_main; earlier
*   ones in the other folders of _old.
* Dependencies: F1 needs F0; F2 and F3 need F1 (F3 takes its y axes from F2 when it has
*   run); F4 needs F1 and F3; F5 needs F1. Once the files before it have run, each do-file
*   runs on its own (after the SETTINGS block), and so does each of its parts.
* The main design: the total hourly wage (pay = rganho), markets of NUTS II regions
*   within sectors (market = region_sector), the 75th percentile as the reference (ref),
*   market and year effects and market-specific linear trends (trends = 1) by OLS,
*   2011-2024 with 2013 the base year. The base hourly
*   wage (figpay) only gets the economy's figure of F2 (an appendix figure).
* The outputs of F3, F4 and F5 are in the folder of the pay measure and of the markets
*   (<pay>/<market>) of tables/, graphs/ and auxiliary datasets/; those of F1 and F2 in
*   <pay>.
* All folders, the data file and the settings shared by the do-files are set in the
*   SETTINGS block below, as globals: the do-files contain no paths. Run the SETTINGS
*   block once per Stata session before running any do-file, or any part of one, on its
*   own; the do-files stop with a message if it hasn't been run. Stops at the first error.

set more off

* ==============================================================================
* SETTINGS
* ==============================================================================
* --- Folders and data ---
global dofiles  "/path/to/this/folder"   // this folder: the do-files
global datasets "$dofiles/datasets"              // raw data
global data     "$datasets/QP.dta"               // the data used
global logs     "$dofiles/logs"                  // one log per do-file
global auxdata  "$dofiles/auxiliary datasets"    // intermediate .dta files
global tables   "$dofiles/tables"                // output tables (CSV)
global graphs   "$dofiles/graphs"                // output plots (PDF)
* The auxiliary datasets take a few GB of microdata (F0_data.dta, a F1_sample.dta per pay
*   measure); in a OneDrive folder, syncing can hold a file while Stata saves it. To keep
*   them out of OneDrive, use a local folder instead, e.g.:
* global auxdata  "/path/to/a/local/folder"
capture mkdir "$logs"
capture mkdir "$auxdata"
capture mkdir "$tables"
capture mkdir "$graphs"
cd "$dofiles"

* --- Figures: the scheme scheme-thesis.scheme (in this folder), the sizes and the colours
*     of the house style (Stata RGB). Every figure is saved as a PDF with Times New Roman
*     embedded (bm_export), the same from the Stata window and in batch; the Graph window
*     shows them in its own font. Each colour has one meaning in every figure: the ramp is
*     time, dark red the minimum wage, black and greys the estimates that are not years ---
set scheme thesis
global fig_w    6.3              // the width of the figures with several panels, inches: the text width of the thesis page (A4, margins of 2.5 cm)
global fig_ws   5.0              // the width of the figures of a single panel
global c_ramp   "217 120 20 / 186 186 186 / 33 102 172"   // the years: orange (y0) through grey to blue (y1), colours separated by /; a year has its colour of this ramp in every figure (bm_ycol), the counterfactual of y1 that year's colour, dashed
global c_min    "150 30 30"      // the minimum wage: its effect (shaded, a tint), the line of the new minimum
global c_ink    "0 0 0"          // text, frames, the main estimate
global c_dark   "77 77 77"       // a second series, notes inside a plot
global c_mid    "140 140 140"    // a third series, outlines, zero lines
global c_light  "208 208 208"    // bars
global c_pale   "235 235 235"    // a shaded period (the Troika program in the descriptive figure)
global c_s1     "190 190 190"    // the specifications of the regressions, from the one with fewest controls ...
global c_s2     "120 120 120"    //   ...
global c_s3     "0 0 0"          //   ... to the main one

* --- The analysis: change the settings here, once ---
global y0       2011      // the first year of the analysis: 2011-2013 are the freeze of the minimum wage at 485 euros, the rises resume in October 2014; the year before it is kept for the moves into it (kappa)
global ybase    2013      // F3: the base year of the design, the last year of the freeze: the counterfactual keeps the minimum at its real value of this year
global y1       2024      // the last year
global pbase    2015      // real pay in prices of this year
global hft      173       // hours a month of a full-timer (the hourly minimum: the monthly minimum / hft)
global hmin     120       // F0 keeps, as it reads the data, only the worker-years with base pay and at least hmin normal hours a month ...
global hmin_pt  60        //   ... or hmin_pt for the part-timers (reg_dur = 2): Oliveira's (2023) rule; there is no floor on pay and no trimming of outliers
global agemin   18        // the worker-years of the analysis: ages agemin-agemax (Oliveira's) and sectors 1-25, F1 ...
global agemax   64
global kagemax  55        //   ... of which only those aged up to kagemax give the moves and the exits behind kappa (so that retirement does not drive the exits)
global bstep    0.001     // pay binned to this width, log points
global bw       0.05      // kernel bandwidth of the pay densities, log points
global gstep    0.005     // the grid of every curve, log points
global floor_lo -0.0055   // the minimum's bin, log points from the minimum: 0.9945-1.0455 times it
global floor_hi 0.0445    //   (Oliveira's 2023 minimum bin; bm_floor)
global nmin     500       // F3, F4, F5: the regressions keep the markets with at least this many worker-years in every year from y0 to y1 (a balanced panel)

* --- The main design (F3; F5 runs on the same markets) ---
global pay      "rganho"          // the pay measure: rganho, the total hourly wage of the thesis (earnings, rganho: base pay, regular payments and overtime pay, without the irregular payments; over normal plus overtime hours)
global figpay   "base"            // this measure only gets the economy's figure of F2 (base: base pay over normal hours, the pay the minimum binds on)
global market   "region_sector"   // the labour markets: NUTS II region x sector (13 groups of the two-digit codes)
global ref      75                // the reference percentile: each percentile of a market's pay and the minimum wage are measured against this percentile of the same market and year
global trends   1                 // 1: the regressions have a linear trend for each market besides the market and year effects (Autor, Manning and Smith's); 0: market and year effects only
global boot     1000              // F3.4: the draws of the bootstrap over the markets (the band of the counterfactual, the intervals of the table; 0: none; about half a second a draw)
global boot_seed 20261202         //   ... and its seed
global paylab_rganho "Total real hourly wage"     // the figures' pay axis, by measure, followed by the axis's unit
global paylab_base   "Base real hourly wage"

* --- The robustness tests (F4), each changing one thing in the main design ---
global refs_r   "50 90"           // the other reference percentiles
global refs_n   "70 80"           // F4 only: the reference percentiles next to the main one (its table and its grid of the tests; the figures of the effects, F3's and F4's, keep refs_r)
global market_r "cell_sector"     // the other definition of the markets: skill cell (education x gender x age, 18 cells) x sector

foreach v in pay figpay {
    if !inlist("${`v'}", "rganho", "base") {
        di as error `"`v': "${`v'}" is not one of rganho, base"'
        exit 198
    }
}
foreach v in market market_r {
    if !inlist("${`v'}", "region_sector", "cell_sector", "region_sector_qual") {
        di as error `"`v': "${`v'}" is not one of region_sector, cell_sector, region_sector_qual"'
        exit 198
    }
}
foreach v in $ref $refs_r $refs_n {
    capture confirm integer number `v'
    if _rc | !inrange(0`v', 10, 95) {
        di as error "ref, refs_r, refs_n: `v' is not a whole percentile from 10 to 95"
        exit 198
    }
}

* ==============================================================================
* RUN
* ==============================================================================
global economy_only 0
do "$dofiles/F0_data.do"
do "$dofiles/F1_sample.do"
do "$dofiles/F2_bm_objects.do"
do "$dofiles/F3_design.do"
do "$dofiles/F4_robustness.do"
do "$dofiles/F5_employment.do"
* --- the base hourly wage: the economy's figure of F2 only (an appendix figure) ---
local main $pay
global pay "$figpay"
global economy_only 1
do "$dofiles/F1_sample.do"
do "$dofiles/F2_bm_objects.do"
global economy_only 0
global pay "`main'"
