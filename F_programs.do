* ==============================================================================
* F_programs.do: ROUTINES SHARED BY THE F CHAIN
* ==============================================================================
* Stage:    shared routines (not a step of the chain)
* Purpose:  defines the Mata functions and programs of the F chain: the codes of the
*           labour markets (bm_codes, bm_sgroup) and their labels, the mass moves
*           (bm_mass), the minimum's bin (bm_floor), the yearly flows and kappa
*           (bm_years, bm_kappa), the hourly wage (bm_onmw, bm_wage), the
*           measures from the pay bins (bm_q, bm_realbins, bm_g, bm_p10, bm_pct,
*           bm_curves), the steps of the design (f3_scale, f3_points, f3_pctdata,
*           f3_split, f3_pctreg, f3_pctcf, f3_scen, f3_average: run by F3 for the main
*           design and by F4 for each robustness test), and the figures (bm_plot_econ, the whole economy;
*           bm_plot_years, a panel per unit; their axes, bm_euroaxis, bm_top, bm_nice;
*           the legends, bm_strip; bm_export).
* Inputs:   none (reads and writes nothing)
* Outputs:  none
* Used by:  F0 to F5 run it first (run "$dofiles/F_programs.do");
*           00_Master.do does not run it on its own. The settings it reads are globals of
*           00_Master.do's SETTINGS.
* ------------------------------------------------------------------------------
* DETAILS
* ------------------------------------------------------------------------------
* A unit is a labour market: the whole economy (econ = 1) or a market of one of the
*   definitions of 00_Master.do (mkt). Every program takes the unit's variable name (u)
*   and works the same way for all of them.
*
* --- Files the programs read ---
* bins:  one row per unit, year and pay bin: x (pay minus the minimum, log points,
*        binned) and n (worker-years)
* years: one row per unit and year: n_wy, n_out, n_ee, n_en, share_atmin, p_ee, p_en,
*        kappa (bm_years)
*
* --- Measures ---
* Pay: the hourly wage of the pay measure in force (F1; SETTINGS: pay), measured against
*   the hourly minimum of a full-timer (the monthly minimum over hft hours, SETTINGS): x =
*   ln(hourly wage x hft) - ln(monthly minimum), so a worker paid the minimum sits at 0.
* kappa: Burdett-Mortensen lambda / delta, from the year's flows: r = (1 + kappa)
*   ln(1 + kappa) / kappa - 1, solved by bisection (bm_kappa). The rules (F1 applies them):
*   - firm-ID changes are not job-to-job moves: a block of workers moving together from
*     one firm to another (mass moves: mergers, reorganisations; bm_mass) stays in its
*     job;
*   - only the job-to-job moves up the pay ladder count, by pay rank: the worker's rank
*     in the economy-wide pay distribution of year t+1 at the new job is above the rank
*     in that of year t at the old job, and a move between two jobs at the minimum (pay
*     in the floor bin, bm_floor, in both years) is not up. As in BM with exogenous
*     reallocation, the other moves are added to the exits:
*       r = p_ee share_up / (p_en + p_ee (1 - share_up))
*     p_ee = job-to-job moves, p_en = exits from QP, both as shares of the worker-years
*     with the outcome in t+1 observed; share_up = the share up among the moves with a
*     known direction (the new job in the BM sectors, with pay), applied to all moves.
*     Ranks net out the drift of all pay in the year (inflation, real growth, the
*     minimum's rise), so a move between two minimum-wage jobs is not up because the
*     floor rose, and kappa is not tied to the minimum by construction;
*   - kappa aligned on the year the moves end in: the kappa of year t comes from the
*     moves from year t-1 to year t (bm_years). QP is an October snapshot and the minimum
*     rises in January, so the moves from October t-1 to October t are the ones made
*     across year t's rise, and they end in the year-t pay distribution they are paired
*     with. The first year of the data in memory has no moves into it, so no kappa.
* G: the share of the unit-year's worker-years paid less, plus half of those paid the
*   same; at the p-th percentile, G = p / 100.
* g: kernel density of pay (Epanechnikov, as Stata's kdensity), summed over the bins
*   within the kernel's reach.
* eps = 2 kappa g / (1 + kappa G), the BM labour supply elasticity to the firm; the
*   markdown is 1 / (1 + eps), the share of the marginal product the worker does not get.

* ------------------------------------------------------------------------------
* MATA
* ------------------------------------------------------------------------------
* bm_kappa(r): kappa from r = EE / EN.
* bm_kappa_rows(r, k): bm_kappa on every row of variable r, into variable k.
* bm_quant(B, p): B has rows of unit, year, x, n, sorted by unit, year and x. For each
*   unit-year, the lowest x where the cumulative share of n reaches each of p
*   (increasing). Returns rows of unit, year and the quantiles.
* bm_gkde(B, h, step): B has rows of unit, year, x, n, lo, hi, sorted by unit, year and
*   x. For each unit-year, at lo, lo + step, ..., up to hi: the density of x (bandwidth
*   h) and G. Returns rows of unit, year, the point, the density and G.
* bm_gat(B, P, h): the density (bandwidth h) of the bins B (unit, year, x, n; sorted by
*   unit, year and x) at the points P (unit, year, point; sorted by unit and year), one
*   per row of P.
capture mata: mata drop bm_kappa() bm_kappa_rows() bm_quant() bm_gkde() bm_gat()
mata:
real scalar bm_kappa(real scalar r)
{
    real scalar lo, hi, mid, i

    if (r >= . | r <= 0) return(.)
    lo = 1e-10
    hi = 1e6
    for (i = 1; i <= 200; i++) {
        mid = (lo + hi) / 2
        if ((1 + mid) * ln(1 + mid) / mid - 1 < r) lo = mid
        else hi = mid
    }
    return((lo + hi) / 2)
}

void bm_kappa_rows(string scalar rvar, string scalar kvar)
{
    real colvector r, k
    real scalar i

    r = st_data(., rvar)
    k = J(rows(r), 1, .)
    for (i = 1; i <= rows(r); i++) k[i] = bm_kappa(r[i])
    st_store(., kvar, k)
}

real matrix bm_quant(real matrix B, real rowvector p)
{
    real matrix info, R
    real colvector x, cw
    real scalar k, i, j, m

    info = panelsetup(B[., 1] :* 10000 :+ B[., 2], 1)
    R = J(rows(info), 2 + cols(p), .)
    for (k = 1; k <= rows(info); k++) {
        x  = B[|info[k, 1], 3 \ info[k, 2], 3|]
        cw = runningsum(B[|info[k, 1], 4 \ info[k, 2], 4|])
        cw = cw :/ cw[rows(cw)]
        m  = rows(x)
        R[k, 1] = B[info[k, 1], 1]
        R[k, 2] = B[info[k, 1], 2]
        i = 1
        for (j = 1; j <= cols(p); j++) {
            while (i < m) {
                if (cw[i] >= p[j]) break
                i++
            }
            R[k, 2 + j] = x[i]
        }
    }
    return(R)
}

real matrix bm_gkde(real matrix B, real scalar h, real scalar step)
{
    real matrix info, R
    real colvector x, w, cw, at, z, d, c
    real scalar k, i, sw, np, r1, m, e, a, b, j, below, tie

    info = panelsetup(B[., 1] :* 10000 :+ B[., 2], 1)
    R = J(0, 5, .)
    e = h * sqrt(5)                                      // the kernel's reach
    for (k = 1; k <= rows(info); k++) {
        r1 = info[k, 1]
        x  = B[|r1, 3 \ info[k, 2], 3|]
        w  = B[|r1, 4 \ info[k, 2], 4|]
        m  = rows(x)
        cw = runningsum(w)
        sw = cw[m]
        np = floor((B[r1, 6] - B[r1, 5]) / step + 1e-9) + 1
        at = B[r1, 5] :+ (0::np - 1) :* step
        d  = J(np, 1, 0)
        c  = J(np, 1, .)
        a = 1                                            // first bin within reach
        b = 0                                            // last bin within reach
        j = 0                                            // last bin below the point
        for (i = 1; i <= np; i++) {
            while (a <= m) {
                if (x[a] > at[i] - e) break
                a++
            }
            while (b < m) {
                if (x[b + 1] >= at[i] + e) break
                b++
            }
            if (b >= a) {
                z = (at[i] :- x[|a \ b|]) :/ h
                d[i] = sum(w[|a \ b|] :* (0.75 :* (1 :- z:^2 :/ 5) :/ sqrt(5))) / (h * sw)
            }
            while (j < m) {
                if (x[j + 1] >= at[i]) break
                j++
            }
            below = 0
            if (j > 0) below = cw[j]
            tie = 0
            if (j < m) {
                if (x[j + 1] == at[i]) tie = w[j + 1]
            }
            c[i] = (below + tie / 2) / sw
        }
        R = R \ (J(np, 1, B[r1, 1]), J(np, 1, B[r1, 2]), at, d, c)
    }
    return(R)
}

real colvector bm_gat(real matrix B, real matrix P, real scalar h)
{
    real matrix ib, ip
    real colvector kb, kp, x, w, z, d
    real scalar j, k, r, sw

    kb = B[., 1] :* 10000 :+ B[., 2]
    kp = P[., 1] :* 10000 :+ P[., 2]
    ib = panelsetup(kb, 1)
    ip = panelsetup(kp, 1)
    d  = J(rows(P), 1, .)
    j  = 1
    for (k = 1; k <= rows(ip); k++) {
        while (j <= rows(ib)) {
            if (kb[ib[j, 1]] >= kp[ip[k, 1]]) break
            j++
        }
        if (j > rows(ib)) break
        if (kb[ib[j, 1]] != kp[ip[k, 1]]) continue
        x  = B[|ib[j, 1], 3 \ ib[j, 2], 3|]
        w  = B[|ib[j, 1], 4 \ ib[j, 2], 4|]
        sw = sum(w)
        for (r = ip[k, 1]; r <= ip[k, 2]; r++) {
            z = (P[r, 3] :- x) :/ h
            d[r] = sum((abs(z) :< sqrt(5)) :* w :* (0.75 :* (1 :- z:^2 :/ 5) :/ sqrt(5))) / (h * sw)
        }
    }
    return(d)
}
end
* ------------------------------------------------------------------------------
* DATA
* ------------------------------------------------------------------------------
* --- bm_codes: from educ3, age, female and sect_comp4 in memory, the skill cell (cell)
*     and the sector (sector, bm_sgroup). Cells: education (educ3, F1: 1 low = basic
*     education or less, up to 9 years of schooling; 2 medium = secondary or
*     post-secondary; 3 high = higher education) x gender x age (18-29, 30-44, 45 and
*     older), numbered education, then gender, then age (1 = low, men, 18-29; 18 = high,
*     women, oldest) ---
capture program drop bm_codes
program define bm_codes
    gen byte cell = (educ3 - 1) * 6 + female * 3 + cond(age < 30, 1, cond(age < 45, 2, 3))
    bm_sgroup
end

* --- bm_sgroup: from sect_comp4 in memory, the sector (sector): 14 groups of sect_comp4;
*     group 1, Agriculture and Fishing (codes 1-2), has no worker-years in the data, so
*     13 sectors in practice ---
capture program drop bm_sgroup
program define bm_sgroup
    quietly recode sect_comp4 (1 2 = 1) (3 10 19 = 2) (4 = 3) (5 = 4) (6 7 = 5) (11 12 = 6) (14/17 = 7) ///
        (8 9 13 18 = 8) (20 = 9) (21 = 10) (22 = 11) (23 = 12) (24 = 13) (25 = 14) (else = .), generate(sector)
end

* --- bm_mass [, n(#) share(#) pairs(file)]: mass moves are not job-to-job moves. On
*     the worker-years in memory (w_id, f_id, year, j2j: all of the BM sectors, before the
*     age restriction, so firm sizes are whole), a job-to-job move from firm A in t to
*     firm B in t+1 is part of a mass move when at least n workers (default 5) move from
*     A to B that year and they make up at least share (default 0.5) of A's worker-years
*     in t or of B's in t+1. That is a merger, takeover, legal reorganisation or
*     spin-off: a block of workers changes firm ID without anyone choosing a new job,
*     and counting it inflates EE and kappa in the year and sector where it happens. The
*     j2j of these worker-years is set to 0 (they stay in their job); exits are
*     unchanged. Only moves to firms in memory can be checked (B in the BM sectors).
*     With pairs(), saves one row per mass move (pair of firms and year): f_id, year,
*     f_dest, movers, size_orig, size_dest and the origin's sect_comp4 ---
capture program drop bm_mass
program define bm_mass
    syntax [, n(integer 5) share(real 0.5) pairs(string)]
    tempvar fd yd npair nA nB mass
    tempfile sizes
    preserve
        contract f_id year, freq(`nA')
        quietly save "`sizes'"
    restore
    quietly merge m:1 f_id year using "`sizes'", keep(master match) nogen
    sort w_id year
    by w_id: gen long `fd' = f_id[_n+1] if j2j == 1 & year[_n+1] == year + 1
    gen int `yd' = year + 1 if !missing(`fd')
    preserve
        quietly use "`sizes'", clear
        rename (f_id year `nA') (`fd' `yd' `nB')
        quietly save "`sizes'", replace
    restore
    quietly merge m:1 `fd' `yd' using "`sizes'", keep(master match) nogen
    bysort f_id year `fd': gen long `npair' = _N if !missing(`fd')
    gen byte `mass' = !missing(`fd') & `npair' >= `n' & (`npair' / `nA' >= `share' | `npair' / `nB' >= `share')
    quietly count if j2j == 1
    local n_ee = r(N)
    quietly count if `mass'
    di as text "Mass moves (at least `n' movers between two firms, at least " %3.0f 100 * `share' "% of either): " ///
        r(N) " of " `n_ee' " job-to-job moves (" %4.1f 100 * r(N) / `n_ee' "%), counted as stays"
    if "`pairs'" != "" {
        preserve
            quietly keep if `mass'
            capture confirm variable sect_comp4
            local sc = cond(_rc, "", "sect_comp4")
            collapse (first) `npair' `nA' `nB' `sc', by(f_id year `fd')
            rename (`fd' `npair' `nA' `nB') (f_dest movers size_orig size_dest)
            quietly save "`pairs'", replace
        restore
    }
    quietly replace j2j = 0 if `mass'
end

* --- bm_floor x: atfloor = 1 for pay in the minimum's bin (Oliveira's 2023): from
*     $floor_lo to $floor_hi log points from the minimum (00_Master.do's SETTINGS: -0.0055
*     and 0.0445, 0.9945-1.0455 times it; x = ln w - ln MW); the thesis's "paid the
*     minimum" (the shares), kappa's rule (F1), Lee's censoring in F3 and the minimum's
*     band of F5 ---
capture program drop bm_floor
program define bm_floor
    args x
    local lo = cond("$floor_lo" == "", "-0.0055", "$floor_lo")
    local hi = cond("$floor_hi" == "", "0.0445", "$floor_hi")
    gen byte atfloor = `x' >= `lo' & `x' < `hi' if !missing(`x')
end

* --- bm_years u [, up(var) ee(var) kn(var) wt(var)]: replaces the worker-years in
*     memory (u, year, out, en, atfloor and the job-to-job moves) by one row per unit and
*     year: worker-years (n_wy), the share at the minimum (the floor bin, bm_floor), the flows (n_out, n_ee, n_en;
*     p_ee, p_en: shares of n_out) and kappa. ee: the job-to-job moves (default ee).
*     up(var): kappa from the moves up the pay ladder only (var = 1 for a move up; F1:
*     up(ee_up)): of the moves with a known direction (kn, default ee_kn),
*     the share up (share_up) applies to all moves; the others are taken as exogenous
*     reallocations, added to EN: r = p_ee share_up / (p_en + p_ee (1 - share_up)).
*     Without up(), every job-to-job move counts: r = p_ee / p_en. wt: weights. The flows and kappa are aligned on the year the moves end in
*     (header): those of year t come from the moves t-1 -> t, i.e. from the worker-years
*     of year t-1. The counts are formatted in full, so lists and tables show them
*     exactly ---
capture program drop bm_years
program define bm_years
    syntax varname, [up(varname) ee(varname) kn(varname) wt(varname)]
    local u `varlist'
    if "`ee'" == "" local ee "ee"
    if "`kn'" == "" local kn "ee_kn"
    local w   = cond("`wt'" != "", "[iweight = `wt']", "")
    local upv = cond("`up'" != "", "n_kn = `kn' n_up = `up'", "")
    gen byte one = 1
    collapse (sum) n_wy = one n_out = out n_ee = `ee' n_en = en `upv' (mean) share_atmin = atfloor `w', by(`u' year)
    gen double p_ee = n_ee / n_out
    gen double p_en = n_en / n_out
    if "`up'" != "" {
        gen double share_up = n_up / n_kn
        gen double r = p_ee * share_up / (p_en + p_ee * (1 - share_up))
    }
    else gen double r = p_ee / p_en
    gen double kappa = .
    mata: bm_kappa_rows("r", "kappa")
    drop r
    * --- aligned on the year the moves end in: year t takes the flows of t-1 -> t ---
    local fv "n_out n_ee n_en p_ee p_en kappa"
    if "`up'" != "" local fv "`fv' n_kn n_up share_up"
    sort `u' year
    foreach v of local fv {
        by `u': gen double a_`v' = `v'[_n-1] if year[_n-1] == year - 1
        drop `v'
        rename a_`v' `v'
    }
    format n_wy n_out n_ee n_en %12.0f
    if "`up'" != "" format n_kn n_up %12.0f
    label var n_wy        "Worker-years"
    label var share_atmin "Share of worker-years paid the minimum (0.9945-1.0455 x it, Oliveira's bin)"
    label var n_out       "Worker-years in t-1 with the outcome in t observed"
    label var p_ee        "Job-to-job moves t-1 -> t, share of the worker-years in t-1 with t observed"
    label var p_en        "Exits from QP t-1 -> t, share of the worker-years in t-1 with t observed"
    label var kappa       "BM kappa (lambda / delta) from the flows t-1 -> t"
    if "`up'" != "" label var share_up "Share of the job-to-job moves t-1 -> t with a known direction that are up"
end

* ------------------------------------------------------------------------------
* MEASURES FROM THE BINS
* ------------------------------------------------------------------------------
* --- bm_q u, p(numlist): replaces the bins in memory (u, year, x, n) by one row per unit
*     and year with the pay at each percentile in p (q<p>) ---
capture program drop bm_q
program define bm_q
    syntax varname, p(numlist)
    local u `varlist'
    sort `u' year x
    mata: bm_Q = bm_quant(st_data(., "`u' year x n"), strtoreal(tokens("`p'")) :/ 100)
    clear
    mata: st_addobs(rows(bm_Q))
    mata: (void) st_addvar(("long", "int"), ("`u'", "year"))
    mata: (void) st_addvar("double", "q" :+ tokens("`p'"))
    mata: st_store(., ., bm_Q)
    mata: mata drop bm_Q
end

* --- bm_realbins u binfile mwfile bstep newfile [markfile]: the bins of binfile (u, year,
*     x, n) with pay as the log real hourly wage x hft in euros of pbase: x plus the year's
*     log real minimum (lrmw of mwfile, F1: the monthly minimum deflated to the prices of
*     pbase), kept on the bins (bstep), saved to newfile; with markfile, also each
*     unit-year's minimum (xmin) and median (xmed) on that scale. Moving a year's pay by
*     one number moves its curves sideways: each worker keeps the same G, g, kappa and
*     eps ---
capture program drop bm_realbins
program define bm_realbins
    args u binfile mwfile bstep newfile markfile
    quietly use "`binfile'", clear
    if "`markfile'" != "" {
        preserve
            bm_q `u', p(50)
            quietly merge m:1 year using "`mwfile'", keepusing(lrmw) keep(master match) nogen
            gen double xmin = lrmw
            gen double xmed = q50 + lrmw
            keep `u' year xmin xmed
            label var xmin "The minimum: log real minimum wage, euros of pbase (monthly)"
            label var xmed "The median: log real median pay x hft, euros of pbase"
            quietly save "`markfile'", replace
        restore
    }
    quietly merge m:1 year using "`mwfile'", keepusing(lrmw) keep(master match) nogen
    quietly replace x = round(x + lrmw, `bstep')
    drop lrmw
    label var x "Pay: log real hourly wage x hft, euros of pbase (binned)"
    sort `u' year x
    quietly save "`newfile'", replace
end

* --- bm_g u binfile bw at g: adds to the rows in memory (u, year, at) the density g of
*     the bins of binfile (bandwidth bw) at each point at; keeps the sort order of the
*     rows in memory by u and year ---
capture program drop bm_g
program define bm_g
    args u binfile bw at g
    tempfile pts
    sort `u' year
    quietly save "`pts'"
    quietly use `u' year x n using "`binfile'", clear
    sort `u' year x
    mata: bm_B = st_data(., "`u' year x n")
    quietly use "`pts'", clear
    mata: (void) st_addvar("double", "`g'")
    mata: st_store(., "`g'", bm_gat(bm_B, st_data(., "`u' year `at'"), `bw'))
    mata: mata drop bm_B
end

* --- bm_p10 u binfile yrfile bw: one row per unit and year: pay at p10, p50, p70, p90
*     (pay minus the minimum, log points), the spreads p50 - p10 (bottom) and p90 - p70
*     (top, placebo), the share at the minimum, the Kaitz index (the minimum over the
*     median, exp(-p50)), kappa, g, kfac and eps at p10 (G = 0.10), and the markdown at
*     p10 ---
capture program drop bm_p10
program define bm_p10
    args u binfile yrfile bw
    quietly use "`binfile'", clear
    bm_q `u', p(10 50 70 90)
    rename (q10 q50 q70 q90) (p10 p50 p70 p90)
    bm_g `u' "`binfile'" `bw' p10 g_p10
    quietly merge 1:1 `u' year using "`yrfile'", keepusing(share_atmin kappa) keep(master match) nogen
    gen double spread_bottom = p50 - p10
    gen double spread_top    = p90 - p70
    gen double kaitz         = exp(-p50)
    gen double kfac          = 2 * kappa / (1 + 0.10 * kappa)
    gen double eps_p10       = g_p10 * kfac
    gen double markdown_p10  = 1 / (1 + eps_p10)
    label var p10           "Pay at p10: log pay minus the log minimum"
    label var spread_bottom "p50 - p10 (log points)"
    label var spread_top    "p90 - p70 (log points, placebo)"
    label var kaitz         "Kaitz index: the minimum over the median pay"
    label var g_p10         "Density of pay at p10"
    label var kfac          "2 kappa / (1 + 0.1 kappa): eps_p10 = g_p10 * kfac"
    label var eps_p10       "BM elasticity at p10"
    label var markdown_p10  "Markdown at p10: 1 / (1 + eps_p10)"
    sort `u' year
end

* --- bm_pct u binfile yrfile bw pcts: one row per unit, year and percentile p of pcts:
*     the pay there (x), g, G = p / 100, kappa, eps and the markdown ---
capture program drop bm_pct
program define bm_pct
    args u binfile yrfile bw pcts
    quietly use "`binfile'", clear
    bm_q `u', p(`pcts')
    quietly reshape long q, i(`u' year) j(pct)
    rename q x
    bm_g `u' "`binfile'" `bw' x g
    gen double G = pct / 100
    quietly merge m:1 `u' year using "`yrfile'", keepusing(kappa) keep(master match) nogen
    gen double eps      = 2 * kappa * g / (1 + kappa * G)
    gen double markdown = 1 / (1 + eps)
    label var pct      "Percentile of the unit-year's pay"
    label var x        "Pay there: log pay minus the log minimum"
    label var g        "Density of pay"
    label var G        "CDF of pay (p / 100)"
    label var eps      "BM elasticity"
    label var markdown "Markdown: 1 / (1 + eps)"
    sort `u' year pct
end

* --- bm_curves u binfile yrfile bw step [common]: for each unit and year, at points every
*     step log points (multiples of step) over the unit's range (from the lowest of its
*     yearly 1st percentiles, less the kernel's reach, bw x sqrt(5), so that every curve
*     starts where its density is zero, to the highest of its yearly 99th; with common,
*     every unit over one range, the lowest and the highest of all the units'): g, G, the
*     unit-year's kappa and eps ---
capture program drop bm_curves
program define bm_curves
    args u binfile yrfile bw step common
    tempfile range
    quietly use "`binfile'", clear
    preserve
        bm_q `u', p(1 99)
        collapse (min) lo = q1 (max) hi = q99, by(`u')
        quietly replace lo = floor((lo - `bw' * sqrt(5)) / `step') * `step'   // down to where the density is zero, on the multiples of step (so the points of any two calls coincide)
        if "`common'" != "" {                           // one range for every unit
            quietly summarize lo, meanonly
            quietly replace lo = r(min)
            quietly summarize hi, meanonly
            quietly replace hi = r(max)
        }
        quietly save "`range'"
    restore
    quietly merge m:1 `u' using "`range'", nogen
    sort `u' year x
    mata: bm_R = bm_gkde(st_data(., "`u' year x n lo hi"), `bw', `step')
    clear
    mata: st_addobs(rows(bm_R))
    mata: (void) st_addvar(("long", "int", "double", "double", "double"), ("`u'", "year", "x", "g", "G"))
    mata: st_store(., ., bm_R)
    mata: mata drop bm_R
    quietly merge m:1 `u' year using "`yrfile'", keepusing(kappa) keep(master match) nogen
    gen double eps = 2 * kappa * g / (1 + kappa * G)
    sort `u' year x
end

* ------------------------------------------------------------------------------
* THE HOURLY WAGE (F1)
* ------------------------------------------------------------------------------
* --- bm_onmw, hft(): on the worker-years in memory (rbase, hnormais, hextra, min_wage):
*     hours (normal plus overtime hours) and onmw = 1 for the workers on the minimum
*     (hourly base pay in the minimum's bin) ---
capture program drop bm_onmw
program define bm_onmw
    syntax, hft(real)
    gen double hours = hnormais + hextra
    gen byte onmw = ln(rbase / hnormais * `hft' / min_wage) >= $floor_lo & ln(rbase / hnormais * `hft' / min_wage) < $floor_hi
    label var onmw "On the minimum: hourly base pay in the minimum's bin"
end

* --- bm_wage, pay() ipb() hft() bstep(): after bm_onmw, the hourly wage of the pay measure
*     (thw): rganho, earnings without the irregular payments (rganho) over total hours;
*     base, base pay (rbase) over normal hours. lrthw: its log in prices of pbase (ipb: the
*     price index of pbase). x: ln(thw x hft) minus the log monthly minimum, binned to
*     bstep, so a worker paid the minimum sits at 0. A worker-year without the pay (or the
*     hours) of the measure has none ---
capture program drop bm_wage
program define bm_wage
    syntax, pay(string) ipb(real) hft(real) bstep(real)
    if "`pay'" == "rganho" gen double thw = rganho / hours if rganho > 0 & hours > 0
    else if "`pay'" == "base" gen double thw = rbase / hnormais if rbase > 0 & hnormais > 0
    else {
        di as error `"bm_wage: pay() must be rganho or base, not "`pay'""'
        exit 198
    }
    gen double lrthw = ln(thw * `ipb' / inflation)
    gen double x     = round(ln(thw * `hft' / min_wage), `bstep')
end

* ------------------------------------------------------------------------------
* THE DESIGN (F3 AND F4)
* ------------------------------------------------------------------------------
* The steps of the design as programs, so that F3 (the main design) and F4 (the robustness
*   tests, each changing one thing) run the same code: the effective-minimum regressions
*   of Lee (1999) and Autor, Manning and Smith (2016) on the percentiles of each market's
*   pay, the pay of y1 with the real minimum of the base year, and the elasticity of the
*   three pay distributions. The settings they read are globals of 00_Master.do: y0 (the
*   first year), ybase (the base year), y1 (the last), pay, floor_lo, bstep, bw, gstep.
* --- f3_scale, market() out(): F1's pay bins of the markets of definition market (mkt,
*     year, x, n) on the scale z, real pay against the real minimum of y1 (x plus the log
*     real minimum of the year minus that of y1), saved to out (mkt, year, z, n) ---
capture program drop f3_scale
program define f3_scale
    syntax, market(string) out(string)
    local y1 $y1
    quietly use "$auxdata/$pay/`market'/F1_bins.dta", clear
    quietly merge m:1 year using "$auxdata/$pay/F1_minimum_wage.dta", keepusing(lrmw) keep(master match) nogen
    quietly summarize lrmw if year == `y1', meanonly
    gen double z = x + lrmw - r(mean)
    drop lrmw
    keep mkt year z n
    sort mkt year z
    quietly save "`out'", replace
end

* --- f3_points G: the pay bins in memory (mkt, year, z, n) -> one row per market, year
*     and point i (1 to G - 1): z, the pay below which i / G of the market-year's workers
*     are paid, and tot, its worker-years ---
capture program drop f3_points
program define f3_points
    args G
    bysort mkt year: egen double tot = total(n)
    bysort mkt year (z): gen double cum = sum(n)
    by mkt year: gen long a = cond(_n == 1, 0, floor(cum[_n-1] / tot * `G' + 1e-9))
    gen long b = min(floor(cum / tot * `G' + 1e-9), `G' - 1)
    quietly keep if b > a
    quietly expand b - a
    bysort mkt year z: gen int i = a + _n
    keep mkt year i z tot
end

* --- f3_pctdata, market() fine() out() nmin() [g()]: the regressions' data. fine:
*     f3_scale's bins of the markets of definition market (saved there). out: one row per
*     market, year (y0 to y1) and point i of the market-year's pay (f3_points; g points to
*     the unit, default 200: every half percentile): z; tot; mw, the year's log real
*     minimum against y1's; s, the market is in the regressions (at least nmin
*     worker-years in every year from y0 to y1, a balanced panel). Returns the markets
*     (r(markets)) and the market-years (r(market_years)) of the regressions ---
capture program drop f3_pctdata
program define f3_pctdata, rclass
    syntax, market(string) fine(string) out(string) nmin(integer) [g(integer 200)]
    local yf $y0
    local y1 $y1
    tempfile MWY
    quietly use year lrmw if inrange(year, `yf', `y1') using "$auxdata/$pay/F1_minimum_wage.dta", clear
    quietly summarize lrmw if year == `y1', meanonly
    gen double mw = lrmw - r(mean)
    keep year mw
    quietly save "`MWY'"
    f3_scale, market(`market') out("`fine'")
    quietly use "`fine'", clear
    quietly keep if inrange(year, `yf', `y1')
    f3_points `g'
    quietly merge m:1 year using "`MWY'", keep(match) nogen
    bysort mkt: egen double mint = min(tot)
    bysort mkt: egen int ny = total(i == `g' / 2)
    gen byte s = mint >= `nmin' & ny == `y1' - `yf' + 1
    drop mint ny
    label var i   "Point of the market-year's pay: i / `g' of its workers are paid less"
    label var z   "Pay at the point: log real pay over the real minimum of `y1'"
    label var tot "The market-year's worker-years"
    label var mw  "The log real minimum over the real minimum of `y1'"
    label var s   "In the regressions (at least `nmin' worker-years in every year)"
    sort mkt year i
    quietly save "`out'", replace
    tempvar t1 t2
    quietly egen byte `t1' = tag(mkt) if s
    quietly count if `t1' == 1
    return scalar markets = r(N)
    quietly egen byte `t2' = tag(mkt year) if s
    quietly count if `t2' == 1
    return scalar market_years = r(N)
end

* --- f3_split, fine() points() out() seed() [g()]: the split sample (specification 3).
*     The worker-years of each pay bin of fine (f3_scale's) are split at random in two
*     halves (a binomial draw, seed), and the points of each half's pay computed; out: the
*     regressions' markets of points (f3_pctdata's), each market-year twice, once with
*     each half as its own (o = 0, 1): zown, the point of the own half; zoth, of the
*     other; tot; mw ---
capture program drop f3_split
program define f3_split
    syntax, fine(string) points(string) out(string) seed(integer) [g(integer 200)]
    tempfile HN HA HB
    set seed `seed'
    quietly use "`fine'", clear
    quietly keep if inrange(year, $y0, $y1)
    gen long nA = cond(n >= 1, rbinomial(round(n), 0.5), 0)
    gen long nB = round(n) - nA
    quietly save "`HN'"
    foreach hh in A B {
        quietly use mkt year z n`hh' using "`HN'", clear
        rename n`hh' n
        quietly drop if n <= 0
        f3_points `g'
        keep mkt year i z
        rename z z`hh'
        quietly save "`H`hh''"
    }
    quietly use mkt year i tot mw s using "`points'", clear
    quietly keep if s
    quietly merge 1:1 mkt year i using "`HA'", keep(match) nogen
    quietly merge 1:1 mkt year i using "`HB'", keep(match) nogen
    quietly expand 2, gen(o)
    gen double zown = cond(o, zB, zA)
    gen double zoth = cond(o, zA, zB)
    keep mkt year i o zown zoth tot mw
    sort mkt year o i
    quietly save "`out'", replace
end

* --- f3_pctreg, points() ref() spec() out() [trend split() g() fstep() flo() fhi()]: the
*     effective-minimum regressions with the reference percentile ref, one per point i of
*     the markets' pay (points: f3_pctdata's, the markets with s = 1):
*       z_mt(i) - z_mt(ref) = b1 e_mt + b2 e_mt^2 + effects + error,  e_mt = mw_t - z_mt(ref),
*     market-years weighted by their worker-years. spec, the specification:
*       1 year effects, OLS (Lee's)
*       2 market and year effects, OLS
*       3 market and year effects, split-sample IV: each half's points on its own e,
*         instrumented by the e of the other half and its square, the two halves stacked,
*         each with its own market and year effects (split: f3_split's file)
*       4 market and year effects, 2SLS: e and its square instrumented by the market's own
*         e of the year before and its square (the first year drops out)
*     trend: a linear trend for each market besides the market and year effects
*     (specifications 2 to 4; Autor, Manning and Smith's state trends): the slow drift of
*     a market's pay level and spread together is taken out.
*     The instrumented regressions are run on the outcome, the regressors and the
*     instruments net of the effects (reghdfe's residuals).
*     Below the reference every point is estimated (the counterfactual needs them; with
*     figonly, only the figures' points); above it only the figures' points: every fstep-th point from flo to fhi (defaults: every 5
*     percentiles from the 10th to the 90th). out: one row per point: b1, b2, the average
*     marginal effect of the minimum, me = b1 + 2 b2 ebar (the derivative is linear in e,
*     so its worker-weighted average over the market-years is its value at the
*     worker-weighted mean of e, ebar) and, at the figures' points, its standard error
*     clustered by market (se); kbar, that mean.
*     Returns r(kbar) and, for the instrumented specifications, the first-stage F of e
*     (r(F1)) and of its square (r(F2)) ---
capture program drop f3_pctreg
program define f3_pctreg, rclass
    syntax, points(string) ref(integer) spec(integer) out(string) [trend figonly split(string) g(integer 200) fstep(integer 10) flo(integer 20) fhi(integer 180)]
    local tr  = cond("`trend'" != "", "mkt#c.year", "")     // the markets' trends, absorbed with the effects
    local tro = cond("`trend'" != "", "mo#c.year", "")      //   ... of each half of the split sample
    if !inlist(`spec', 1, 2, 3, 4) {
        di as error "f3_pctreg: spec() must be 1, 2, 3 or 4"
        exit 198
    }
    if `spec' == 3 & "`split'" == "" {
        di as error "f3_pctreg: specification 3 needs split()"
        exit 198
    }
    local ib = `ref' * `g' / 100
    quietly use "`points'", clear
    quietly keep if s
    bysort mkt year: egen double zb = max(cond(i == `ib', z, .))
    gen double k  = mw - zb                             // the effective minimum for this reference
    gen double k2 = k^2
    gen double y  = z - zb
    quietly summarize k if i == `ib' [aw = tot], meanonly
    local km = r(mean)                                  // the worker-weighted mean of e: the average marginal effect is the derivative there
    local F1 = .
    local F2 = .
    if `spec' == 4 {                                    // the market's own effective minimum of the year before, and its square
        sort mkt i year
        quietly by mkt i: gen double j1 = k[_n-1] if year[_n-1] == year - 1
        quietly gen double j2 = j1^2
        foreach v in k k2 j1 j2 {
            quietly reghdfe `v' [aw = tot] if i == `ib' & !missing(j1), absorb(mkt year `tr') resid(r_`v')
            bysort mkt year: egen double p_`v' = max(cond(i == `ib', r_`v', .))
            drop r_`v'
        }
        local j = 0
        foreach v in k k2 {
            local ++j
            quietly regress p_`v' p_j1 p_j2 [aw = tot] if i == `ib', noconstant vce(cluster mkt)
            quietly test p_j1 p_j2
            local F`j' = r(F)
        }
    }
    if `spec' == 3 {                                    // each half's effective minimum and outcome, and the other half's
        quietly use "`split'", clear
        egen long mo = group(mkt o)
        bysort mkt year o: egen double zbo = max(cond(i == `ib', zown, .))
        bysort mkt year o: egen double zbt = max(cond(i == `ib', zoth, .))
        gen double ko  = mw - zbo
        gen double ko2 = ko^2
        gen double kt  = mw - zbt
        gen double kt2 = kt^2
        gen double yo  = zown - zbo
        foreach v in ko ko2 kt kt2 {
            quietly reghdfe `v' [aw = tot] if i == `ib', absorb(mkt#o year#o `tro') resid(r_`v')
            bysort mkt year o: egen double p_`v' = max(cond(i == `ib', r_`v', .))
            drop r_`v'
        }
        local j = 0
        foreach v in ko ko2 {
            local ++j
            quietly regress p_`v' p_kt p_kt2 [aw = tot] if i == `ib', noconstant vce(cluster mkt)
            quietly test p_kt p_kt2
            local F`j' = r(F)
        }
    }
    tempname hc
    tempfile R
    postfile `hc' int i double(b1 b2 me se kbar) using "`R'", replace
    forvalues i = 1/`=`g' - 1' {
        if `i' == `ib' continue
        local fig = mod(`i', `fstep') == 0 & inrange(`i', `flo', `fhi')
        if `i' > `ib' & !`fig' continue
        if "`figonly'" != "" & !`fig' continue          // figonly: the figures' points only (no counterfactual)
        local vce = cond(`fig', "vce(cluster mkt)", "")
        local v1 "k"
        local v2 "k2"
        if `spec' == 1 quietly reghdfe y k k2 [aw = tot] if i == `i', absorb(year) `vce'
        if `spec' == 2 quietly reghdfe y k k2 [aw = tot] if i == `i', absorb(mkt year `tr') `vce'
        if `spec' == 3 {
            capture drop ryo
            quietly reghdfe yo [aw = tot] if i == `i', absorb(mkt#o year#o `tro') resid(ryo)
            quietly ivregress 2sls ryo (p_ko p_ko2 = p_kt p_kt2) [aw = tot] if i == `i', noconstant `vce'
            local v1 "p_ko"
            local v2 "p_ko2"
        }
        if `spec' == 4 {
            capture drop ryy
            quietly reghdfe y [aw = tot] if i == `i' & !missing(j1), absorb(mkt year `tr') resid(ryy)
            quietly ivregress 2sls ryy (p_k p_k2 = p_j1 p_j2) [aw = tot] if i == `i', noconstant `vce'
            local v1 "p_k"
            local v2 "p_k2"
        }
        local b1 = _b[`v1']
        local b2 = _b[`v2']
        local me = `b1' + 2 * `km' * `b2'
        local se = .
        if `fig' {
            quietly lincom `v1' + 2 * `km' * `v2'
            local se = r(se)
        }
        post `hc' (`i') (`b1') (`b2') (`me') (`se') (`km')
    }
    postclose `hc'
    quietly use "`R'", clear
    gen double pctile = 100 * i / `g'
    label var i      "Point of the market-year's pay (i / `g' of its workers are paid less)"
    label var pctile "Percentile"
    label var b1     "Coefficient of the effective minimum"
    label var b2     "Coefficient of its square"
    label var me     "Average marginal effect of the minimum wage (at the mean effective minimum)"
    label var se     "Its standard error (clustered by market; the figures' points only)"
    label var kbar   "The worker-weighted mean effective minimum"
    order i pctile b1 b2 me se kbar
    sort i
    quietly save "`out'", replace
    return scalar kbar = `km'
    return scalar F1 = `F1'
    return scalar F2 = `F2'
end

* --- f3_pctcf, co() last() ref() dl() out() [g()]: the pay of y1 with the real minimum of
*     the base year. co: the coefficients (i, b1, b2: f3_pctreg's) of the points below the
*     reference percentile ref; last: the points of every market's pay of y1 (mkt, i, z,
*     tot); dl: the real rise of the minimum since the base year (log points). Each point
*     below the reference moves down by the predicted effect of the rise,
*       b1 e + b2 e^2 - [b1 (e - dl) + b2 (e - dl)^2],
*     e the market's effective minimum of y1; the reference and the points above it stay.
*     Nobody paid y1's minimum or more falls below the base year's real minimum (Lee's
*     censoring), and lowering the minimum raises nobody's pay. out: the markets added up,
*     worker-years by point of pay (z, n) ---
capture program drop f3_pctcf
program define f3_pctcf
    syntax, co(string) last(string) ref(integer) dl(real) out(string) [g(integer 200)]
    local ib = `ref' * `g' / 100
    quietly use "`last'", clear
    bysort mkt: egen double zb = max(cond(i == `ib', z, .))
    gen double k = -zb                                  // the effective minimum of y1: its minimum is the zero of the scale
    quietly merge m:1 i using "`co'", keepusing(b1 b2) keep(master match) nogen
    gen double f = cond(missing(b1, k) | i >= `ib', 0, (b1 * k + b2 * k^2) - (b1 * (k - `dl') + b2 * (k - `dl')^2))
    gen double zc = z - f
    quietly replace zc = max(zc, -`dl') if z >= $floor_lo     // Lee's censoring
    quietly replace zc = min(zc, z)                           // lowering the minimum raises nobody's pay
    gen double n = tot / (`g' - 1)
    quietly replace z = round(zc, $bstep)
    collapse (sum) n, by(z)
    sort z
    quietly save "`out'", replace
end

* --- f3_scen, market() cf() bins() years() [kappa()]: the three pay distributions, the
*     worker-years in a market of the definition pooled, against the log real hourly wage
*     x hft (euros of pbase). bins: scen, year, x, n: scen 1 the pay of the base year, 2
*     that of y1, 3 that of y1 with the real minimum of the base year (cf: z, n; z plus
*     the log real minimum of y1). years: their kappa: the base year's for scen 1, y1's
*     for the other two, from the variable kappa() of the market's F1_years.dta (default
*     kappa) ---
capture program drop f3_scen
program define f3_scen
    syntax, market(string) cf(string) bins(string) years(string) [kappa(string)]
    if "`kappa'" == "" local kappa "kappa"
    local y0 $ybase
    local y1 $y1
    tempfile A
    quietly use year lrmw if year == `y1' using "$auxdata/$pay/F1_minimum_wage.dta", clear
    local m1 = lrmw[1]
    quietly use if inlist(year, `y0', `y1') using "$auxdata/$pay/`market'/F1_bins.dta", clear
    collapse (sum) n, by(year x)
    quietly merge m:1 year using "$auxdata/$pay/F1_minimum_wage.dta", keepusing(lrmw) keep(master match) nogen
    quietly replace x = round(x + lrmw, $bstep)
    drop lrmw
    gen byte scen = cond(year == `y0', 1, 2)
    quietly save "`A'"
    quietly use "`cf'", clear
    gen double x = round(z + `m1', $bstep)
    gen int year = `y1'
    gen byte scen = 3
    drop z
    append using "`A'"
    collapse (sum) n, by(scen year x)
    local lb `"label define f3_scen 1 "Pay of `y0', kappa of `y0'" 2 "Pay of `y1', kappa of `y1'" 3 "Pay of `y1' with the real minimum of `y0', kappa of `y1'", replace"'
    `lb'
    label values scen f3_scen
    label var scen "Distribution"
    label var x    "Pay: log real hourly wage x hft, euros of pbase (binned)"
    label var n    "Worker-years"
    sort scen year x
    quietly save "`bins'", replace
    quietly use year `kappa' if inlist(year, `y0', `y1') using "$auxdata/$pay/`market'/F1_years.dta", clear
    quietly summarize `kappa' if year == `y0', meanonly
    local k0 = r(mean)
    quietly summarize `kappa' if year == `y1', meanonly
    local k1 = r(mean)
    clear
    quietly set obs 3
    gen byte scen = _n
    gen int year = cond(scen == 1, `y0', `y1')
    gen double kappa = cond(scen == 1, `k0', `k1')
    `lb'                                                // clear dropped the label
    label values scen f3_scen
    label var scen "Distribution"
    label var kappa "BM kappa of the distribution"
    quietly save "`years'", replace
end

* --- f3_average, bins() years() m1(): the elasticity faced by the average worker's
*     employer. The three curves of f3_scen's distributions (bm_curves on a common grid)
*     read at the wage of each worker of y1 paid at least the minimum, and averaged
*     (weights: y1's density), for all of them (band 9) and in four wage bands, multiples
*     of y1's minimum (1: 1-1.25; 2: 1.25-1.5; 3: 1.5-2; 4: above 2). m1: the log real
*     minimum of y1. Leaves one row per band: workers (the band's share of these
*     workers), eps_base, eps_cf, eps_last (the base year, y1 with the real minimum of the
*     base year, y1), and the minimum's share of the rise from the base year to y1: in
*     logs (share_log = ln(eps_last / eps_cf) / ln(eps_last / eps_base)) and in points
*     (share_points). The same with the two distributions of y1 read with the kappa of
*     the base year instead (the minimum taken before the rise of mobility): its points
*     (points_k0) and its shares (share_points_k0, share_log_k0) ---
capture program drop f3_average
program define f3_average
    syntax, bins(string) years(string) m1(real)
    bm_curves scen "`bins'" "`years'" $bw $gstep common
    keep scen x g G kappa eps
    quietly summarize kappa if scen == 1, meanonly
    local k0 = r(mean)
    drop kappa
    quietly reshape wide g G eps, i(x) j(scen)
    gen double e2k = 2 * `k0' * g2 / (1 + `k0' * G2)     // y1's pay with the base year's kappa
    gen double e3k = 2 * `k0' * g3 / (1 + `k0' * G3)     // y1's pay with the base year's minimum, the same kappa
    gen double r = x - `m1'                              // log pay over y1's minimum
    gen byte band = cond(r < $floor_lo, 0, cond(r < ln(1.25), 1, cond(r < ln(1.5), 2, cond(r < ln(2), 3, 4))))
    quietly drop if band == 0 | missing(g2)
    quietly expand 2, gen(all)
    quietly replace band = 9 if all
    collapse (mean) eps1 eps3 eps2 e2k e3k (rawsum) wgt = g2 [aw = g2], by(band)
    quietly summarize wgt if band == 9, meanonly
    gen double workers = 100 * wgt / r(mean)
    drop wgt
    rename (eps1 eps3 eps2) (eps_base eps_cf eps_last)
    gen double share_log       = ln(eps_last / eps_cf) / ln(eps_last / eps_base)
    gen double share_points    = (eps_last - eps_cf) / (eps_last - eps_base)
    gen double points          = eps_last - eps_cf
    gen double points_k0       = e2k - e3k
    gen double share_points_k0 = points_k0 / (eps_last - eps_base)
    gen double share_log_k0    = ln(e2k / e3k) / ln(eps_last / eps_base)
    drop e2k e3k
    label define f3_band 9 "All workers" 1 "1 to 1.25 x minimum" 2 "1.25 to 1.5 x minimum" 3 "1.5 to 2 x minimum" 4 "Above 2 x minimum", replace
    label values band f3_band
    label var band            "Wage in $y1 (multiples of the $y1 minimum)"
    label var workers         "Share of the $y1 workers paid at least the minimum (%)"
    label var eps_base        "Average elasticity on the curve of $ybase"
    label var eps_cf          "... of $y1 with the real minimum of $ybase (counterfactual)"
    label var eps_last        "... of $y1"
    label var share_log       "The minimum's share of the growth of the elasticity, $ybase-$y1, in logs"
    label var share_points    "The minimum's share of the rise in points (the minimum taken last, kappa of $y1)"
    label var points          "Points of elasticity the minimum adds (kappa of $y1)"
    label var points_k0       "Points of elasticity the minimum adds with the kappa of $ybase (the minimum taken first)"
    label var share_points_k0 "Its share of the rise in points"
    label var share_log_k0    "Its share of the growth in logs"
    gen byte ord = cond(band == 9, 0, band)
    sort ord
    drop ord
    order band workers eps_base eps_cf eps_last share_log share_points points points_k0 share_points_k0 share_log_k0
    format workers %9.1f
    format eps_* share_* points* %9.3f
end

* ------------------------------------------------------------------------------
* LABELS AND COLOURS
* ------------------------------------------------------------------------------
* --- bm_endash v: the value labels of v (in memory) with an en dash between two digits,
*     for the figures' panel names (the ranges, e.g. 18-29); the files keep the plain ---
capture program drop bm_endash
program define bm_endash
    args v
    local lbl : value label `v'
    if "`lbl'" == "" exit
    quietly levelsof `v', local(vals)
    foreach w of local vals {
        local l : label `lbl' `w'
        local l = ustrregexra(`"`l'"', "([0-9])-([0-9])", "\$1–\$2")
        label define `lbl' `w' `"`l'"', modify
    }
end

* --- bm_clabel amax: labels the variable cell in memory, the oldest group 45-amax (each
*     use clears the labels, so it defines them each time) ---
capture program drop bm_clabel
program define bm_clabel
    args amax
    local ed "Low Medium High"
    local sx "men women"
    local ag "18-29 30-44 45-`amax'"
    capture label drop cell_lbl
    forvalues e = 1/3 {
        forvalues f = 0/1 {
            forvalues a = 1/3 {
                local c  = (`e' - 1) * 6 + `f' * 3 + `a'
                local en : word `e' of `ed'
                local fn : word `=`f' + 1' of `sx'
                local an : word `a' of `ag'
                label define cell_lbl `c' "`en', `fn', `an'", add
            }
        }
    }
    label values cell cell_lbl
end

* --- bm_slabel: labels the variable sector in memory with the group names ---
capture program drop bm_slabel
program define bm_slabel
    label define sgroup_lbl 1 "Agriculture and Fishing" 2 "Energy Products" 3 "Mining"                 ///
        4 "Food, Beverages and Tobacco" 5 "Textiles" 6 "Chemical Products" 7 "Metal Industry"       ///
        8 "Manufacturing" 9 "Construction" 10 "Retail" 11 "Hotels and Restaurants"                  ///
        12 "Transportation and Communication" 13 "Financial Services" 14 "Real Estate", replace
    label values sector sgroup_lbl
end

* --- bm_elabel: labels the variable econ in memory ---
capture program drop bm_elabel
program define bm_elabel
    label define econ_lbl 1 "Whole economy", replace
    label values econ econ_lbl
end

* --- bm_rlabel v: labels the NUTS II region v in memory (the codes of nut2_est: PT11
*     Norte, PT15 Algarve, PT16 Centro, PT17 Area Metropolitana de Lisboa, PT18 Alentejo,
*     PT20 Regiao Autonoma dos Acores, PT30 Regiao Autonoma da Madeira; 90 and 99: a few
*     worker-years outside the seven regions, in no market by region) ---
capture program drop bm_rlabel
program define bm_rlabel
    args v
    label define nuts2_lbl 11 "Norte" 15 "Algarve" 16 "Centro" 17 "Lisboa" 18 "Alentejo" 20 "Açores" 30 "Madeira" ///
        90 "Outside the regions (90)" 99 "Outside the regions (99)", replace
    label values `v' nuts2_lbl
end

* --- bm_qlabel v: labels the qualification tier v in memory (F1) ---
capture program drop bm_qlabel
program define bm_qlabel
    args v
    label define qual_lbl 1 "Highly qualified" 2 "Qualified" 3 "Low-qualified", replace
    label values `v' qual_lbl
end

* --- bm_ycol y y_a y_b: the colour of year y on the years' ramp (SETTINGS c_ramp: its
*     colours from the first year, y_a, to the last, y_b, with the years in between spread
*     evenly along them), in r(rgb). Every figure takes a year's colour from here with
*     y_a = y0 and y_b = y1, so a year has the same colour in all of them ---
capture program drop bm_ycol
program define bm_ycol, rclass
    args y y_a y_b
    local ramp "$c_ramp"                                 // the ramp: colours from the first year to the last, separated by /
    if "`ramp'" == "" {
        di as error "bm_ycol: c_ramp is not set (SETTINGS of 00_Master.do)"
        exit 198
    }
    local n = 0
    tokenize "`ramp'", parse("/")
    while "`1'" != "" {
        if "`1'" != "/" {
            local ++n
            local a`n' "`1'"
        }
        macro shift
    }
    local s = cond(`y_b' > `y_a', (`y' - `y_a') / (`y_b' - `y_a'), 1)   // 0 in the first year, 1 in the last
    local p = min(`s' * (`n' - 1), `n' - 1 - 1e-9)       // the place between the ramp's colours
    local i = floor(`p') + 1
    local t = `p' - floor(`p')
    forvalues k = 1/3 {
        local lo : word `k' of `a`i''
        local hi : word `k' of `a`=`i' + 1''
        local c`k' = round(`lo' + `t' * (`hi' - `lo'))
    }
    return local rgb "`c1' `c2' `c3'"
end

* ------------------------------------------------------------------------------
* FIGURES
* ------------------------------------------------------------------------------
* The house style, every figure of the chain:
*   - Size: every figure is drawn at the size it prints and placed in the thesis without
*     scaling, so the text is the same size in all of them: fig_w (6.3 inches, the width
*     of the page's text) for figures of several panels, fig_ws (5 inches) for a single
*     panel (SETTINGS).
*   - Times New Roman: 9 points for tick labels and legends, 10 for axis and panel titles
*     (9 for the panel titles of the grids), 8 for notes inside a plot; a full frame of
*     0.5 points, ticks inside, no grid, zero lines solid light grey (scheme-thesis.scheme,
*     with gsize-9-pt.style and linewidth-halfpt.style, in this folder). No titles or
*     notes in the figures: each caption is a comment where its figure is drawn.
*   - Legends below the plot, drawn by bm_strip (the same keys and gaps in every figure),
*     each row centred under the plots together with the x title, in one row where they
*     fit, in the same order everywhere (the base year, the last year, the counterfactual,
*     then the shaded areas); a line is keyed by a line, an area by a patch. Panels side by
*     side are titled by a letter and a short name, (a) g(w).
*   - Colours (the globals c_* of the SETTINGS block of 00_Master.do), one meaning each:
*     the years' ramp is time, orange (the first year) through grey to blue (the last,
*     bm_ycol), the same colour for a year in every figure; the counterfactual of the last
*     year is that year's colour, dashed, and its interval a tint of it; dark red (c_min)
*     is the minimum wage: its effect (a tint of 30%) and the new-minimum line; black and
*     greys are the estimates that are not years (specifications, bars, their intervals).
*   - Lines: curves 1.1 points (0.6 when every year is drawn, 0.5 in the grids); the minima
*     and other reference lines 0.6, dashed, the minima in their year's colour; intervals
*     0.5.
*   - Text: en dashes in ranges, a true minus (bm_lab), thousands separators; epsilon and
*     kappa typed as the characters themselves (not Stata's ε, which is drawn
*     in another font), so every glyph of a figure comes from its one embedded font.
*   - The pay axis (bm_euroaxis): the hourly wage in euros of pbase, 2.2-20 an hour.
*   - Panels with axes of their own are drawn one by one and combined (graph combine),
*     with the legend below them (bm_strip).
*   - bm_export saves every figure as a PDF with Times New Roman embedded, and as a PNG
*     drawn from it (600 dots per inch).
* The BM curves: the minimum wages of the base year and of the last year are marked,
*   dashed in the year's colour, only in the figures of a few distributions; in a single
*   panel they are named on their lines, in a grid on the legend's second row. The
*   figures of every year carry no marks; no medians.
* --- bm_export using file.pdf: the graph in memory as a PDF (vector, sharp at any size)
*     with Times New Roman embedded, the same from the Stata window and in batch, and as a
*     PNG beside it (file.png, 600 dots per inch): the figure the thesis includes. The font
*     is asked for by its PostScript name, TimesNewRomanPSMT: Stata then embeds the font
*     itself, with its own en dash, minus, multiplication sign and Greek letters; by the
*     name "Times New Roman" it writes a standard Times without embedding it and takes
*     those characters from other fonts. The PNG is drawn from the PDF by macOS's sips, so
*     it has the same font in batch (Stata's own PNGs are Helvetica there). It is needed
*     because Preview (macOS 27) shows these PDFs with wrong colours: the keys of a legend
*     and the dashes of a line all take the colour of the first one drawn. Without sips
*     (not a Mac), the PNG is Stata's own ---
capture program drop bm_export
program define bm_export
    syntax using/
    graph export "`using'", as(pdf) fontface("TimesNewRomanPSMT") replace
    if substr("`using'", -4, 4) != ".pdf" exit
    local png = substr("`using'", 1, strlen("`using'") - 4) + ".png"
    quietly graph describe
    local xs = real("`r(xsize)'")
    local ys = real("`r(ysize)'")
    local px = round(600 * max(`xs', `ys'))
    capture erase "`png'"
    if `px' < . quietly shell sips -s format png -Z `px' -s dpiWidth 600 -s dpiHeight 600 "`using'" --out "`png'" > /dev/null 2>&1
    capture confirm file "`png'"
    if _rc graph export "`png'", as(png) width(`=cond(`xs' < ., round(600 * `xs'), 3000)') replace
end

* --- bm_lab numlist [, format()]: axis labels at the numbers of numlist, formatted
*     (default %9.0g), the negative ones with a true minus; returns r(labels), for
*     xlabel() or ylabel() ---
capture program drop bm_lab
program define bm_lab, rclass
    syntax anything(name=nl) [, format(string)]
    if "`format'" == "" local format "%9.0g"
    numlist "`nl'"
    local lab
    foreach v in `r(numlist)' {
        local s = strtrim(string(`v', "`format'"))
        if `v' < 0 local s = "−" + substr("`s'", 2, .)
        local lab `"`lab' `v' "`s'""'
    }
    return local labels `"`lab'"'
end

* --- bm_tw(text, points): the width in inches of a text in Times New Roman at that size,
*     from the font's advance widths (Stata lays a legend out with its own guess of the
*     width of a text, which is far off for this font: uneven gaps, rows off centre) ---
capture mata: mata drop bm_tw()
mata:
real scalar bm_tw(string scalar s, real scalar pt)
{
    string scalar cs
    real rowvector ws
    real scalar w, i, j
    cs = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789 %,.()-:"
    ws = (444,500,444,500,444,333,500,500,278,278,500,278,778,500,500,500,500,333,389,278,500,500,722,500,500,444,
          722,667,667,722,611,556,722,722,333,389,722,611,889,722,722,556,722,667,556,611,722,722,944,722,722,611,
          500,500,500,500,500,500,500,500,500,500, 250,833,250,250,333,333,333,278)
    w = 0
    for (i = 1; i <= ustrlen(s); i++) {
        j = ustrpos(cs, usubstr(s, i, 1))
        w = w + (j > 0 ? ws[j] : 500)
    }
    return(w / 1000 * pt / 72)
}
end

* --- bm_strip, keys() order() [cols() xsize() ysize() height() shift() name()]: a legend
*     alone, drawn key by key at measured places: every row centred, the same gaps
*     everywhere. For a figure of panels or of a plot drawn on their own and put together
*     with it (graph combine). keys: the keys in order, separated by |, each a kind and its
*     options: line <line options>; area <area options> (a filled box, with an outline if
*     given one); cline <line options> & <marker options> (a line with a marker in the
*     middle). order: legend(order())'s list, 1 "text" 2 "text" ...; cols: the keys of a
*     row (default all in one row), the rows share height; xsize, ysize: the figure's
*     size (inches); height: the legend's (inches); shift: the rows moved right by that
*     many inches, to centre them under a plot whose centre is not the figure's. Keys of
*     0.22 by 0.083 inches (16 by 6 points), 0.042 (3 points) from their text of 9 points,
*     0.167 (12 points) between a text and the next key. The graph is kept as name
*     (default bm_strip), its share of the figure's height set (fysize). The figure it
*     goes into must be combined with imargin(zero) graphregion(margin(zero)): the places
*     are in inches of the figure's full width ---
capture program drop bm_strip
program define bm_strip
    syntax, keys(string asis) order(string asis) [cols(integer 0) xsize(real 6.3) ysize(real 3) height(real 0.32) name(string) shift(real 0)]
    if "`name'" == "" local name bm_strip
    local kx = 0.22
    local kh = 0.083
    local kg = 0.042
    local cg = 0.167
    local nk = 0                                        // the keys
    local rest `"`keys'"'
    while `"`rest'"' != "" {
        gettoken one rest : rest, parse("|")
        if `"`one'"' != "|" {
            local ++nk
            local key`nk' `"`one'"'
        }
    }
    local nl = 0                                        // their texts
    local rest `"`order'"'
    while `"`rest'"' != "" {
        gettoken num rest : rest
        gettoken lab rest : rest
        local ++nl
        local lab`nl' `"`lab'"'
    }
    if `nk' != `nl' {
        di as error "bm_strip: `nk' keys and `nl' texts"
        exit 198
    }
    if `cols' <= 0 local cols = `nk'
    local R  = ceil(`nk' / `cols')
    local hh = `kh' / 2 / `height'                      // half a key's height, on the strip's 0-1 scale
    local pl
    local tx
    forvalues r = 1/`R' {
        local a = (`r' - 1) * `cols' + 1
        local b = min(`r' * `cols', `nk')
        local tot = 0
        forvalues i = `a'/`b' {
            mata: st_local("w`i'", strofreal(bm_tw(st_local("lab`i'"), 9)))
            local tot = `tot' + `kx' + `kg' + `w`i'' + `cg' * (`i' > `a')
        }
        local x = (`xsize' - `tot') / 2 + `shift'       // the row centred
        local y = 1 - (`r' - 0.5) / `R'
        forvalues i = `a'/`b' {
            gettoken kind opts : key`i'
            local x2 = `x' + `kx'
            if "`kind'" == "line" local pl `"`pl' (pci `y' `x' `y' `x2', `opts')"'
            else if "`kind'" == "area" local pl `"`pl' (scatteri `=`y' + `hh'' `x' `=`y' + `hh'' `x2', recast(area) base(`=`y' - `hh'') `opts')"'
            else if "`kind'" == "cline" {
                gettoken lo mo : opts, parse("&")
                local mo : subinstr local mo "&" ""
                local pl `"`pl' (pci `y' `x' `y' `x2', `lo') (scatteri `y' `=(`x' + `x2') / 2', `mo')"'
            }
            else {
                di as error "bm_strip: keys are line, area or cline, not `kind'"
                exit 198
            }
            local tx `"`tx' text(`y' `=`x2' + `kg' + `w`i'' / 2' "`lab`i''", placement(c) size(9pt))"'   // placed by its centre: Stata's own guess of its width does not move it
            local x = `x2' + `kg' + `w`i'' + `cg'
        }
    }
    twoway `pl', `tx' xscale(range(0 `xsize') off) yscale(range(0 1) off) xlabel(none) ylabel(none) xtitle("") ytitle("")   ///
        plotregion(style(none) margin(zero)) graphregion(margin(zero)) legend(off)                 ///
        xsize(`xsize') ysize(`height') name(`name', replace) nodraw fysize(`=100 * `height' / `ysize'')
end

* --- bm_nice lo hi: limits and labels for an axis that all panels share: labels at the
*     multiples of a step (1, 2, 2.5 or 5 times a power of 10), three or four of them (the
*     two ends and one or two in between); the limits are lo and hi rounded out to a
*     quarter of a step, or hi rounded up to the next label when that wastes less room.
*     Of the steps that fit, the one that wastes least room. Returns r(lo), r(hi),
*     r(labels) (a numlist) and r(fmt) (a display format) ---
capture program drop bm_nice
program define bm_nice, rclass
    args lo hi
    local best = .
    local r_lo = `lo'
    local r_hi = `hi'
    local r_lab "#3"
    local r_fmt "%9.1f"
    forvalues e = -6/3 {
        foreach m in 1 2 2.5 5 {
            local s = `m' * 10^`e'
            local q = `s' / 4
            local a = cond(`lo' >= 0, floor(`lo' / `s' + 1e-9) * `s', floor(`lo' / `q' + 1e-9) * `q')
            local k1 = ceil(`a' / `s' - 1e-9)
            foreach top in label quarter {
                local b = cond("`top'" == "label", ceil(`hi' / `s' - 1e-9) * `s', ceil(`hi' / `q' - 1e-9) * `q')
                local k2 = floor(`b' / `s' + 1e-9)
                local nl = `k2' - `k1' + 1
                * waste: the room outside the data, plus a little when the top has no label
                local w = (`b' - `a') / (`hi' - `lo') + 0.15 * ("`top'" == "quarter" & abs(`b' - `k2' * `s') > 1e-9)
                if inlist(`nl', 3, 4) & `w' < `best' {
                    local best = `w'
                    local r_lo = `a'
                    local r_hi = `b'
                    local r_lab = string(`k1' * `s', "%12.0g") + "(" + string(`s', "%12.0g") + ")" + string(`k2' * `s', "%12.0g")
                    local r_fmt = "%9." + string(max(0, -floor(log10(`s') + 1e-9) + (`m' == 2.5))) + "f"
                }
            }
        }
    }
    return scalar lo = `r_lo'
    return scalar hi = `r_hi'
    return local labels "`r_lab'"
    return local fmt "`r_fmt'"
end

* --- bm_top max: the y axis of a panel that starts at zero and holds values up to max:
*     five labels (four steps), the same heights in every panel, the top the first of
*     0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.6, 2, 2.4, 3.2, 4, 6, 8, 12, 16, 20, 40 that reaches max.
*     Returns r(top), r(labels) (a numlist) and r(fmt) (a display format) ---
capture program drop bm_top
program define bm_top, rclass
    args mx
    local top 40
    foreach t in 0.2 0.4 0.6 0.8 1 1.2 1.6 2 2.4 3.2 4 6 8 12 16 20 40 {
        if `mx' <= `t' {
            local top `t'
            continue, break
        }
    }
    local st = `top' / 4
    return scalar top = `top'
    return local labels "0(`st')`top'"
    return local fmt = cond(abs(`st' - round(`st')) < 1e-9, "%9.0f", cond(abs(10 * `st' - round(10 * `st')) < 1e-9, "%9.1f", "%9.2f"))
end

* --- bm_euroaxis [, wide]: the x axis of the BM curve figures, the log real hourly wage in
*     euros of pbase (SETTINGS), the same in every figure of its kind so that any two can be
*     compared. x is the log of the real hourly wage x hft (so the scale is that of the
*     monthly minimum); the axis shows the hourly wage. The whole economy's figures: 2.2-20
*     euros an hour (375-3,500 a month), labelled at 2.5, 3, 4, 5, 6, 8, 10, 15 and 20, with
*     unlabelled minor ticks at 3.5, 4.5, 7, 9 and 12.5. wide: the figures of sectors, regions, qualification tiers and
*     markets, whose pay runs further: 2.2-43 euros an hour (375-7,500 a month), labelled at
*     2.5, 5, 10, 20 and 40. The lines are cut at its ends. Returns r(lo), r(hi) (log
*     points, on x's scale), r(labels), r(mticks) and r(axis), the options of the axis
*     (xscale, xlabel, xmtick) ---
capture program drop bm_euroaxis
program define bm_euroaxis, rclass
    syntax [, wide]
    local lo = 375
    local hi = cond("`wide'" != "", 7500, 3500)
    local k  = $hft
    local es = cond("`wide'" != "", "2.5 5 10 20 40", "2.5 3 4 5 6 8 10 15 20")
    local ms = cond("`wide'" != "", "", "3.5 4.5 7 9 12.5")
    local lab
    foreach e of local es {
        local v = ln(`e' * `k')
        local s = strtrim(string(`e', "%9.0g"))
        local lab `"`lab' `v' "`s'""'
    }
    local mt
    foreach e of local ms {
        local mt "`mt' `=ln(`e' * `k')'"
    }
    local axis `"xscale(range(`=ln(`lo')' `=ln(`hi')')) xlabel(`lab')"'
    if "`mt'" != "" local axis `"`axis' xmtick(`mt', tposition(inside) tlength(1.5pt) tlwidth(0.5pt) tlcolor(black))"'
    return scalar lo = ln(`lo')
    return scalar hi = ln(`hi')
    return local labels `"`lab'"'
    return local mticks "`mt'"
    return local axis `"`axis'"'
end

* --- bm_plot_econ, xtitle() file() [panels() marks() mname() gtop() etop() xsize() ysize()]: the
*     economy's G, g and eps against x, the log real hourly wage x hft (data of bm_curves on
*     bm_realbins's bins), one line per year with eps (the first year of the data has no
*     kappa), in the years' colours (bm_ycol, the ramp from y0 to y1), 0.6 points when many years are
*     drawn, 1.1 when a few (at most 4). On bm_euroaxis's axis, the lines cut at its ends; y
*     axes from zero with five labels: G 0-1; g and eps up to the round top that holds the
*     curves drawn (bm_top), or up to gtop and etop when those are higher (F2 passes the
*     tops that hold every year, so that the figures of a pay measure share their y axes
*     and any two can be compared). Options:
*     - panels: the curves drawn, of G, g and eps, a panel each, side by side (default all
*       three). One curve: the figure is that panel alone over the page's width, the
*       curve's name on the y axis. Several: the panels are titled (a), (b), ... with the
*       curve's name (definitions in the captions).
*     - marks: a variable with a point on the x axis each year (the minimum), drawn for
*       the first and the last year only, dashed in the year's colour (one line when the
*       two coincide), keyed "<mname>, <year>" on the legend's second row; only when a few
*       years are drawn.
*     - xsize, ysize: the size in inches (default fig_w wide; 3.4 high with one panel, 3.0
*       with two, 2.6 with three; 0.2 more with the marks' row).
*     The panels are drawn one by one and combined, each with its own y axis; the legend
*     is centred below them (bm_strip) ---
capture program drop bm_plot_econ
program define bm_plot_econ
    syntax, xtitle(string) file(string) [panels(string) marks(varname) mname(string) gtop(real 0) etop(real 0) xsize(real 0) ysize(real 0)]
    if "`panels'" == "" local panels "G g eps"
    local ms `panels'
    local np : word count `ms'                          // the panels
    foreach m of local ms {
        if !inlist("`m'", "G", "g", "eps") {
            di as error "bm_plot_econ: panels() takes G, g and eps, not `m'"
            exit 198
        }
    }
    keep year x G g eps `marks'
    quietly drop if missing(eps)                        // the years without kappa
    bm_euroaxis                                         // the x axis; the lines cut at its ends
    local xax `"`r(axis)'"'
    quietly drop if !inrange(x, r(lo), r(hi))
    sort year x
    quietly levelsof year, local(yrs)
    local ny : word count `yrs'
    local y_a : word 1 of `yrs'
    local y_b : word `ny' of `yrs'
    local lw = cond(`ny' > 4, 0.6, 1.1)                 // the years' lines: thin when many, thick when a few
    local kstep = max(1, ceil(`ny' / 5))                // the legend's years: the first, every kstep-th, the last
    local myrs
    if `ny' > 4 local marks                             // every year drawn: no marks (only figures of a few years carry them)
    if "`marks'" != "" {                                // the first and the last year's marks
        quietly summarize `marks' if year == `y_a', meanonly
        local m_a = r(mean)
        quietly summarize `marks' if year == `y_b', meanonly
        local m_b = r(mean)
        local myrs = cond(abs(`m_b' - `m_a') < 1e-6, "`y_a'", "`y_a' `y_b'")   // one line when the two coincide
    }
    local keys                                          // the legend's keys (bm_strip)
    local order
    local k = 0
    foreach y of local yrs {
        bm_ycol `y' $y0 $y1
        local rgb`y' "`r(rgb)'"
        if `y' == `y_a' | `y' == `y_b' | (mod(`y' - `y_a', `kstep') == 0 & `y_b' - `y' >= 2) {
            local ++k
            local keys `"`keys' `=cond(`k' > 1, "|", "")' line lcolor("`r(rgb)'") lwidth(`lw'pt)"'   // a line keyed by a line
            local order `"`order' `k' "`y'""'
        }
    }
    local nyk = `k'
    local lines
    foreach y of local myrs {                           // the marks and their keys, after the years'
        local m = cond(`y' == `y_a', `m_a', `m_b')
        local lines `"`lines' xline(`m', lcolor("`rgb`y''") lpattern(dash) lwidth(0.6pt))"'
        local ++k
        local keys `"`keys' | line lcolor("`rgb`y''") lpattern(dash) lwidth(0.6pt)"'
        local order `"`order' `k' "`mname', `y'""'
    }
    local tG   "G(w)"
    local tg   "g(w)"
    local teps "ε(w)"
    * the y axes: every panel from 0 with five labels at the same heights (4 steps), so
    *   the ticks line up across panels
    local lG "0(0.25)1"
    local hG 1
    local fG "%9.2f"
    local fixg   = `gtop'                               // the tops asked for
    local fixeps = `etop'
    foreach m in g eps {
        quietly summarize `m', meanonly
        bm_top `=max(r(max), `fix`m'')'
        local l`m' "`r(labels)'"
        local h`m' = r(top)
        local f`m' "`r(fmt)'"
    }
    local gl
    local i = 0
    foreach m of local ms {                             // the panels
        local ++i
        local plots
        foreach y of local yrs {
            local plots `"`plots' (line `m' x if year == `y', lcolor("`rgb`y''") lwidth(`lw'pt))"'
        }
        if `np' > 1 local ttl `"subtitle("(`=char(96 + `i')') `t`m''") ytitle("")"'   // panels: titled by letter
        else        local ttl `"ytitle("`t`m''")"'                                     // one curve: named on the y axis
        bm_lab `l`m'', format(`f`m'')
        twoway `plots', `lines' `xax' yscale(range(0 `h`m'')) ylabel(`r(labels)')         ///
            `ttl' xtitle("") legend(off) name(bm_e`i', replace) nodraw
        local gl `gl' bm_e`i'
    }
    local two = "`myrs'" != ""                          // the marks' keys on a second row
    if `xsize' == 0 local xsize $fig_w
    if `ysize' == 0 local ysize = cond(`np' == 1, 3.4, cond(`np' == 2, 3.0, 2.6)) + 0.2 * `two'
    local lh = 0.3 + 0.17 * `two'                       // the legend's height (inches)
    * the x title and the legend are centred under the panels, 0.06 inches right of the figure's centre (measured on the figure)
    bm_strip, keys(`keys') order(`order') cols(`nyk') xsize(`xsize') ysize(`ysize') height(`lh') shift(0.06)
    graph combine `gl', rows(1) iscale(1) imargin(1 6 0 0) b1title("`xtitle'", margin(l=4.4)) name(bm_row, replace) nodraw fysize(`=100 * (1 - `lh' / `ysize')')
    graph combine bm_row bm_strip, cols(1) iscale(1) imargin(zero) graphregion(margin(zero)) xsize(`xsize') ysize(`ysize')   // no margin round the two: the strip's places are in inches of the figure's width
    bm_export using "`file'"
    graph drop `gl' bm_row bm_strip
end

* --- bm_plot_years u v, cols() ytitle() xtitle() file() [ysize() marks() mname()]: one
*     panel per unit u, cols() panels a row, one line of v against x (the log real hourly
*     wage x hft) per year, in the years' colours (bm_ycol, the ramp from y0 to y1), 0.5 points when
*     many years are drawn, 1.2 when a few (at most 4). All panels on the same axes: x on
*     bm_euroaxis's wide axis, the lines cut at its ends; y with the limits and labels of
*     bm_nice. The panels are named by the unit (en dashes in the ranges). The page's
*     width; a row of panels up to 1.45 inches high, or the height ysize() (inches); plus
*     0.2 inches for the marks' row of the legend. marks: a variable with a point on the x
*     axis for each unit and year (the minimum wage), drawn for the first and the last
*     year only, in each unit's panel, as a dashed line in the year's colour (one line
*     when the two coincide), keyed "<mname>, <year>" on the legend's second row; only
*     when a few years are drawn (at most 4): figures of every year carry no marks ---
capture program drop bm_plot_years
program define bm_plot_years
    syntax varlist(min=2 max=2), cols(integer) ytitle(string) xtitle(string) file(string) [ysize(real 0) marks(varname) mname(string)]
    tokenize `varlist'
    local u `1'
    local v `2'
    preserve
    bm_endash `u'                                       // the panels' names: en dashes in the ranges
    bm_euroaxis, wide                                   // the common x axis; the lines cut at its ends
    local xax `"`r(axis)'"'
    quietly drop if !inrange(x, r(lo), r(hi)) | missing(`v')
    quietly levelsof year, local(yrs)
    local ny : word count `yrs'
    local y_a : word 1 of `yrs'
    local y_b : word `ny' of `yrs'
    local lw = cond(`ny' > 4, 0.5, 1.1)                 // the years' lines: thin when many, thick when a few
    local kstep = max(1, ceil(`ny' / 5))                // the legend's years: the first, every kstep-th, the last
    local plots
    local keys
    local mkeys
    local spikes
    local order
    local k = `ny'                                      // the keys come after the lines
    local nyk = 0
    foreach y of local yrs {
        bm_ycol `y' $y0 $y1
        local rgb "`r(rgb)'"
        local plots `"`plots' (line `v' x if year == `y', lcolor("`rgb'") lwidth(`lw'pt))"'
        if `y' == `y_a' | `y' == `y_b' | (mod(`y' - `y_a', `kstep') == 0 & `y_b' - `y' >= 2) {
            local ++k
            local ++nyk
            local keys `"`keys' `=cond(`nyk' > 1, "|", "")' line lcolor("`rgb'") lwidth(1pt)"'
            local order `"`order' `k' "`y'""'
        }
    }
    if `ny' > 4 local marks                             // every year drawn: no marks (only figures of a few years carry them)
    if "`marks'" != "" {                                // the first and the last year's marks, after the years' keys
        gen long m_ord = _n                             // one mark per unit and year; the rows keep their order
        bysort `u' year (m_ord): gen byte m_tag = _n == 1
        sort m_ord
        quietly summarize `marks' if year == `y_a', meanonly
        local m_s = r(mean)
        quietly summarize `marks' if year == `y_b', meanonly
        local myrs = cond(abs(r(mean) - `m_s') < 1e-6, "`y_a'", "`y_a' `y_b'")   // one line when the two coincide
        foreach y of local myrs {
            bm_ycol `y' $y0 $y1
            local spikes `"`spikes' (rspike m_lo m_hi `marks' if year == `y' & m_tag, lcolor("`r(rgb)'") lpattern(dash) lwidth(0.6pt))"'
            local keys   `"`keys' | line lcolor("`r(rgb)'") lpattern(dash) lwidth(0.6pt)"'   // its key: a dashed line
            local ++k
            local order `"`order' `k' "`mname', `y'""'
        }
    }
    quietly summarize `v', meanonly
    bm_nice `=min(r(min), 0)' `r(max)'
    local yax `"yscale(range(`r(lo)' `r(hi)')) ylabel(`r(labels)', format(`r(fmt)'))"'
    if "`marks'" != "" {                                // the marks span the y axis
        gen double m_lo = r(lo)
        gen double m_hi = r(hi)
    }
    local row2 = "`marks'" != ""                        // the marks' keys on a second row
    quietly levelsof `u', local(units)
    local nr = ceil(`: word count `units'' / `cols')
    local ys = cond(`ysize' > 0, `ysize', 0.9 + `nr' * min(1.45, 7.8 / `nr')) + 0.2 * `row2'
    local lh = 0.3 + 0.17 * `row2'                      // the legend's height (inches): a strip under the panels (bm_strip)
    twoway `plots' `spikes',                                                        ///
        by(`u', cols(`cols') note("") iscale(1) legend(off))                        ///
        `xax' `yax' xtitle("`xtitle'", margin(l=`=0.18 / (min($fig_w, `ys' - `lh') / 100)')) ytitle("`ytitle'") subtitle(, size(9pt))     ///
        name(bm_by0, replace) nodraw
    graph combine bm_by0, iscale(1) name(bm_by, replace) nodraw fysize(`=100 * (1 - `lh' / `ys')')   // the panels with a margin of their own; none round the figure (the strip's places are in inches of its width)
    * the legend is centred under the panels, 0.16 inches right of the figure's centre, as the x title (its left margin above): measured on the figure
    bm_strip, keys(`keys') order(`order') cols(`nyk') xsize($fig_w) ysize(`ys') height(`lh') shift(0.16)
    graph combine bm_by bm_strip, cols(1) iscale(1) imargin(zero) graphregion(margin(zero)) xsize($fig_w) ysize(`ys')
    bm_export using "`file'"
    graph drop bm_by0 bm_by bm_strip
end
