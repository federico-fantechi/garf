*! 10_forest_importance.do  --  forest fit and top features (paper: 5.10, Table 11)
*  ---------------------------------------------------------------------------
*  Forest fit (out-of-bag): balanced accuracy and AUC (0.5 = chance; close to 1
*  = treated and untreated nearly separable: an overlap warning), plain
*  accuracy (read against the majority-class share).
*  The out-of-bag statistics and the fifteen most important features are read
*  from diagnostics.json.
*  Read them by group: which variables, and whether their LEVELS or their
*  DYNAMICS, drive selection. Since 1.4 the engine does the grouping: the
*  table by variable (share of columns, of splits and of importance; levels
*  vs dynamics) is read from variable_importance.csv at the end of this file.
*  ---------------------------------------------------------------------------

cd "$GARF_WORK"

* --- fit statistics (from the first run; re-run it to refresh r()) -----------
use raw.dta, clear
bysort $ID: egen byte _everT = max($W)
bysort $ID: keep if _n == 1
quietly summarize _everT
local share = 1 - r(mean)
di as txt "Majority-class share (untreated) = " as res %5.3f `share'
* --- forest fit and top features: read diagnostics.json ------------------------
tempname fh
file open `fh' using "$GARF_OUTDIR/diagnostics.json", read text
file read `fh' line
local on 0
while r(eof) == 0 {
    local l = strtrim(`"`macval(line)'"')
    local isoob = strpos(`"`l'"', `""oob_auc""') | strpos(`"`l'"', `""oob_balanced_accuracy""') ///
        | strpos(`"`l'"', `""oob_score""')
    if !`on' & `isoob' {
        local l = subinstr(`"`l'"', `"""', "", .)
        local l = subinstr(`"`l'"', ",", "", .)
        di as txt "Out-of-bag " as res "`l'"
    }
    else if strpos(`"`l'"', `""top_features""') {
        local on 1
        di as txt _n "Top features (mean decrease in impurity):"
    }
    else if `on' & substr(`"`l'"', 1, 1) == "}" {
        local on 0
    }
    else if `on' {
        local l = subinstr(`"`l'"', `"""', "", .)
        local l = subinstr(`"`l'"', ",", "", .)
        di as res "   `l'"
    }
    file read `fh' line
}
file close `fh'

* --- importance by variable (1.4): variable_importance.csv -------------------
*  feature_share = the variable's share of the forest's columns;
*  split_share   = its share of all splits; importance = its share of the
*  forest's importance, split into levels (lags) and dynamics (descriptors).
*  A one-column covariate with a split share far below its relevance may be
*  under-used by the standard forest: compare with the block forest,
*  garf ..., mblocks(#), on the design-stage diagnostics.
capture confirm file "$GARF_OUTDIR/variable_importance.csv"
if !_rc {
    preserve
    import delimited "$GARF_OUTDIR/variable_importance.csv", clear varnames(1)
    format feature_share split_share importance importance_levels importance_dynamics %6.3f
    capture confirm variable tree_share
    if !_rc format tree_share %6.3f
    di as txt _n "Importance by variable (variable_importance.csv):"
    list, noobs sep(0) abbreviate(20)
    quietly summarize importance_levels
    local il = r(sum)
    quietly summarize importance_dynamics
    local id = r(sum)
    di as txt "Levels " as res %5.3f `il' as txt "   dynamics " as res %5.3f `id' ///
        as txt "   time-invariant " as res %5.3f 1 - `il' - `id'
    restore
}
else di as txt _n "(variable_importance.csv not found: it is written by garf 1.4 or newer)"
