function S = score_xover(pname, RESULT, ID, cruise_year, se_mode)
% SCORE_XOVER  Weighted mean crossover offset with a 95% confidence interval.
%
%   S = SCORE_XOVER(PNAME, RESULT, ID, CRUISE_YEAR)
%
%   INPUT
%     PNAME   parameter name as written in run_2QC_toolbox_without_GUI.m,
%             e.g. 'SALNTY', 'OXYGEN', 'NITRAT', 'THETA', 'TCARBN'
%     RESULT  the n-by-4 matrix saved by sec_QC.m in <param>_Xresults.mat.
%             One row per reference cruise:
%               col 1  diff   weighted crossover offset (additive for SALNTY,
%                             CTDSAL, THETA, TCARBN, ALKALI; multiplicative
%                             ratio for OXYGEN, CTDOXY, NITRAT, PHSPHT, SILCAT)
%               col 2  stdw   weighted standard deviation of that crossover
%               col 3  ratio  bottle-vs-CTD salinity flag (unused here)
%               col 4  XYR    decimal year of the reference cruise
%     ID      the char matrix of reference-cruise expocodes saved in
%             <param>_XID.mat, one row per row of RESULT.  Optional.
%     CRUISE_YEAR  decimal year of the cruise being QC'd, used for the
%             time-separation diagnostic below.  Optional; without it that
%             diagnostic is skipped and everything else is unaffected.
%     SE_MODE where the width of the interval comes from.  Optional.
%             'spread' (default) - from how much the crossovers disagree.
%                       Needs n >= 2; with one crossover there is no interval.
%                       Used by run_2QC_toolbox_without_GUI.m, where crossovers
%                       against all of GLODAP number in the tens.
%             'stdw'  - the wider of that and the formal error implied by the
%                       stdw values themselves, sqrt(1/sum(w)).  With one
%                       crossover only the formal error exists, so the interval
%                       becomes 1.96 * that crossover's own stdw.  Used by
%                       GSrun_2QC_toolbox_without_GUI.m, where the reference set
%                       is small and n is often 1.  See the note below.
%
%   OUTPUT  struct S.  The headline numbers:
%     S.offset      weighted mean offset over the n crossovers, in S.units
%     S.ci_lo/ci_hi 95% confidence interval on that mean
%     S.sig         true if the interval EXCLUDES the null, i.e. the offset is
%                   statistically distinguishable from zero (additive) or from
%                   one (multiplicative)
%     S.acc_score   1-5 against the GO-SHIP accuracy tolerance
%
%   THE WHOLE METHOD, IN TWO SENTENCES
%   ----------------------------------
%   Each reference cruise gives one offset x_i with a standard deviation s_i.
%   The s_i decide how much each crossover COUNTS toward the mean; the WIDTH of
%   the confidence interval comes from how much the crossovers disagree with
%   each other.
%
%   In symbols, with weights w_i = 1/s_i^2:
%
%       offset = sum(w_i x_i) / sum(w_i)                        (weighted mean)
%
%       se^2   = sum(w_i (x_i - offset)^2) / ((n-1) * sum(w_i)) (weighted SEM)
%
%       CI     = offset +/- t(0.975, n-1) * se
%
%   The weighted mean is the same quantity Xover_subplot.m draws as a red line.
%   The second line is just the standard error of the mean, written for weighted
%   data: if every crossover happened to have the same s_i it reduces exactly to
%   std(x)/sqrt(n), the ordinary standard error you would compute by hand.
%
%   WHY THE INTERVAL COMES FROM THE SPREAD AND NOT FROM THE s_i
%   -----------------------------------------------------------
%   The obvious alternative is the formal error sqrt(1/sum(w_i)), which is what
%   the quoted s_i say the uncertainty should be.  It is too small here, for two
%   reasons.  stdw as returned by xover_2ndQC.m is a weighted mean of
%   profile-level standard deviations, not a standard error of the crossover
%   offset, so it is not calibrated to be used that way.  And the crossovers
%   genuinely disagree by more than it implies: every reference cruise carries
%   its own residual calibration error, and the deep ocean is not identical at
%   two stations that were never co-occupied.  Using the observed spread lets
%   the data report their own uncertainty instead of trusting a number that was
%   never meant to carry that weight.
%
%   WITH ONE CROSSOVER under SE_MODE 'spread' there is no spread to measure and
%   no interval: S.offset is reported, S.ci_lo/ci_hi are NaN, and S.sig is false.
%
%   SE_MODE 'stdw' EXISTS FOR THE SMALL-REFERENCE-SET CASE
%   ------------------------------------------------------
%   Crossing a cruise against the GO-SHIP N2O reference set instead of all of
%   GLODAP often yields one or two crossovers, where 'spread' returns nothing.
%   Under 'stdw' the interval falls back to the crossovers' own weighted
%   standard deviations - with a single crossover, 1.96 * stdw.
%
%   Be clear about what that interval is and is not.  stdw as returned by
%   xover_2ndQC.m is a weighted mean of the profile-level standard deviations
%   within the crossover, so it describes how noisy the difference profile was,
%   not how uncertain the cruise-level offset is.  An interval built from it
%   assumes the one reference cruise is itself unbiased and that profile noise
%   is the only error, which is exactly the assumption that multiple crossovers
%   exist to test.  It will therefore tend to be too narrow, and significance
%   claimed from a single crossover should be treated as indicative rather than
%   established.  It is the best available from one crossover, which is why it
%   is offered - not because it is equivalent to the multi-crossover interval.
%
%   With n >= 2, 'stdw' takes the WIDER of the two standard errors, so adding
%   crossovers can only widen the interval, never narrow it below what the
%   quoted error bars support.  S.se_spread and S.se_formal report both.
%
%   THE TIME-SEPARATION DIAGNOSTIC
%   ------------------------------
%   The weighted mean above assumes the true offset is the same against every
%   reference cruise.  For DIC that assumption is false: the deep ocean is
%   accumulating anthropogenic carbon, so a cruise really does read higher than
%   a reference cruise occupied decades earlier, and the discrepancy grows with
%   the time between them.  Averaging over reference cruises then returns a
%   number that is part calibration bias and part real ocean change, and
%   comparing it to a calibration standard is a category error.
%
%   So, given CRUISE_YEAR, this function also fits
%
%       x_i = a + b * (cruise_year - refyear_i)
%
%   by weighted least squares, where the separation is in years.  Then
%
%       S.trend      = b, the drift per year of separation
%       S.offset_t0  = a, the offset extrapolated to zero separation, i.e.
%                      what the offset would be against a contemporaneous
%                      reference cruise - the part that is actually calibration
%
%   For TCARBN a significant b is expected and b is roughly the deep Canth
%   accumulation rate; report S.offset_t0 rather than S.offset.  For the other
%   parameters a significant b is a warning rather than a physical result: it
%   can mean a genuine secular trend (deoxygenation), or that the reference
%   cruises of one era were calibrated differently from another's.  The fit
%   needs at least 4 crossovers and a spread of reference years; below that
%   S.trend is NaN.
%
%   The diagnostic never changes S.offset, S.ci_lo/ci_hi, S.sig or S.acc_score.
%   It is reported alongside them so you can decide which number to quote.
%
%   NO STATISTICS TOOLBOX REQUIRED.  tinv lives in the Statistics Toolbox, and
%   the 2QC toolbox was deliberately rewritten in 2021 to run on a basic MATLAB
%   licence.  The critical values are tabulated in tcrit95 at the bottom of
%   this file.
%
%   NOTE ON A LABELLING BUG IN Xover_subplot.m: that function computes
%   absoffset = abs(RESULT(F,1)) on line 70, never uses it, then labels the
%   signed weighted mean "Weighted mean of the absolute offset".  The signed
%   weighted mean is the correct statistic - averaging abs(x_i) first would fold
%   the spread into the bias and give a systematically inflated, always-positive
%   number.  S.wmean_of_abs reports what that label describes, for comparison.
%
%   ACCURACY SCORE.  A 1-5 mark on abs(offset) against the GO-SHIP accuracy
%   tolerance from goship_standards.m:
%       5 <= 1x | 4 <= 2x | 3 <= 3x | 2 <= 5x | 1 > 5x
%
%   Colette Kelly, 2026

if nargin < 3, ID = []; end
if nargin < 4, cruise_year = NaN; end
if nargin < 5 || isempty(se_mode), se_mode = 'spread'; end

std_ = goship_standards(pname);

S = struct();
S.param       = upper(strtrim(pname));
S.n_xover     = 0;
S.units       = '';
S.offset_type = '';
S.null_value  = NaN;
S.offset      = NaN;   S.offset_abs   = NaN;   S.wmean_of_abs = NaN;
S.ci_lo       = NaN;   S.ci_hi        = NaN;   S.ci_halfwidth = NaN;
S.se          = NaN;   S.tcrit        = NaN;   S.dof          = NaN;
S.se_mode     = lower(se_mode);
S.se_spread   = NaN;   S.se_formal    = NaN;   S.formal_only  = false;
S.sig         = false; S.sig_str      = '';
S.offset_native = NaN; S.ci_lo_native = NaN;   S.ci_hi_native = NaN;
S.cruise_year = cruise_year;
S.trend       = NaN;   S.trend_se     = NaN;   S.trend_sig    = false;
S.offset_t0   = NaN;   S.t0_ci_lo     = NaN;   S.t0_ci_hi     = NaN;
S.sep_min     = NaN;   S.sep_max      = NaN;
S.scatter     = NaN;   S.within_std   = NaN;
S.median_offset = NaN; S.min_offset   = NaN;   S.max_offset   = NaN;
S.acc_std     = NaN;   S.glodap_thresh = NaN;
S.acc_score   = NaN;   S.verdict      = 'not scored';
S.worst_ref   = '';    S.worst_offset = NaN;
S.flags       = {};
S.source      = '';    S.note         = '';

% ---- parameter has no GO-SHIP tolerance defined -------------------------
if isempty(std_)
    S.flags{end+1} = sprintf('no GO-SHIP standard defined for %s in goship_standards.m', S.param);
    return
end
S.units         = std_.units;
S.offset_type   = std_.type;
S.acc_std       = std_.acc;
S.glodap_thresh = std_.glodap;
S.source        = std_.source;
S.note          = std_.note;
switch lower(std_.type)
    case 'additive', S.null_value = 0;
    case 'relative', S.null_value = 1;
end

if isempty(RESULT)
    S.flags{end+1} = 'no crossovers found';
    S.verdict = 'no crossovers';
    return
end

x  = RESULT(:,1);
sd = RESULT(:,2);

% ---- put the offset and its stddev into the scored units ----------------
% additive : already in the parameter's units; null = 0
% relative : ratio r; 100*(r-1) is the percent departure and the stddev of a
%            ratio scales as 100*s (NOT 100*(s-1)); null = 0 percent
switch lower(std_.type)
    case 'additive'
        xs  = x;
        sds = sd;
    case 'relative'
        xs  = 100 .* (x - 1);
        sds = 100 .* sd;
    otherwise
        error('score_xover:type', 'unknown offset type ''%s''', std_.type);
end

% ---- keep usable crossovers --------------------------------------------
ok = isfinite(xs);
nbad_sd = sum(ok & (~isfinite(sds) | sds <= 0));
if nbad_sd > 0
    S.flags{end+1} = sprintf('%d crossover(s) had a missing or zero stddev and were left out', nbad_sd);
end

xs_all = xs(ok);
use = ok & isfinite(sds) & sds > 0;
xw = xs(use);
sw = sds(use);

S.n_xover = numel(xw);
if isempty(xs_all)
    S.flags{end+1} = 'no finite crossover offsets';
    S.verdict = 'no crossovers';
    return
end
if isempty(xw)
    S.flags{end+1} = 'no usable stddevs; cannot form a weighted mean';
    S.verdict = 'not scored';
    S.median_offset = median(xs_all);
    return
end

% ---- WEIGHTED MEAN ------------------------------------------------------
% s_i sets how much each crossover counts
w = 1 ./ sw.^2;
W = sum(w);
S.offset       = sum(xw .* w) / W;
S.offset_abs   = abs(S.offset);
S.wmean_of_abs = sum(abs(xw) .* w) / W;

% ---- 95% CONFIDENCE INTERVAL --------------------------------------------
% width comes from how much the crossovers disagree with each other.
% Reduces to std(x)/sqrt(n) when all the s_i are equal.
n = S.n_xover;
S.se_formal = sqrt(1 / W);                       % what the stdw values imply
if n >= 2
    S.se_spread = sqrt( sum(w .* (xw - S.offset).^2) / ((n-1) * W) );
end

switch S.se_mode
    case 'spread'
        if n >= 2
            S.se    = S.se_spread;
            S.dof   = n - 1;
            S.tcrit = tcrit95(S.dof);
        else
            S.flags{end+1} = ['only 1 crossover: there is no spread to measure, so ' ...
                'there is no confidence interval and the offset cannot be shown to ' ...
                'be real.  Pass se_mode ''stdw'' to fall back to that crossover''s ' ...
                'own stdw instead'];
        end

    case 'stdw'
        if n >= 2
            % the wider of the two, so more crossovers can only widen the
            % interval, never narrow it below what the error bars support
            S.se    = max(S.se_spread, S.se_formal);
            S.dof   = n - 1;
            S.tcrit = tcrit95(S.dof);
        else
            S.se          = S.se_formal;   % = the single crossover's own stdw
            S.dof         = 0;
            S.tcrit       = 1.96;          % z: stdw treated as a known error
            S.formal_only = true;
            S.flags{end+1} = ['only 1 crossover: the interval is 1.96 * that ' ...
                'crossover''s stdw.  stdw is profile scatter, not a standard error ' ...
                'of the offset, so this assumes the reference cruise is unbiased ' ...
                'and will tend to be too narrow - treat any significance as ' ...
                'indicative, not established'];
        end

    otherwise
        error('score_xover:se_mode', ...
            'unknown se_mode ''%s'' (expected ''spread'' or ''stdw'')', S.se_mode);
end

if isfinite(S.se)
    S.ci_halfwidth = S.tcrit * S.se;
    S.ci_lo = S.offset - S.ci_halfwidth;
    S.ci_hi = S.offset + S.ci_halfwidth;
    if n > 1 && n < 4
        S.flags{end+1} = sprintf(['only %d crossovers, so the interval is wide ' ...
            '(t = %.1f) - a small offset will not be resolvable'], n, S.tcrit);
    end
end

% ---- IS IT DISTINGUISHABLE FROM THE NULL? -------------------------------
% null is 0 in scored units for both offset types
if strcmpi(std_.type, 'relative')
    nullstr = '1';
else
    nullstr = '0';
end
if isfinite(S.ci_lo) && isfinite(S.ci_hi)
    S.sig = ~(S.ci_lo <= 0 && S.ci_hi >= 0);
    if S.sig
        S.sig_str = sprintf('distinguishable from %s', nullstr);
    else
        S.sig_str = sprintf('indistinguishable from %s', nullstr);
    end
else
    S.sig = false;
    S.sig_str = 'no interval';
end

% ---- back to native units for reporting ---------------------------------
if strcmpi(std_.type, 'relative')
    S.offset_native = 1 + S.offset / 100;
    S.ci_lo_native  = 1 + S.ci_lo  / 100;
    S.ci_hi_native  = 1 + S.ci_hi  / 100;
else
    S.offset_native = S.offset;
    S.ci_lo_native  = S.ci_lo;
    S.ci_hi_native  = S.ci_hi;
end

% ---- descriptive spread, reported but never scored ----------------------
med = median(xs_all);
S.median_offset = med;
S.min_offset    = min(xs_all);
S.max_offset    = max(xs_all);
if numel(xs_all) >= 2
    S.scatter = 1.4826 * median(abs(xs_all - med));
end
if any(isfinite(sds))
    S.within_std = median(sds(isfinite(sds)));
end

% ---- TIME-SEPARATION DIAGNOSTIC -----------------------------------------
% Does the offset depend on how long before this cruise the reference cruise
% was occupied?  For DIC it should - that is anthropogenic carbon, not bias.
if isfinite(cruise_year) && size(RESULT,2) >= 4
    refyr = RESULT(use, 4);
    fin   = isfinite(refyr);
    if sum(fin) >= 4
        sep = cruise_year - refyr(fin);
        yy  = xw(fin);
        ww  = w(fin);
        if (max(sep) - min(sep)) >= 5      % need a real lever arm in time
            S.sep_min = min(sep);
            S.sep_max = max(sep);
            X   = [ones(numel(sep),1) sep];
            rw  = sqrt(ww);
            Xw_ = bsxfun(@times, X, rw);    % whiten, so backslash does WLS
            yw_ = yy .* rw;
            beta = Xw_ \ yw_;
            resid = yy - X * beta;
            tdof  = numel(sep) - 2;
            if tdof >= 1
                s2  = sum(ww .* resid.^2) / tdof;
                cvb = s2 * inv(Xw_' * Xw_); %#ok<MINV>
                sb  = sqrt(abs(diag(cvb)));
                tt  = tcrit95(tdof);
                S.offset_t0 = beta(1);
                S.trend     = beta(2);
                S.trend_se  = sb(2);
                S.t0_ci_lo  = beta(1) - tt * sb(1);
                S.t0_ci_hi  = beta(1) + tt * sb(1);
                S.trend_sig = abs(beta(2)) > tt * sb(2);
                if S.trend_sig
                    if strcmp(S.param, 'TCARBN')
                        extra = ' - for DIC this is expected (anthropogenic carbon), so quote offset_t0, not offset';
                    else
                        extra = [' - check whether this is a real secular trend or an era-dependent ' ...
                                 'difference in how the reference cruises were calibrated'];
                    end
                    S.flags{end+1} = sprintf(['offset depends on reference-cruise age: %+.3g %s per year ' ...
                        'of separation, so the offset at zero separation is %.3g (95%% CI %.3g to %.3g)%s'], ...
                        S.trend, S.units, S.offset_t0, S.t0_ci_lo, S.t0_ci_hi, extra);
                end
            end
        end
    end
end

% ---- ACCURACY SCORE against the GO-SHIP tolerance -----------------------
S.acc_score = ladder(S.offset_abs, std_.acc);
S.verdict   = build_verdict(S, std_.acc, nullstr);

% ---- worst offending reference cruise ----------------------------------
if ~isempty(ID)
    idx = find(ok);
    [~, k] = max(abs(xs(idx)));
    S.worst_offset = xs(idx(k));
    if size(ID,1) >= idx(k)
        S.worst_ref = strtrim(ID(idx(k), :));
    end
end

% ---- context flag: GLODAP adjustment threshold --------------------------
if isfinite(std_.glodap) && isfinite(S.offset_abs) && S.offset_abs > std_.glodap
    S.flags{end+1} = sprintf('offset exceeds the GLODAP adjustment threshold (%g %s)', ...
        std_.glodap, std_.units);
end

end % score_xover


% ---------------------------------------------------------------------------
function V = build_verdict(S, tol, nullstr)
% Plain-language summary, judged on the CONFIDENCE INTERVAL rather than on the
% point estimate.
%
% An earlier version thresholded abs(offset) against the tolerance, so an offset
% a hair over - say 0.00208 against a 0.00200 standard - was reported as
% "exceeds standard" even when most of its interval sat below the standard.
% That overstates what the data support.  The comparison is now between the
% whole interval and +/-tol, which gives three honest outcomes: the offset is
% confidently inside the standard, confidently outside it, or not resolved
% against it.
if ~isfinite(S.offset)
    V = 'not scored'; return
end
if ~isfinite(S.ci_lo)
    V = 'single crossover, no interval'; return
end
if ~S.sig
    V = sprintf('indistinguishable from %s', nullstr); return
end
if ~isfinite(tol) || tol <= 0
    V = sprintf('distinguishable from %s', nullstr); return
end

% The interval excludes the null, so its endpoints share a sign and these
% bracket the offset magnitudes the data are consistent with.
lo_abs = min(abs(S.ci_lo), abs(S.ci_hi));
hi_abs = max(abs(S.ci_lo), abs(S.ci_hi));

if hi_abs <= tol
    V = 'resolvably nonzero, whole CI within standard';
elseif lo_abs >= tol
    V = 'nonzero, exceeds standard';
else
    V = 'nonzero, straddles the standard';
end
end


% ---------------------------------------------------------------------------
function s = ladder(metric, tol)
% 1/2/3/5x ladder, same as score_accuracy in the Python CTD-vs-bottle scripts
if ~isfinite(metric) || ~isfinite(tol) || tol <= 0
    s = NaN; return
end
m = abs(metric) / tol;
if     m <= 1, s = 5;
elseif m <= 2, s = 4;
elseif m <= 3, s = 3;
elseif m <= 5, s = 2;
else,          s = 1;
end
end


% ---------------------------------------------------------------------------
function t = tcrit95(dof)
% Two-sided 95% critical value of Student's t.
% Tabulated so the toolbox keeps working without the Statistics Toolbox
% (tinv), consistent with the 2021 rewrite that removed nanmean/nansum.
T = [12.7062 4.3027 3.1824 2.7764 2.5706 2.4469 2.3646 2.3060 2.2622 2.2281 ...
      2.2010 2.1788 2.1604 2.1448 2.1314 2.1199 2.1098 2.1009 2.0930 2.0860 ...
      2.0796 2.0739 2.0687 2.0639 2.0595 2.0555 2.0518 2.0484 2.0452 2.0423];
if ~isfinite(dof) || dof < 1
    t = 1.96;
elseif dof <= 30
    t = T(round(dof));
else
    % interpolate in 1/dof, which is very nearly linear, down to z at 1/dof = 0
    dk = [30 40 50 60 80 100 120 1e12];
    tk = [2.0423 2.0211 2.0086 2.0003 1.9901 1.9840 1.9799 1.9600];
    t  = interp1(1./dk, tk, 1/dof, 'linear');
end
end
