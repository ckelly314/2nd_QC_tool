function S = GOSHIP_scorecard(resultdir, params, expocode, ordin, masterfile, tag, se_mode)
% GOSHIP_SCORECARD  Summarise a cruise's 2QC crossover offsets with 95% CIs.
%
%   S = GOSHIP_SCORECARD(RESULTDIR, PARAMS, EXPOCODE, ORDIN, MASTERFILE)
%
%   Reads the <param>_Xresults.mat / <param>_XID.mat files that sec_QC.m wrote,
%   forms the weighted mean offset and its 95% confidence interval for each
%   parameter (see score_xover.m), prints a summary to the command window, and
%   writes three things:
%
%     <RESULTDIR>/<EXPOCODE>_GOSHIP_offsets<TAG>.csv  this cruise, one row/param
%     <RESULTDIR>/<EXPOCODE>_GOSHIP_offsets<TAG>.png  offsets with CIs
%     <MASTERFILE>                                    one row per cruise x param,
%                                                     accumulated across runs
%
%   The master table is the one to point at the Atlas.  Each run upserts its own
%   rows - matching (expocode, param, surface, mindepth, maxdist) rows are
%   replaced, everything else is left alone - so it fills in cruise by cruise and
%   re-running a cruise updates it in place rather than duplicating it.
%
%   INPUT
%     RESULTDIR  the timestamped results directory, e.g.
%                goshipxovers/33RO20230413/XoverRESULTS_DENSITY/1500m_2degrees/2026-08-06
%                If it does not exist, the most recent date-stamped
%                subdirectory of its parent is used instead.
%     PARAMS     cell array of parameter names as given to the toolbox
%     EXPOCODE   expocode of the cruise being QC'd
%     ORDIN      optional 14-element surface vector from the run script
%                (1 = sigma-4, 2 = pressure), so the master table records which
%                surface each parameter was actually crossed over on.  Without
%                it, the surface is inferred from RESULTDIR, with SALNTY and
%                CTDSAL known to be forced onto pressure by the toolbox.
%     MASTERFILE optional path to the cross-cruise table.  Default is
%                goshipxovers/GOSHIP_crossover_summary.csv, alongside the cruise
%                folders.  GSrun_2QC_toolbox_without_GUI.m passes a different
%                path so its N2O-reference runs accumulate in their own table
%                and never collide with the GLODAP-reference rows.
%     TAG        optional suffix on the per-cruise CSV and PNG filenames.
%                Default '' gives <EXPOCODE>_GOSHIP_offsets.csv, as before.
%                GSrun_2QC_toolbox_without_GUI.m passes '_N2Oref' so that, when
%                its 'crossover' is set to the cruise expocode and its output
%                therefore lands in the same directory as the GLODAP run, it
%                does not overwrite the GLODAP summary.
%     SE_MODE    'spread' (default) or 'stdw', passed to score_xover.  'stdw'
%                falls back to the crossovers' own weighted standard deviations
%                where the spread cannot be estimated, so a single crossover
%                still gets an interval.  GSrun_2QC_toolbox_without_GUI.m passes
%                'stdw' because its reference set is small; the GLODAP script
%                leaves it at the default.
%
%   OUTPUT
%     S          struct array, one element per parameter (see score_xover.m)
%
%   Standalone use - summarise a run you did earlier:
%       GOSHIP_scorecard('goshipxovers/33RO20230413/XoverRESULTS_DENSITY/1500m_2degrees/2026-08-06', ...
%                        {'SALNTY','OXYGEN','NITRAT','THETA'}, '33RO20230413');
%
%   Colette Kelly, 2026
%   Requires: goship_standards.m, score_xover.m

if nargin < 3 || isempty(expocode), expocode = 'cruise'; end
if nargin < 4, ordin = []; end
if nargin < 5 || isempty(masterfile)
    masterfile = fullfile('goshipxovers', 'GOSHIP_crossover_summary.csv');
end
if nargin < 6 || isempty(tag), tag = ''; end
if nargin < 7 || isempty(se_mode), se_mode = 'spread'; end
if nargin < 2 || isempty(params)
    params = {'SALNTY','OXYGEN','THETA','NITRAT','CTDSAL','CTDOXY','TCARBN'};
end
if ischar(params), params = {params}; end

% ---- locate the results directory ---------------------------------------
resultdir = find_resultdir(resultdir);
if isempty(resultdir)
    warning('GOSHIP_scorecard:nodir', ...
        'Could not find the crossover results directory - nothing to summarise.');
    S = [];
    return
end
run_meta = parse_resultdir(resultdir);

% ---- 2QC toolbox file-stem for each parameter ---------------------------
% positions 1-14 are the GLODAP branch; position 15 (N2O) only exists in the
% GS* branch, which crosses against the GO-SHIP N2O reference set
data_PARAM = {'TCARBN','ALKALI','OXYGEN','NITRAT','PHSPHT','SILCAT','SALNTY', ...
              'CTDSAL','CTDOXY','PH','THETA','DOC','CFC_11','CFC_12','N2O'};
file_stem  = {'tco2','alk','oxygen','nitrate','phosphate','silicate','salinity', ...
              'ctdsalinity','ctdoxygen','phts','theta','Doc','cfc11','cfc12','n2o'};

% ---- summarise every requested parameter --------------------------------
S = [];
for i = 1:numel(params)
    pn = upper(strtrim(params{i}));
    k  = find(strcmp(pn, data_PARAM), 1);
    if isempty(k)
        fprintf('  %-8s  skipped - not a 2QC toolbox parameter\n', pn);
        continue
    end

    fres = fullfile(resultdir, [file_stem{k} '_Xresults.mat']);
    fid_ = fullfile(resultdir, [file_stem{k} '_XID.mat']);
    if exist(fres, 'file') ~= 2
        fprintf('  %-8s  skipped - %s not found\n', pn, fres);
        continue
    end

    R = load(fres);
    RESULT = [];
    if isfield(R, 'RESULT'), RESULT = R.RESULT; end

    ID = [];
    if exist(fid_, 'file') == 2
        Q = load(fid_);
        if isfield(Q, 'ID'), ID = Q.ID; end
    end

    s = score_xover(pn, RESULT, ID, expocode_year(expocode), se_mode);
    s.expocode  = expocode;
    s.resultdir = resultdir;
    s.run_date  = run_meta.run_date;
    s.mindepth  = run_meta.mindepth;
    s.maxdist   = run_meta.maxdist;
    s.surface   = surface_for(pn, k, ordin, run_meta.surface);
    if isempty(S), S = s; else, S(end+1) = s; end %#ok<AGROW>
end

if isempty(S)
    warning('GOSHIP_scorecard:noresults', ...
        'No crossover result files found in %s', resultdir);
    return
end

% ---- print, write, plot -------------------------------------------------
print_summary(S, expocode, resultdir);

csvfile = fullfile(resultdir, [expocode '_GOSHIP_offsets' tag '.csv']);
try
    write_cruise_csv(S, csvfile);
    fprintf('  wrote %s\n', csvfile);
catch ME
    warning('GOSHIP_scorecard:csv', 'Could not write the cruise CSV: %s', ME.message);
end

try
    nrow = update_master_table(S, masterfile);
    fprintf('  updated %s  (%d rows total)\n', masterfile, nrow);
catch ME
    warning('GOSHIP_scorecard:master', 'Could not update the master table: %s', ME.message);
end

pngfile = fullfile(resultdir, [expocode '_GOSHIP_offsets' tag '.png']);
try
    plot_offsets(S, expocode, pngfile);
    fprintf('  wrote %s\n', pngfile);
catch ME
    warning('GOSHIP_scorecard:fig', 'Could not make the figure: %s', ME.message);
end
fprintf('\n');

end % GOSHIP_scorecard


% =========================================================================
function d = find_resultdir(d)
% Use the directory as given if it exists; otherwise fall back to the most
% recent yyyy-mm-dd subdirectory of its parent (guards against a run that
% crossed midnight, or summarising an older run after the fact).
if exist(d, 'dir') == 7
    return
end
parent = fileparts(d);
if exist(parent, 'dir') ~= 7
    d = '';
    return
end
L = dir(parent);
best = '';
for i = 1:numel(L)
    if ~L(i).isdir, continue; end
    nm = L(i).name;
    if numel(nm) == 10 && ~isempty(regexp(nm, '^\d{4}-\d{2}-\d{2}$', 'once'))
        if isempty(best) || datenum(nm, 'yyyy-mm-dd') > datenum(best, 'yyyy-mm-dd')
            best = nm;
        end
    end
end
if isempty(best)
    d = '';
else
    d = fullfile(parent, best);
    fprintf('  (using most recent results directory: %s)\n', d);
end
end


% =========================================================================
function y = expocode_year(expocode)
% Decimal year of the cruise, from the WOCE expocode (4-char ship/country code
% then YYYYMMDD).  Used for the time-separation diagnostic in score_xover.
% Returns NaN if the expocode does not parse, which just skips that diagnostic.
y = NaN;
tok = regexp(expocode, '^\w{4}(\d{4})(\d{2})(\d{2})', 'tokens', 'once');
if isempty(tok), return; end
yy = str2double(tok{1}); mm = str2double(tok{2}); dd = str2double(tok{3});
if ~isfinite(yy) || yy < 1900 || yy > 2100, return; end
if ~isfinite(mm) || mm < 1 || mm > 12, mm = 7; end
if ~isfinite(dd) || dd < 1 || dd > 31, dd = 1; end
y = yy + (datenum(yy,mm,dd) - datenum(yy-1,12,31)) / 365.25;
end


% =========================================================================
function m = parse_resultdir(d)
% Pull run settings back out of .../<Y>/<mindepth>m_<maxdist>degrees/<date>
m = struct('run_date','', 'mindepth',NaN, 'maxdist',NaN, 'surface','unknown');
parts = strsplit(strrep(d, '\', '/'), '/');
parts = parts(~cellfun(@isempty, parts));
if numel(parts) >= 1, m.run_date = parts{end}; end
if numel(parts) >= 2
    tok = regexp(parts{end-1}, '^(\d+)m_([\d\.]+)degrees$', 'tokens', 'once');
    if ~isempty(tok)
        m.mindepth = str2double(tok{1});
        m.maxdist  = str2double(tok{2});
    end
end
if numel(parts) >= 3
    if     ~isempty(strfind(upper(parts{end-2}), 'DENSITY'))  %#ok<STREMP>
        m.surface = 'density';
    elseif ~isempty(strfind(upper(parts{end-2}), 'PRESSURE')) %#ok<STREMP>
        m.surface = 'pressure';
    end
end
end


% =========================================================================
function s = surface_for(pn, k, ordin, dirsurface)
% Which surface this parameter was actually crossed over on.
if ~isempty(ordin) && numel(ordin) >= k && isfinite(ordin(k))
    if ordin(k) == 2, s = 'pressure'; else, s = 'density'; end
    return
end
% no ordin supplied: the toolbox forces the salinities onto pressure whatever
% y_param says, so those two are known regardless
if any(strcmp(pn, {'SALNTY','CTDSAL'}))
    s = 'pressure';
else
    s = dirsurface;
end
end


% =========================================================================
function print_summary(S, expocode, resultdir)

line = repmat('=', 1, 112);
fprintf('\n%s\n', line);
fprintf('GO-SHIP CROSSOVER OFFSETS   %s\n', expocode);
fprintf('%s\n', resultdir);
fprintf('%s\n', line);
fprintf('OFFSET   weighted mean over N reference-cruise crossovers.  Each crossover is\n');
fprintf('         weighted by 1/stdw^2, so the tighter ones count for more.\n');
fprintf('95%% CI   offset +/- t(0.975, N-1) * se, where se measures how much the N\n');
fprintf('         crossovers disagree with each other.  If they all had the same stdw,\n');
fprintf('         se would be exactly std(offsets)/sqrt(N).\n');
fprintf('ACC      1-5 vs the GO-SHIP accuracy standard: 5 <=1x | 4 <=2x | 3 <=3x | 2 <=5x | 1 >5x\n');
fprintf('%s\n', line);

hdr = sprintf('%-8s %-8s %4s %12s %24s %10s %5s  %s', ...
    'PARAM','UNITS','N','OFFSET','95% CI','(1x std)','ACC','NULL');
fprintf('%s\n', hdr);
fprintf('%s\n', repmat('-', 1, 112));

for i = 1:numel(S)
    s  = S(i);
    nd = decimals(s.acc_std);
    fprintf('%-8s %-8s %4s ', s.param, s.units, num2str(s.n_xover));
    fprintf(['%12.' num2str(nd) 'f'], s.offset);
    if isfinite(s.ci_lo)
        ci = sprintf(['[%+.' num2str(nd) 'f, %+.' num2str(nd) 'f]'], s.ci_lo, s.ci_hi);
    else
        ci = '(none)';
    end
    fprintf(' %24s', ci);
    fprintf([' %10.' num2str(nd) 'f'], s.acc_std);
    fprintf(' %5s  %s\n', numstr(s.acc_score), s.sig_str);
end

fprintf('%s\n', repmat('-', 1, 112));
for i = 1:numel(S)
    s = S(i);
    fprintf('  %-8s %s', s.param, s.verdict);
    if strcmpi(s.offset_type, 'relative') && isfinite(s.offset_native)
        fprintf('   |  ratio %.4f', s.offset_native);
        if isfinite(s.ci_lo_native)
            fprintf(' [%.4f, %.4f]', s.ci_lo_native, s.ci_hi_native);
        end
    end
    if isfinite(s.se)
        fprintf('   |  se %.*f on %d crossover', decimals(s.acc_std), s.se, s.n_xover);
        if s.n_xover ~= 1, fprintf('s'); end
        if s.formal_only, fprintf(' (formal, from stdw)'); end
    end
    fprintf('\n');
    if s.trend_sig
        nd = decimals(s.acc_std);
        fprintf('           drift %+.3g %s per year of separation over %.0f to %.0f yr; ', ...
            s.trend, s.units, s.sep_min, s.sep_max);
        fprintf('at zero separation %.*f [%.*f, %.*f]\n', ...
            nd, s.offset_t0, nd, s.t0_ci_lo, nd, s.t0_ci_hi);
    end
end

% notes and warnings
any_note = false;
for i = 1:numel(S)
    for j = 1:numel(S(i).flags)
        if ~any_note, fprintf('\nNOTES\n'); any_note = true; end
        fprintf('  ! %-8s %s\n', S(i).param, S(i).flags{j});
    end
end
for i = 1:numel(S)
    if isfinite(S(i).offset_abs) && isfinite(S(i).wmean_of_abs) && ...
            S(i).wmean_of_abs > 2 * max(S(i).offset_abs, eps)
        if ~any_note, fprintf('\nNOTES\n'); any_note = true; end
        nd = decimals(S(i).acc_std);
        fprintf(['  ! %-8s offsets disagree in sign: weighted mean of |offset| ' ...
                 'is %.*f but the weighted mean is only %.*f\n'], ...
                 S(i).param, nd, S(i).wmean_of_abs, nd, S(i).offset_abs);
    end
end
if any(strcmp({S.param}, 'THETA'))
    fprintf(['\n  THETA is potential temperature vs GLODAP G2theta, not CTDTMP - read it as a\n' ...
             '  consistency check rather than a thermometer calibration.\n']);
end
if any(strcmp({S.param}, 'TCARBN'))
    fprintf(['  TCARBN accumulates anthropogenic carbon between cruise years, so part of any\n' ...
             '  offset is real.  Check the reference-cruise years before calling it a bias.\n']);
end
if any(strcmp({S.param}, 'N2O'))
    fprintf(['  N2O is judged against 10%% (Wilson et al. 2018 interlaboratory), an order of\n' ...
             '  magnitude looser than every other row.  A 5/5 there means "within inter-lab\n' ...
             '  reproducibility", not "well calibrated" - read the CI, not the score.\n']);
end
fprintf('%s\n', line);
end


% =========================================================================
function hdr = summary_header()
hdr = ['expocode,param,surface,mindepth_m,maxdist_deg,' ...
       'run_date,n_xover,offset_type,units,' ...
       'offset,ci95_lo,ci95_hi,ci95_halfwidth,se,se_mode,se_spread,se_formal,formal_only,tcrit,dof,' ...
       'null_value,distinguishable_from_null,' ...
       'offset_native,ci95_lo_native,ci95_hi_native,' ...
       'cruise_year,trend_per_yr_separation,trend_se,trend_significant,' ...
       'offset_at_zero_separation,t0_ci95_lo,t0_ci95_hi,sep_min_yr,sep_max_yr,' ...
       'accuracy_standard,accuracy_score,verdict,' ...
       'glodap_threshold,offset_robust_scatter,median_offset,min_offset,max_offset,' ...
       'wmean_of_abs_offsets,worst_ref_cruise,worst_offset,flags'];
end


% =========================================================================
function row = summary_row(s)
% One CSV line.  The first five fields are the upsert key and are written
% unquoted so update_master_table can match on them with a plain string compare.
row = sprintf('%s,%s,%s,%s,%s,', s.expocode, s.param, s.surface, ...
    g(s.mindepth), g(s.maxdist));
row = [row sprintf('%s,%d,%s,%s,', s.run_date, s.n_xover, s.offset_type, s.units)];
row = [row sprintf('%s,%s,%s,%s,', g(s.offset), g(s.ci_lo), g(s.ci_hi), g(s.ci_halfwidth))];
row = [row sprintf('%s,%s,%s,%s,%s,%s,%s,', g(s.se), s.se_mode, g(s.se_spread), ...
                   g(s.se_formal), bstr(s.formal_only), g(s.tcrit), g(s.dof))];
row = [row sprintf('%s,%s,', g(s.null_value), bstr(s.sig))];
row = [row sprintf('%s,%s,%s,', g(s.offset_native), g(s.ci_lo_native), g(s.ci_hi_native))];
row = [row sprintf('%s,%s,%s,%s,', g(s.cruise_year), g(s.trend), g(s.trend_se), bstr(s.trend_sig))];
row = [row sprintf('%s,%s,%s,%s,%s,', g(s.offset_t0), g(s.t0_ci_lo), g(s.t0_ci_hi), ...
                                      g(s.sep_min), g(s.sep_max))];
row = [row sprintf('%s,%s,%s,', g(s.acc_std), g(s.acc_score), q(s.verdict))];
row = [row sprintf('%s,%s,%s,%s,%s,', g(s.glodap_thresh), g(s.scatter), ...
                                      g(s.median_offset), g(s.min_offset), g(s.max_offset))];
row = [row sprintf('%s,%s,%s,%s', g(s.wmean_of_abs), q(s.worst_ref), g(s.worst_offset), ...
                                  q(strjoin(s.flags, '; ')))];
end


% =========================================================================
function write_cruise_csv(S, csvfile)
f = fopen(csvfile, 'w');
if f < 0, error('cannot open %s for writing', csvfile); end
c = onCleanup(@() fclose(f));
fprintf(f, '%s\n', summary_header());
for i = 1:numel(S)
    fprintf(f, '%s\n', summary_row(S(i)));
end
end


% =========================================================================
function nrow = update_master_table(S, masterfile)
% Upsert this cruise's rows into the cross-cruise table.
%
% Key = the first five fields (expocode, param, surface, mindepth, maxdist).
% Existing rows with a matching key are dropped and replaced by the new ones;
% every other row is carried through untouched.  So running a cruise twice
% updates it in place, and running a different cruise appends.

d = fileparts(masterfile);
if ~isempty(d) && exist(d, 'dir') ~= 7
    mkdir(d);
end

newrows = cell(numel(S),1);
newkeys = cell(numel(S),1);
for i = 1:numel(S)
    newrows{i} = summary_row(S(i));
    newkeys{i} = rowkey(newrows{i});
end

keep = {};
if exist(masterfile, 'file') == 2
    fin = fopen(masterfile, 'r');
    if fin < 0, error('cannot read %s', masterfile); end
    ln = fgetl(fin);
    isfirst = true;
    while ischar(ln)
        if isfirst
            isfirst = false;                 % drop the old header, rewritten below
        elseif ~isempty(strtrim(ln)) && ~any(strcmp(rowkey(ln), newkeys))
            keep{end+1} = ln; %#ok<AGROW>
        end
        ln = fgetl(fin);
    end
    fclose(fin);
end

allrows = [keep(:); newrows(:)];

% sort by expocode then param so the table stays readable as it grows
if ~isempty(allrows)
    keys = cell(numel(allrows),1);
    for i = 1:numel(allrows)
        p = strsplit(allrows{i}, ',');
        if numel(p) >= 2
            keys{i} = [p{1} '|' p{2}];
        else
            keys{i} = allrows{i};
        end
    end
    [~, ord] = sort(keys);
    allrows = allrows(ord);
end

fout = fopen(masterfile, 'w');
if fout < 0, error('cannot open %s for writing', masterfile); end
c = onCleanup(@() fclose(fout));
fprintf(fout, '%s\n', summary_header());
for i = 1:numel(allrows)
    fprintf(fout, '%s\n', allrows{i});
end
nrow = numel(allrows);
end


% =========================================================================
function k = rowkey(row)
% First five comma-separated fields (expocode, param, surface, mindepth,
% maxdist).  Safe to split naively because those five are always written
% unquoted and never contain a comma.
p = strsplit(row, ',');
if numel(p) >= 5
    k = sprintf('%s|%s|%s|%s|%s', p{1}, p{2}, p{3}, p{4}, p{5});
else
    k = row;
end
end


% =========================================================================
function plot_offsets(S, expocode, pngfile)
% Offset with its 95% CI, normalised to the GO-SHIP accuracy standard so every
% parameter shares one axis.  Null at 0, standard at +/-1.

n = numel(S);
val = nan(1,n); lo = nan(1,n); hi = nan(1,n); names = cell(1,n);
sig = false(1,n); formal = false(1,n);
for i = 1:n
    names{i} = S(i).param;
    t = S(i).acc_std;
    if isfinite(S(i).offset) && isfinite(t) && t > 0
        val(i) = S(i).offset / t;
        if isfinite(S(i).ci_lo)
            lo(i) = S(i).ci_lo / t;
            hi(i) = S(i).ci_hi / t;
        end
        sig(i)    = S(i).sig;
        formal(i) = S(i).formal_only;
    end
end

fh = figure('visible', 'off', 'color', 'w', 'position', [100 100 900 480]);
ax = axes('parent', fh); hold(ax, 'on');

ymax = max([3, 1.25*max(abs([lo hi val 1.5]))]);
patch([-1 1 1 -1], [0.3 0.3 n+0.7 n+0.7], [0.85 0.93 0.85], ...
      'edgecolor', 'none', 'parent', ax);
plot(ax, [0 0], [0.3 n+0.7], 'k-', 'linewidth', 1.2);
for v = [-1 1]
    plot(ax, [v v], [0.3 n+0.7], 'k--', 'linewidth', 0.8);
end

for i = 1:n
    if ~isfinite(val(i)), continue; end
    if sig(i), col = [0.75 0.25 0.15]; else, col = [0.15 0.35 0.65]; end
    % a single-crossover interval is built from that crossover's own stdw
    % rather than from agreement between crossovers - draw it dashed, and
    % leave the marker hollow, so it never reads as equivalent evidence
    if formal(i), ls = '--'; else, ls = '-'; end
    if isfinite(lo(i))
        plot(ax, [lo(i) hi(i)], [i i], ls, 'color', col, 'linewidth', 2.5);
        plot(ax, [lo(i) lo(i)], i+[-0.13 0.13], '-', 'color', col, 'linewidth', 1.5);
        plot(ax, [hi(i) hi(i)], i+[-0.13 0.13], '-', 'color', col, 'linewidth', 1.5);
    end
    if formal(i)
        plot(ax, val(i), i, 'o', 'markerfacecolor', 'w', 'markeredgecolor', col, ...
            'markersize', 8, 'linewidth', 2);
    else
        plot(ax, val(i), i, 'o', 'markerfacecolor', col, 'markeredgecolor', 'w', ...
            'markersize', 8, 'linewidth', 1);
    end
    if formal(i)
        lbl = sprintf(' n=%d, formal', S(i).n_xover);
    else
        lbl = sprintf(' n=%d', S(i).n_xover);
    end
    text(ymax*0.98, i, lbl, 'parent', ax, 'fontsize', 9, ...
        'horizontalalignment', 'right', 'color', [0.4 0.4 0.4]);
end

set(ax, 'ylim', [0.3 n+0.7], 'xlim', [-ymax ymax], 'ytick', 1:n, ...
        'yticklabel', names, 'ydir', 'reverse', 'box', 'on', 'tickdir', 'in', ...
        'layer', 'top', 'fontsize', 11);
xlabel(ax, 'offset / GO-SHIP accuracy standard   (shaded band = within standard)', ...
    'fontsize', 11);
if any(formal)
    subt = 'red = distinguishable from null;  dashed/hollow = 1 crossover, formal interval';
else
    subt = 'red = distinguishable from null';
end
title(ax, sprintf('%s  |  weighted mean crossover offset, 95%% CI  |  %s', ...
    expocode, subt), 'fontsize', 12, 'fontweight', 'bold');

set(fh, 'paperpositionmode', 'auto');
print(fh, '-dpng', '-r200', pngfile);
close(fh);
end


% =========================================================================
function d = decimals(tol)
% number of decimal places to print, from the size of the tolerance
if ~isfinite(tol) || tol <= 0
    d = 4;
else
    d = max(2, min(6, ceil(-log10(tol)) + 2));
end
end

function t = numstr(v)
if isempty(v) || ~isfinite(v), t = '-'; else, t = sprintf('%d', round(v)); end
end

function t = g(v)
if isempty(v) || ~isfinite(v), t = ''; else, t = sprintf('%.6g', v); end
end

function t = bstr(v)
if v, t = 'yes'; else, t = 'no'; end
end

function t = q(str)
if isempty(str), t = ''; return; end
t = ['"' strrep(str, '"', '""') '"'];
end
