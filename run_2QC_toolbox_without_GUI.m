
% run_2QC_toolbox_without_GUI.m
%
% RUN_2QC_TOOLBOX_WITHOUT_GUI MATLAB code for the 2QC toolbox
%
% This is a MATLAB code to initialize the 2QC toolbox without using a GUI
%
% NB!!! READ THIS CAREFULLY!
% Before running the 2QC toolbox you have to convert your data into a
% matlab file (.mat).  This file MUST have the following variable names (case sensitive):
% NAMES={EXPOCODE; STNNBR*; CASTNO; SAMPNO; BTLNBR; BTLNBR_FLAG_W;
%        DATE; TIME; LATITUDE*; LONGITUDE*; DEPTH; CTDPRS*; CTDTMP*;
%        CTDSAL*;  CTDSAL_FLAG_W*; SALNTY; SALNTY_FLAG_W; OXYGEN;
%        OXYGEN_FLAG_W; SILCAT; SILCAT_FLAG_W; NITRAT; NITRAT_FLAG_W;
%        PHSPHT; PHSPHT_FLAG_W; ALKALI; ALKALI_FLAG_W; TCARBN;
%        TCARBN_FLAG_W; CTDOXY; CTDOXY_FLAG_W; PH_SWS; PH_SWS_FLAG_W;
%        PH_TMP; PH_TMP_FLAG_W; PH_TOT; PH_TOT_FLAG_W; PH; PH_FLAG_W;
%        THETA; DOC; DOC_FLAG_W; CFC_11; CFC_11_FLAG_W; CFC_12; CFC_12_FLAG_W};
% Names with a * must be included (regarding salinities you must include
% one - either ctd salinity or bottle salinity - in order to calculate sigma-4).
% All others are optional (but you must of course include at least one parameter and its flags).
% The .mat file MUST be named by the cruise EXPOCODE.
%
%
%
% Below you will have to define the following things:
%        1) Paths to the m_map toolbox, the seawater toolbox, and the 2QC toolbox
%        2) Path to the reference data: This is the path to the directory where the
%        reference data set is saved (both the reference data file and the
%        look-up-table for cruise numbers)
%        3) Name of the data folder: This is your path to a cruise folder
%        with one data file (.mat) inside.
%        Note that all cruise folders must be named
%        by the EXPOCODE of the cruise it contains and the data file must have
%        the same name as the folder (ie ALSO the EXPOCODE).  The 2QC toolbox uses
%        the name of this folder to name all figures and files that are
%        generated so make sure it is correct!
%        4) Minimum depth of the crossover: default is 1500 m
%        5) Maximum distance for the crossover: default is 2 degrees
%        6) Choose which surface to do the crossovers on.  Default is
%        density (i.e. sigma4) but you can also choose pressure.  Note that
%        the toolbox automatically sets the surface to pressure when doing
%        crossovers on the salinity parameters (SALNTY and CTDSAL)
%        regardless of what you choose here
%        7) Write in all the parameters (at least one) you want to run the 2QC
%        toolbox for.
%
% NB! Once the toolbox is started you will be asked to define your domain
% by clicking twice on a map.  The clicks should define the top left and
% bottom right corners of a bounding box covering your cruise track +/- 5
% degrees in all directions.
%
% This 2QC toolbox calls the following subscripts and functions:
%   1) toolbox_2QC - loads the data, removes flagged data, removes -999,
%   prepares input files for sec_QC
%   2) define_domain - creates a clickable map on which you define the
%   boundaries within which the toolbox will search for crossovers
%   3) sec_QC - identifies crossovers and make a summary offset figure
%   4) load_global_refdata - loads the data from the reference data file
%   5) xover_2ndQC - performs the crossover analysis
%   6) matching - used by xover_2ndQC in the crossover analysis
%   7) meanprofile - used by xover_2ndQC in the crossover analysis
%   8) intprofile - used by xover_2ndQC in the crossover analysis
%   9) Xover_subplot - creates a summary figure of all offsets found during
%   the crossover analysis
%   10) posfig, xticklabel_rotate - make the figures look nicer
% Make sure all of them are in the 2QC toolbox folder
%
% ---------------------------------------------------------------------------
% GO-SHIP OFFSET SUMMARY PLUG-IN (added 2026, Colette Kelly)
% ---------------------------------------------------------------------------
% After the crossover analysis finishes, this script now summarises the results
% against the GO-SHIP measurement standards (Hood 2010, IOCCP Report No. 14).
% For each parameter it reports:
%
%   OFFSET   the weighted mean crossover offset over the N reference cruises,
%            each crossover weighted by 1/stdw^2 so the tighter ones count more
%   95% CI   offset +/- t(0.975, N-1) * se, where se measures how much the N
%            crossovers disagree with each other.  This is what tells you
%            whether the offset is statistically distinguishable from zero
%            (additive parameters) or from one (multiplicative ones).
%   ACC      a 1-5 mark on the offset against the GO-SHIP accuracy standard
%
% It also maintains a cross-cruise table, goshipxovers/GOSHIP_crossover_summary.csv,
% with one row per cruise x parameter.  Each run upserts its own rows, so the
% table fills in as you work through the cruise list, and re-running a cruise
% updates it in place instead of duplicating it.
%
% It adds three files to the toolbox folder:
%   goship_standards.m  the accuracy tolerances, in one editable place
%   score_xover.m       weighted mean and confidence interval for one parameter
%   GOSHIP_scorecard.m  loads the saved results, prints/writes/plots
%
% Nothing in the original toolbox functions was changed.  Set
% RUN_GOSHIP_SCORECARD = false below to turn the plug-in off.
% ---------------------------------------------------------------------------

% Siv Lauvset 2013-10-21
% last modified 2015-07-28 (Siv Lauvset)
%
% Bug reports: siv.lauvset@uib.no

clear all;close all

%% USER DEFINED INPUT - CHANGE AS APPROPRIATE

% you have to add the pathway to the m-map and seawater toolboxes, as well as the 2QC toolbox
% if you have these pathways saved in your matlab search path already you
% can comment out this section or simply ignore it (in the latter case you will get a warning in your matlab command window)
addpath '/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/code/m_map'; warning off
addpath '/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/code/seawater_ver3_3.1'; warning off
addpath '/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/code/2nd_QC_tool'; warning off

ref_path='/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/data/GLODAP';

% The name of your data folder MUST be an expocode (12 digit alphanumeric
% string, eg 06MS20081031).  The data file MUST have the exact same name as
% the folder it is placed in (ie. the expocode of the cruise)

data_folder='/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/code/2nd_QC_tool/goshipxovers/29AH20120622';  % DO NOT INCLUDE A FILE SEPARATOR ( \ OR /) AT THE END OF THE PATH!

% change the default minimum depth and maximum distance only when you have good reason to believe it is necessary
% results will be saved in a different folder if you change one or both of these
mindepth=1500;
maxdist=2;

% you can do the crossover analysis on either density surfaces (default) or on pressure surfaces
% if you know that density surfaces will not work (eg the region is very homoneneous or there are temporal trends in salinity change this to 'pressure'
% If you are unsure and want to compare results you can run the same cruise twice with different y-param and the data will be saved in different folders
y_param='density (i.e. sigma4)';
% y_param='pressure';

% default is to run all standard parameters (TCARBN, ALKALI, OXYGEN,NITRAT, PHSPHT, SILCAT, SALNTY, CTDSAL, CTDOXY)
% if you do not want to run all, then remove those that do not apply
% DO NOT CHANGE THE VARIABLE NAMES
% DO NOT ADD VARIABLE NAMES
% param={'TCARBN', 'ALKALI', 'OXYGEN', 'NITRAT', 'PHSPHT', 'SILCAT', 'SALNTY', 'CTDSAL', 'CTDOXY','PH','THETA'};
param={'SALNTY', 'OXYGEN', 'THETA', 'NITRAT', 'CTDSAL', 'CTDOXY', 'TCARBN'};

%% GO-SHIP PLUG-IN SETTINGS ----------------------------------------------
% Summarise the crossover offsets against the GO-SHIP standards when the run
% finishes.  Edit the tolerances in goship_standards.m.
RUN_GOSHIP_SCORECARD = true;

% Where the cross-cruise summary table lives.  One row per cruise x parameter,
% upserted on every run, so it accumulates as you work through the cruise list.
GOSHIP_MASTER_TABLE = fullfile('goshipxovers', 'GOSHIP_crossover_summary.csv');

% Drop any parameter that is not actually in the cruise .mat file, or that is
% present but entirely fill/NaN, before the crossover analysis starts.
% Without this, asking for a parameter the cruise does not carry (TCARBN on a
% cruise with no DIC, say) throws inside toolbox_2QC and takes the whole run
% down with it - and since TCARBN is p=1 it would do so before anything else ran.
GOSHIP_SKIP_MISSING_PARAMS = true;

% Run THETA crossovers on PRESSURE surfaces instead of density surfaces.
%
% READ THIS BEFORE TURNING IT OFF.  Sigma-4 is a function of salinity AND
% temperature, so on a fixed sigma-4 surface a small salinity difference
% between two cruises is compensated by a temperature difference.  A THETA
% offset computed on density surfaces therefore mostly measures how well the
% two cruises' T-S relationships agree, not how well their thermometers agree,
% and comparing it against the 0.002 degC GO-SHIP temperature standard would be
% close to meaningless.  This is the same reasoning that makes the toolbox
% force SALNTY and CTDSAL onto pressure surfaces regardless of y_param
% (see the 'surface' vector below, positions 7 and 8) - it applies to
% temperature for exactly the same reason.
THETA_ON_PRESSURE = true;

% Where sec_QC.m and xover_2ndQC.m save their results.  This MUST match the
% hard-coded 'xoverresultsfolder' variable in those two functions (line 81 of
% sec_QC.m, line 63 of xover_2ndQC.m).  Change it here only if you change it
% there.  It is relative to the current directory, so run this script from
% inside the 2nd_QC_tool folder.
xoverresultsfolder = 'goshipxovers';
%% -----------------------------------------------------------------------

%% -----------------------------------------------------------------------
%% DO NOT CHANGE ANYTHING BELOW THIS!!!
%% -----------------------------------------------------------------------

f=which('m_grid');
[path,name]=fileparts(f); addpath(path);warning off; clear path name
if isempty(f)
    disp('YOU HAVE TO ADD YOUR PATH TO THE M-MAP TOOLBOX')
end

f=which('sw_pden');
[path,name]=fileparts(f); addpath(path);warning off; clear path name
if isempty(f)
    disp('YOU HAVE TO ADD YOUR PATH TO THE SEAWATER TOOLBOX')
end

f=which('toolbox_2QC');
[path, name]=fileparts(f); addpath(path);warning off; clear path name
if isempty(f)
    disp('YOU HAVE TO ADD YOUR PATH TO THE 2QC TOOLBOX')
end

addpath(data_folder); warning off
[path,name]=fileparts(data_folder); clear dr
folder=name;

ref_name='2ndQC_ReferenceData.mat';

%% GO-SHIP plug-in: drop parameters this cruise does not carry ------------
if GOSHIP_SKIP_MISSING_PARAMS
    preflight = load(fullfile(data_folder, [folder '.mat']));
    havenames = fieldnames(preflight);
    keepparam = true(1, numel(param));
    for i = 1:numel(param)
        vname = param{i};
        if strcmp(vname, 'PH'), vname = 'PH_TOT'; end
        if ~any(strcmp(vname, havenames))
            fprintf('  %s is not in %s.mat - skipping it\n', param{i}, folder);
            keepparam(i) = false;
        else
            vals = preflight.(vname); vals = vals(:);
            if ~any(isfinite(vals) & vals > -998)
                fprintf('  %s is present but entirely fill/NaN - skipping it\n', param{i});
                keepparam(i) = false;
            end
        end
    end
    param = param(keepparam);
    clear preflight havenames keepparam vname vals
    if isempty(param)
        error('None of the requested parameters are usable in %s.mat', folder);
    end
end
%% -----------------------------------------------------------------------

P=zeros(1,25);
for i=1:size(param,2)
switch param{i}
    case 'TCARBN'
        P(1)=1;
    case 'ALKALI'
        P(2)=2;
    case 'OXYGEN'
        P(3)=3;
    case 'NITRAT'
        P(4)=4;
    case 'PHSPHT'
        P(5)=5;
    case 'SILCAT'
        P(6)=6;
    case 'SALNTY'
        P(7)=7;
    case 'CTDSAL'
        P(8)=8;
    case 'CTDOXY'
        P(9)=9;
    case 'PH'
        P(10)=10;
    case 'THETA'
        P(11)=11;
    case 'DOC'
        P(12)=12;
    case 'CFC_11'
        P(13)=13;
    case 'CFC_12'
        P(14)=14;
end
end

switch y_param
    case 'density (i.e. sigma4)'
        surface=[1 1 1 1 1 1 2 2 1 1 1 1 1 1];
        Y='XoverRESULTS_DENSITY';
    case 'pressure'
        surface=[2 2 2 2 2 2 2 2 2 2 2 2 2 2];
        Y='XoverRESULTS_PRESSURE';
end

% GO-SHIP plug-in: put THETA on pressure surfaces, for the reason given at the
% top of this script.  Position 11 of 'surface' is THETA; 1 = sigma-4,
% 2 = pressure.  Positions 7 and 8 (SALNTY, CTDSAL) are already forced to 2.
if THETA_ON_PRESSURE
    surface(11)=2;
end

latlim=maxdist;

fname=cat(2,[ref_path filesep '2QC_toolbox_log.txt']);
fid=fopen(fname,'a');

% GO-SHIP plug-in: remember what we asked for and when, before toolbox_2QC
% runs.  toolbox_2QC declares 'param' global and overwrites it internally, and
% sec_QC stamps its output directory with the date at the moment it runs.
goship_params  = param;
goship_surface = surface;
goship_rundate = datestr(now,29);

toolbox_2QC(fid,path,ref_path,ref_name,folder,mindepth,latlim,P,surface,Y)

%% GO-SHIP OFFSET SUMMARY -------------------------------------------------
% Summarises the crossover offsets that sec_QC.m just saved: weighted mean,
% 95% confidence interval, and a 1-5 accuracy mark against the GO-SHIP standard.
% Also upserts this cruise's rows into the cross-cruise summary table.
if RUN_GOSHIP_SCORECARD
    goship_resultdir = fullfile(xoverresultsfolder, folder, Y, ...
        [num2str(mindepth) 'm_' num2str(latlim) 'degrees'], goship_rundate);

    if isempty(which('GOSHIP_scorecard'))
        disp('GOSHIP_scorecard.m not found on the path - skipping the summary.')
        disp('Put goship_standards.m, score_xover.m and GOSHIP_scorecard.m in the 2nd_QC_tool folder.')
    else
        GOSHIP_OFFSETS = GOSHIP_scorecard(goship_resultdir, goship_params, folder, ...
            goship_surface, GOSHIP_MASTER_TABLE);
    end
end
%% -----------------------------------------------------------------------
