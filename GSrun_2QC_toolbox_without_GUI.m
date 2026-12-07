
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

% ---------------------------------------------------------------------------
% GO-SHIP OFFSET SUMMARY PLUG-IN (added 2026, Colette Kelly)
% ---------------------------------------------------------------------------
% Same plug-in as run_2QC_toolbox_without_GUI.m, pointed at the GS* branch.
% After the crossover analysis finishes it reports, for each parameter:
%
%   OFFSET   the weighted mean crossover offset over the N reference cruises,
%            each crossover weighted by 1/stdw^2 so the tighter ones count more
%   95% CI   offset +/- t(0.975, N-1) * se, where se measures how much the N
%            crossovers disagree with each other.  This is what tells you
%            whether the offset is statistically distinguishable from zero
%            (additive parameters) or from one (multiplicative ones).
%   ACC      a 1-5 mark on the offset against the accuracy standard
%
% N2O has no GO-SHIP standard - Hood 2010 predates routine N2O on repeat
% hydrography - so it is judged against 10%, a community benchmark loosely
% following Wilson et al. (2018), SCOR WG143.  That is an order of magnitude
% looser than every other parameter, so a 5/5 on N2O means "within inter-lab
% reproducibility", not "well calibrated".  The confidence interval is the more
% informative number there.  Edit the tolerance in goship_standards.m.
%
% Rows land in the same cross-cruise table as the GLODAP runs,
% goshipxovers/GOSHIP_crossover_summary.csv, tagged with reference = 'GOSHIP-N2O'
% so they sit alongside rather than overwrite the GLODAP-referenced rows for the
% same cruise and parameter.
%
% Requires goship_standards.m, score_xover.m and GOSHIP_scorecard.m in the
% 2nd_QC_tool folder.  Nothing in the GS* toolbox functions was changed.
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

ref_path='/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/data/GO-SHIP';

% The name of your data folder MUST be an expocode (12 digit alphanumeric
% string, eg 06MS20081031).  The data file MUST have the exact same name as
% the folder it is placed in (ie. the expocode of the cruise)

data_folder='/Users/colette/Library/CloudStorage/GoogleDrive-colette.kelly@whoi.edu/My Drive/postdoc_research/code/2nd_QC_tool/goshipxovers/096U20180111';  % DO NOT INCLUDE A FILE SEPARATOR ( \ OR /) AT THE END OF THE PATH!

% change the default minimum depth and maximum distance only when you have good reason to believe it is necessary
% results will be saved in a different folder if you change one or both of these
mindepth=1500;
maxdist=5;

% you can do the crossover analysis on either density surfaces (default) or on pressure surfaces
% if you know that density surfaces will not work (eg the region is very homoneneous or there are temporal trends in salinity change this to 'pressure'
% If you are unsure and want to compare results you can run the same cruise twice with different y-param and the data will be saved in different folders 
y_param='density (i.e. sigma4)';
%y_param='pressure';

% default is to run all standard parameters (TCARBN, ALKALI, OXYGEN,NITRAT, PHSPHT, SILCAT, SALNTY, CTDSAL, CTDOXY)
% if you do not want to run all, then remove those that do not apply
% DO NOT CHANGE THE VARIABLE NAMES
% DO NOT ADD VARIABLE NAMES
% param={'TCARBN', 'ALKALI', 'OXYGEN', 'CTDOXY','NITRAT', 'PHSPHT', 'SILCAT', 'SALNTY', 'CTDSAL','PH','THETA', 'CFC_11', 'CFC_12',};
param={'THETA', 'SALNTY', 'OXYGEN', 'NITRAT', 'TCARBN', 'N2O'};

% option to define bounds of the box manually
% replace with empty brackets if you want to use clickable map instead
latbox = []; %[15 25]; % format: [south north] e.g. [-70 -60]
lonbox = [];% [-33.55 -24]; % format: [west east] e.g. [240 290]

crossover = '096U20180111_N2Oref'; % designate either a specific crossover number or use the cruise expocode to save in the same dir as GLODAP xovers

% !! READ THIS NOW THAT param INCLUDES MORE THAN N2O !!
% GSsec_QC.m roots its output at 'crossover' (line 85) exactly where sec_QC.m
% roots the GLODAP output at the expocode.  When the two are equal, as above,
% BOTH RUNS WRITE INTO THE SAME DIRECTORY.
%
% That was harmless while this script only did N2O, because the GLODAP run
% never produces n2o files.  It is no longer harmless: SALNTY, OXYGEN, NITRAT,
% TCARBN and THETA now run down both branches, so this script will overwrite
%   salinity_Xresults.mat, oxygen_Xresults.mat, nitrate_Xresults.mat,
%   tco2_Xresults.mat, theta_Xresults.mat  (and their _XID.mat and PNG folders)
% from your GLODAP run, if both run on the same date.  Those are the expensive
% files - the crossover computation, not the summary.
%
% The plug-in's own CSV and PNG are protected by GOSHIP_FILE_TAG below, but
% that does NOT protect the .mat files, which are written by the toolbox.
%
% To keep the two runs fully apart, give this one its own crossover label:
%     crossover = '33RO20230413_N2Oref';
% num2str passes a string through unchanged, so everything lands under
% goshipxovers/33RO20230413_N2Oref/ and nothing GLODAP is touched.

%% GO-SHIP PLUG-IN SETTINGS ----------------------------------------------
% Summarise the crossover offsets when the run finishes.  Tolerances, including
% the 10% N2O benchmark, live in goship_standards.m.
RUN_GOSHIP_SCORECARD = true;

% Its own cross-cruise table, separate from the GLODAP one written by
% run_2QC_toolbox_without_GUI.m.  Same columns, different reference data, so
% the two never mix - SALNTY here is measured against the N2O reference set,
% not against GLODAP, and the numbers are not interchangeable.
GOSHIP_MASTER_TABLE = fullfile('goshipxovers', 'GOSHIP_N2O_crossover_summary.csv');

% Suffix on this run's per-cruise CSV and PNG, so they do not overwrite the
% GLODAP ones when 'crossover' is the cruise expocode and both runs therefore
% write into the same results directory.  Gives
%   33RO20230413_GOSHIP_offsets_N2Oref.csv / .png
% alongside the GLODAP
%   33RO20230413_GOSHIP_offsets.csv / .png
GOSHIP_FILE_TAG = '_N2Oref';

% Where the confidence interval's width comes from.  The GLODAP script uses
% 'spread' - how much the crossovers disagree - which needs at least two of
% them.  This reference set is small and often yields only one, so use 'stdw':
% the interval falls back to the crossovers' own weighted standard deviations,
% and with a single crossover becomes 1.96 * that crossover's stdw.
%
% Read those single-crossover intervals with care.  stdw is profile scatter
% within the crossover, not a standard error of the cruise-level offset, so the
% interval assumes the one reference cruise is itself unbiased and will tend to
% be too narrow.  They print as "(formal, from stdw)" and plot dashed with a
% hollow marker for that reason.  With two or more crossovers 'stdw' takes the
% wider of the two standard errors, so extra crossovers never narrow the
% interval below what the error bars support.
GOSHIP_SE_MODE = 'stdw';

% Drop any parameter not present, or entirely fill/NaN, in the cruise .mat
% before the crossover analysis starts.  Matters more here than in the GLODAP
% script: the N2O reference set is small, and a cruise carrying N2O may well be
% missing TCARBN.
GOSHIP_SKIP_MISSING_PARAMS = true;

% Run THETA crossovers on PRESSURE surfaces rather than sigma-4.  Sigma-4 is a
% function of temperature, so on a density surface a salinity difference between
% two cruises is absorbed as a temperature difference and the offset measures
% T-S agreement rather than thermometer agreement.  Same reason the toolbox
% already forces SALNTY and CTDSAL onto pressure.
THETA_ON_PRESSURE = true;

% Must match the hard-coded 'xoverresultsfolder' in GSsec_QC.m (line 81) and
% GSxover_2ndQC.m (line 63).  Relative, so run from inside 2nd_QC_tool.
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

ref_name='2ndQC_GSReferenceData.mat';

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
    case 'N2O'
        P(15)=15;
end
end

switch y_param
    case 'density (i.e. sigma4)'
        surface=[1 1 1 1 1 1 2 2 1 1 1 1 1 1 1];
        Y='XoverRESULTS_DENSITY';
    case 'pressure'
        surface=[2 2 2 2 2 2 2 2 2 2 2 2 2 2 2];
        Y='XoverRESULTS_PRESSURE';
end

% GO-SHIP plug-in: put THETA on pressure surfaces (position 11; 1 = sigma-4,
% 2 = pressure).  Positions 7 and 8 are already forced to pressure.
if THETA_ON_PRESSURE
    surface(11)=2;
end

latlim=maxdist;

fname=cat(2,[ref_path filesep '2QC_toolbox_log.txt']);
fid=fopen(fname,'a');

if exist('latbox', 'var') && exist('lonbox', 'var')
    disp('latbox and lonbox were provided. Using them directly.');
else
    disp('latbox and/or lonbox not defined. Please click on the map to define domain.');
    latbox = [];
    lonbox = [];
end

% GO-SHIP plug-in: remember what we asked for and when, before GStoolbox_2QC
% runs.  It declares 'param' global and overwrites it internally, and GSsec_QC
% stamps its output directory with the date at the moment it runs.
goship_params  = param;
goship_surface = surface;
goship_rundate = datestr(now,29);

% call function with latbox and lonbox:
GStoolbox_2QC(fid,path,ref_path,ref_name,folder,mindepth,latlim,P,surface,Y, latbox, lonbox, false, crossover)

%% GO-SHIP OFFSET SUMMARY -------------------------------------------------
% Weighted mean offset, 95% CI, and a 1-5 accuracy mark for each parameter,
% then upserts this cruise's rows into the N2O cross-cruise table.
%
% NOTE the results path differs from the GLODAP script: GSsec_QC.m roots its
% output at 'crossover', not at the expocode (line 85), so that you can point
% several cruises at one crossover number.  When crossover is set to the cruise
% expocode, as it is by default, the two land in the same place.
if RUN_GOSHIP_SCORECARD
    goship_resultdir = fullfile(xoverresultsfolder, num2str(crossover), Y, ...
        [num2str(mindepth) 'm_' num2str(latlim) 'degrees'], goship_rundate);

    if isempty(which('GOSHIP_scorecard'))
        disp('GOSHIP_scorecard.m not found on the path - skipping the summary.')
        disp('Put goship_standards.m, score_xover.m and GOSHIP_scorecard.m in the 2nd_QC_tool folder.')
    else
        GOSHIP_N2O_OFFSETS = GOSHIP_scorecard(goship_resultdir, goship_params, folder, ...
            goship_surface, GOSHIP_MASTER_TABLE, GOSHIP_FILE_TAG, GOSHIP_SE_MODE);
    end
end
%% -----------------------------------------------------------------------
