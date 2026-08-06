function S = goship_standards(pname)
% GOSHIP_STANDARDS  GO-SHIP accuracy standards used to judge crossover offsets.
%
%   S = GOSHIP_STANDARDS(PNAME) returns a struct for the parameter PNAME
%   ('SALNTY','CTDSAL','OXYGEN','CTDOXY','NITRAT','THETA','TCARBN','ALKALI',
%   'PHSPHT','SILCAT','PH').  Call with no argument to get a struct-of-structs
%   containing every parameter.
%
%   THIS IS THE ONLY FILE YOU SHOULD NEED TO EDIT TO CHANGE THE THRESHOLDS.
%
%   Fields:
%     .type    'additive'  - the crossover offset is (cruise - reference),
%                            already in the parameter's own units.  Null
%                            hypothesis: offset = 0.
%              'relative'  - the crossover offset is a ratio
%                            (cruise / reference); score_xover converts it to
%                            percent as 100*(ratio - 1).  Null hypothesis:
%                            ratio = 1, i.e. 0 percent.
%     .acc     GO-SHIP accuracy tolerance, in .units.  Used for the 1-5
%              accuracy score and drawn as a reference on the figure.
%     .units   units the offset is reported in
%     .glodap  GLODAP minimum adjustment limit: below this, GLODAP does not
%              adjust a cruise at all.  Reported for context, NOT used in the
%              scoring.  See the provenance note below - these are not all
%              equally well sourced.
%     .source  provenance of the tolerance
%     .note    caveats worth reading before quoting the number
%
%   NO PRECISION TOLERANCE IS DEFINED HERE, ON PURPOSE
%   --------------------------------------------------
%   An earlier version scored the spread of the offsets across reference
%   cruises against the GO-SHIP precision figures.  That comparison does not
%   hold up: Hood's precision numbers describe replicate-sample reproducibility
%   within one laboratory, whereas crossover spread also contains the reference
%   cruises' own calibration differences, real spatial and temporal variability
%   in the deep ocean between stations that were never co-occupied, and
%   interpolation error in the profile matching.  The spread is now used only
%   where it belongs - to set the width of the confidence interval on the
%   weighted mean offset - and is never compared against a precision standard.
%
%   SOURCE OF THE TOLERANCES
%   ------------------------
%   Hood, E.M. (2010) "Introduction to the collection of expert reports and
%   guidelines", in The GO-SHIP Repeat Hydrography Manual, IOCCP Report No. 14,
%   ICPO Publication Series No. 134.  Section 1 = CTD sensors, Section 2 =
%   water samples.
%
%     Temperature  accuracy 0.002 degC                        (Sec. 1, ITS-90)
%     Salinity     accuracy 0.002 g/kg                        (Sec. 1, TEOS-10)
%                  bottle: ~0.001 PSS-78 with Autosal         (Sec. 2)
%     O2           accuracy 1%                                (Sec. 1)
%                  water samples: 2-sigma < 0.5% of the highest concentration
%                  found in the ocean                         (Sec. 2)
%     NO3          approximately 1% accuracy, full scale      (Sec. 2)
%     PO4          approximately 1-2% accuracy, full scale    (Sec. 2)
%     SiO2         approximately 1-3% accuracy, full scale    (Sec. 2)
%     DIC          accuracy 1-2 umol/kg                       (Sec. 2)
%     Alkalinity   accuracy 2-3 umol/kg                       (Sec. 2)
%     pH           accuracy 0.005 pH units                    (Sec. 2)
%
%   PROVENANCE OF THE .glodap LIMITS - READ BEFORE CITING THEM
%   ----------------------------------------------------------
%   These were first taken from the minlim/maxlim vectors on lines 81-82 of
%   Xover_subplot.m, which that function draws as grey dash-dot reference lines
%   and describes only as "the maximum offset limits".  Nothing in the toolbox
%   calls them GLODAP adjustment thresholds - that was an inference.  They have
%   since been checked against the GLODAP papers:
%
%     salinity   0.005          CONFIRMED (Olsen et al. 2016, GLODAPv2)
%     oxygen     1%             CONFIRMED
%     nitrate    2%             CONFIRMED
%     silicate   2%             CONFIRMED
%     TCO2       4 umol/kg      CONFIRMED
%     TAlk       4 umol/kg      CONFIRMED as a stated consistency figure
%     phosphate  2%             CONFIRMED - and this CORRECTS Xover_subplot.m,
%                               whose 0.96/1.04 lines imply 4%
%     pH         0.01-0.02      GLODAP quotes a regionally varying consistency,
%                               not a single limit; 0.005 here is the toolbox's
%                               line, kept only as a placeholder
%     CTDSAL     0.005          NOT a GLODAP figure - GLODAP adjusts bottle
%     CTDOXY     1%             values, not CTD sensor values.  These simply
%                               reuse the bottle limits.
%
%   Note also that GLODAP treats these as MINIMUM limits, not automatic
%   triggers: offsets below them are left alone, but offsets above them are not
%   necessarily adjusted either - persistence across reference cruises, regional
%   dynamics and time trends are all weighed, with a stated principle of not
%   adjusting when in doubt.  So .glodap tells you when an offset becomes worth
%   arguing about, not when it gets corrected.
%
%   Olsen, A. et al. (2016), The Global Ocean Data Analysis Project version 2
%   (GLODAPv2) - an internally consistent data product for the world ocean,
%   Earth Syst. Sci. Data, 8, 297-323.
%
%   ONE INTERPRETATION CHOICE IS BAKED IN - CHANGE IT IF YOU DISAGREE
%   ----------------------------------------------------------------
%   PERCENT-OF-VALUE, NOT PERCENT-OF-FULL-SCALE, for O2 and the nutrients.
%   Hood Sec. 2 states those tolerances as a percentage of full scale / of the
%   highest concentration found in the ocean.  The 2QC toolbox returns their
%   crossover offsets as a multiplicative ratio, which is intrinsically a
%   percentage OF THE LOCAL VALUE.  Rather than pick a full-scale constant
%   (350 umol/kg for O2, ~45 umol/kg for NO3) and convert, we judge the ratio
%   directly against 1%, which is (a) what the Sec. 1 O2 standard says outright,
%   (b) what evaluate_ctdoxy.py already uses, and (c) consistent with the
%   0.99/1.01 oxygen reference lines Xover_subplot.m already draws.  Full-scale
%   equivalents are recorded in .note.
%
%   Colette Kelly, 2026
%   Companion to score_xover.m / GOSHIP_scorecard.m

% ---------------------------------------------------------------------------
% BOTTLE SALINITY -- additive offset, g/kg (equivalently PSS-78 at this level)
% ---------------------------------------------------------------------------
D.SALNTY = mk('additive', 0.002, 'g/kg', 0.005, ...
    'Hood 2010 Sec.1 (CTD salinity accuracy 0.002 g/kg, TEOS-10)', ...
    ['Hood Sec.2 bottle salinity: Autosal accuracy ~0.001 PSS-78 against a ' ...
     'single SSW batch; 0.0002 achievable with great care (Kawano).  Set .acc ' ...
     'to 0.001 for the stricter bottle spec.  0.002 keeps crossover results on ' ...
     'the same scale as evaluate_ctdsal.py.']);

% ---------------------------------------------------------------------------
% CTD SALINITY -- additive offset, g/kg
% ---------------------------------------------------------------------------
D.CTDSAL = mk('additive', 0.002, 'g/kg', 0.005, ...
    'Hood 2010 Sec.1 CTD sensors', ...
    ['Same standard as evaluate_ctdsal.py.  If the CTD conductivity was never ' ...
     'calibrated against the bottle salinities, expect this to track SALNTY ' ...
     'poorly - that divergence is the diagnostic.']);

% ---------------------------------------------------------------------------
% POTENTIAL TEMPERATURE -- additive offset, degC
% ---------------------------------------------------------------------------
D.THETA = mk('additive', 0.002, 'degC', NaN, ...
    'Hood 2010 Sec.1 (Temperature accuracy 0.002 degC, ITS-90)', ...
    ['CAVEAT: the 2QC toolbox has no CTDTMP crossover parameter - temperature ' ...
     'goes through THETA vs GLODAP G2theta, so the offset contains real ' ...
     'deep-water potential-temperature variability on top of any sensor error. ' ...
     'SECOND CAVEAT: run THETA crossovers on PRESSURE surfaces.  Sigma-4 depends ' ...
     'on temperature, so on a fixed density surface a salinity difference between ' ...
     'two cruises is absorbed as a temperature difference and the offset measures ' ...
     'T-S agreement rather than thermometer agreement.  THETA_ON_PRESSURE=true ' ...
     'in run_2QC_toolbox_without_GUI.m is the default, for the same reason the ' ...
     'toolbox already forces SALNTY and CTDSAL onto pressure surfaces.']);

% ---------------------------------------------------------------------------
% BOTTLE OXYGEN -- multiplicative offset, judged as percent of value
% ---------------------------------------------------------------------------
D.OXYGEN = mk('relative', 1.0, '%', 1.0, ...
    'Hood 2010 Sec.1 (O2 accuracy = 1%)', ...
    ['Hood Sec.2 water-sample spec is full scale: 2-sigma accuracy < 0.5% of ' ...
     'the highest concentration found in the ocean.  Taking full scale = ' ...
     '350 umol/kg that is 1.75 umol/kg at 2 sigma.']);

% ---------------------------------------------------------------------------
% CTD OXYGEN -- multiplicative offset, percent of value
% ---------------------------------------------------------------------------
D.CTDOXY = mk('relative', 1.0, '%', 1.0, ...
    'Hood 2010 Sec.1 (O2 accuracy = 1%)', ...
    ['Same standard as evaluate_ctdoxy.py.  An uncalibrated CTD oxygen sensor ' ...
     'will show up here as a large offset relative to bottle OXYGEN on the ' ...
     'same cruise; compare the two rows rather than reading CTDOXY alone.']);

% ---------------------------------------------------------------------------
% NITRATE -- multiplicative offset, percent of value
% ---------------------------------------------------------------------------
D.NITRAT = mk('relative', 1.0, '%', 2.0, ...
    'Hood 2010 Sec.2 (NO3: approximately 1% accuracy, full scale)', ...
    ['1% of full scale on a ~45 umol/kg scale is ~0.45 umol/kg.  GLODAP applies ' ...
     'nitrate adjustments above 2%.']);

% ---------------------------------------------------------------------------
% DISSOLVED INORGANIC CARBON -- additive offset, umol/kg
% ---------------------------------------------------------------------------
D.TCARBN = mk('additive', 2.0, 'umol/kg', 4.0, ...
    'Hood 2010 Sec.2 (DIC accuracy 1-2 umol/kg; upper end used as the 1x reference)', ...
    ['Set .acc to 1.0 for the strict end of the Hood range.  DIC crossovers ' ...
     'carry a complication the other parameters do not: the deep ocean is ' ...
     'accumulating anthropogenic carbon, so a real DIC difference exists between ' ...
     'two cruises separated in time and it grows with that separation.  Below ' ...
     '1500 m the signal is small but not zero in ventilated water.  Check the ' ...
     'reference-cruise years before reading a TCARBN offset as a calibration bias.']);

% ---------------------------------------------------------------------------
% NITROUS OXIDE -- multiplicative offset, percent of value
% ---------------------------------------------------------------------------
% Only reachable through the GS* branch of the toolbox (GSrun_2QC_toolbox...),
% which crosses a cruise against the GO-SHIP N2O reference set rather than
% GLODAP.  GLODAP does not carry N2O, hence .glodap = NaN.
D.N2O = mk('relative', 10.0, '%', NaN, ...
    ['No GO-SHIP standard exists for N2O - Hood 2010 predates routine N2O on ' ...
     'repeat hydrography.  10% is a community benchmark loosely following ' ...
     'Wilson et al. (2018), SCOR WG143 interlaboratory intercomparison.'], ...
    ['This tolerance is softer than every other parameter here by an order of ' ...
     'magnitude, and deliberately so: N2O measurement uncertainty is ' ...
     'heteroscedastic and multiplicative, and GO-SHIP N2O traces to a small ' ...
     'number of analytical groups whose inter-lab offsets are themselves of ' ...
     'order 10%.  A 5/5 here therefore means "within inter-lab reproducibility", ' ...
     'not "well calibrated" - do not read it as equivalent to a 5/5 on salinity. ' ...
     'The confidence interval is the more informative number for N2O: it says ' ...
     'whether the cruise is resolvably offset from the reference set at all, ' ...
     'without leaning on a threshold this loose.']);

% ---------------------------------------------------------------------------
% TOTAL ALKALINITY -- additive offset, umol/kg
% ---------------------------------------------------------------------------
D.ALKALI = mk('additive', 3.0, 'umol/kg', 4.0, ...
    'Hood 2010 Sec.2 (Alkalinity accuracy 2-3 umol/kg; upper end used as the 1x reference)', ...
    'Set .acc to 2.0 for the strict end of the Hood range.');

% ---------------------------------------------------------------------------
% Extras - not in the default parameter list, defined so the summary does not
% fall over if you add them later.
% ---------------------------------------------------------------------------
D.PHSPHT = mk('relative', 2.0, '%', 2.0, ...
    'Hood 2010 Sec.2 (PO4: approximately 1-2% accuracy, full scale)', ...
    ['Upper end of the Hood accuracy range used as the 1x reference.  The GLODAP ' ...
     'limit here is 2%, per Olsen et al. 2016 - note this disagrees with the ' ...
     '0.96/1.04 reference lines Xover_subplot.m draws for phosphate, which imply 4%.']);

D.SILCAT = mk('relative', 2.0, '%', 2.0, ...
    'Hood 2010 Sec.2 (SiO2: approximately 1-3% accuracy, full scale)', ...
    'Middle of the Hood 1-3% accuracy range used as the 1x reference.');

D.PH = mk('additive', 0.005, 'pH units', 0.005, ...
    'Hood 2010 Sec.2 (pH accuracy 0.005 pH units)', ...
    'The toolbox only does pH crossovers on the total scale at 25 degC.');

if nargin == 0 || isempty(pname)
    S = D;
    return
end

pname = upper(strtrim(pname));
if isfield(D, pname)
    S = D.(pname);
    S.name = pname;
else
    S = [];   % caller decides what to do with an unscored parameter
end

end % goship_standards


% ---------------------------------------------------------------------------
function s = mk(type, acc, units, glodap, source, note)
s = struct('type', type, 'acc', acc, 'units', units, ...
           'glodap', glodap, 'source', source, 'note', note, 'name', '');
end
