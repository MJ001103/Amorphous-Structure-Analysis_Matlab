%% RUN_RDF_CN_BADF_batch_v37.m
% Keep this runner, RDF_CN_BADF_batch_v37.m and WRITE_Origin_blocks_v37.m together.
% Output: <XYZ folder>/RDF_CN_BADF_results_v37/
% Default: SIX plot CSVs + TWO diagnostic CSVs + ONE unified analysis TXT.
% See README_KO.md for block layouts and the export-only rerun command.

clearvars;
clc;
scriptDir=fileparts(mfilename('fullpath'));
addpath(scriptDir,'-begin');
clear RDF_CN_BADF_batch_v37 WRITE_Origin_blocks_v37;
rehash;
codePath=which('RDF_CN_BADF_batch_v37');
expectedPath=fullfile(scriptDir,'RDF_CN_BADF_batch_v37.m');
if isempty(codePath)||~strcmpi(codePath,expectedPath)
    error('Place RDF_CN_BADF_batch_v37.m beside this runner. Selected path: %s',codePath);
end
codeText=fileread(codePath);
if isempty(strfind(codeText,'v36WriteReport'))||isempty(strfind(codeText,'v36AllSharing')) %#ok<STREMP>
    error('The selected file is not the v3.7 environment-analysis build.');
end
exportPath=which('WRITE_Origin_blocks_v37');
if ~strcmpi(exportPath,fullfile(scriptDir,'WRITE_Origin_blocks_v37.m'))
    error('Place WRITE_Origin_blocks_v37.m beside this runner.');
end
fprintf('Using code: %s\nExporter: %s\n',codePath,exportPath);

%% 1. Input folder (empty = folder-selection dialog)
folderPath='';
% folderPath='C:\Users\YOURNAME\Desktop\XYZ';

%% 2. Cell lengths in Angstrom: same workflow as v3.5
% Empty: enter [a b c] for each composition in the dialog.
% One row: same orthorhombic cell for every record.
% Several rows: one row per composition in MATLAB's displayed group order.
% IMPORTANT: Use the cells of YOUR actual structures, not an example value.
cellABC=[];
% cellABC=[a_Ge30 b_Ge30 c_Ge30;
%          a_Ge40 b_Ge40 c_Ge40;
%          a_Ge50 b_Ge50 c_Ge50];

% Optional: true reads Lattice="...9 numbers..." from EACH XYZ frame.
% Useful for variable-cell relaxations. Only positive diagonal Lattice is
% supported. Missing/triclinic/rotated Lattice causes a clear error.
useXYZLattice=false;

%% 3. ONE common cutoff set, applied to every structure
reviewCutoffs=true;
showCutoffFigure=true;
totalCutoff=[];
pairCutoffs=[];
% Optional fixed cutoffs, all in Angstrom. Supply your reviewed values:
% totalCutoff=...;
% pairCutoffs=struct('Ge_Ge',...,'Ge_Se',...,'Se_Se',...);
% The rule is PRESERVED: r < min(totalCutoff, corresponding pairCutoff).
% A too-small total cutoff still limits every pair. Check EffectiveCutoff_A.
% No special hard-coded Se-Se cutoff is imposed.

%% 4. Compact plotting settings
compactIncludeIndividuals=true; % SAME CSVs also contain all model columns/rows
% All six plot CSVs: complete individual model blocks FIRST, averages LAST.
% Each block has its own X/category column; one EMPTY column between blocks.
% 04: metrics are rows; each model has Metric/Unit/Value columns.
% 05/06: individual curves are now INCLUDED; undefined subsets stay blank.
originBlankColumns=1;
topEnvironmentsPerElement=6;     % same categories across compositions + Other
rawAngleBinWidth=1;              % raw angle histograms saved in unified TXT
plotAngleBinWidth=3;             % count-preserving rebinning, NOT smoothing
% Set plotAngleBinWidth=1 for the original 1-degree plotting grid.

%% 5. Geometrical/robustness criteria
% q4 is computed ONLY for CN=4. Chemistry GeSe4 is stored separately.
tetrahedralQThreshold=0.8;
qBinWidth=0.02;                  % full q4 support [-3,1], no negative truncation
cutoffSensitivityStep=0.05;     % each effective pair cutoff +/- this value [A]
% 0 disables sensitivity. Results go ONLY into the unified TXT.
reportRawAngles=true;            % all center/neighbor atom IDs + angle values

%% 6. Optional legacy v3.5 exports (OFF to avoid many extra files)
perStructureFiles=false;
compositionWideFiles=false;
% Turn both true to additionally reproduce per-XYZ and per-composition CSVs.
% Those optional legacy BADFs retain v3.5 SG behavior. They are not used in
% v3.7 quantitative analysis, which always uses exact raw angles/counts.

%% 7. Execute
results=RDF_CN_BADF_batch_v37(folderPath,cellABC, ...
    'UseXYZLattice',useXYZLattice, ...
    'OutputDirName','RDF_CN_BADF_results_v37', ...
    'ReviewCutoffs',reviewCutoffs, ...
    'ShowCutoffFigure',showCutoffFigure, ...
    'TotalCutoff',totalCutoff, ...
    'PairCutoffs',pairCutoffs, ...
    'BinWidth',0.01, ...
    'SmoothSigma',0.02, ...
    'CutoffSmoothSigma',0.05, ...
    'AdaptiveRareSmoothing',true, ...
    'LowCountThreshold',200, ...
    'MaxCutoffSmoothSigma',0.15, ...
    'MinimumDepthZ',3.0, ...
    'JackknifeCutoffStd',true, ...
    'PerStructureFiles',perStructureFiles, ...
    'CompositionWideFiles',compositionWideFiles, ...
    'BADFAngleBinWidth',rawAngleBinWidth, ...
    'BADFSGPoints',7, ...
    'BADFSGOrder',2, ...
    'BADFNormalization','counts', ...
    'BADFIncludeRaw',false, ...
    'BADFIncludeTriplets',false, ...
    'BADFIncludeCompositionPooled',false, ...
    'CompactIncludeIndividuals',compactIncludeIndividuals, ...
    'OriginBlankColumns',originBlankColumns, ...
    'TopEnvironmentsPerElement',topEnvironmentsPerElement, ...
    'PlotAngleBinWidth',plotAngleBinWidth, ...
    'TetrahedralQThreshold',tetrahedralQThreshold, ...
    'QBinWidth',qBinWidth, ...
    'CutoffSensitivityStep',cutoffSensitivityStep, ...
    'ReportRawAngles',reportRawAngles, ...
    'DetectDuplicates',true, ...
    'Verbose',true);

if ~isempty(results)
    fprintf('\nCompleted. Upload this single file for interpretation:\n%s\n',results.AnalysisReportFile);
end
