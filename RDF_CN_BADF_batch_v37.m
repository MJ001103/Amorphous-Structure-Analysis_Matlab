function results = RDF_CN_BADF_batch_v37(folderPath, cellInput, varargin)
%RDF_CN_BADF_BATCH_V37 Batch structure analysis, compact Origin CSV + report.
% Based on the user-supplied v3.5 RDF/cutoff, CN and triplet-BADF engine.
% Default output: 6 plot CSVs + RDF/cutoff diagnostic CSVs + ONE report TXT.
% See README_KO.md. v3.7 adds model-first blocks, short headers and blank columns.
%
% New outputs (all compositions in each file; no per-structure file explosion):
%   01_CN_Origin.csv                  mean/SD + individual XYZ columns
%   02_BADF_Origin.csv                raw-count-derived probability densities
%   03_Environment_Origin.csv         dominant chemical environments + Other
%   04_Structure_Trends_Origin.csv    metric rows / model column blocks
%   05_BADF_Environment_Origin.csv    conditional shapes AND angular contributions
%   06_Tetrahedral_q_Origin.csv       CN=4 only; all and chemical subgroups
%   RDF_COMMON_all_XYZ.csv / Cutoffs_COMMON.csv
%   ANALYSIS_ALL_IN_ONE.txt           settings, summaries, all environments,
%       atom IDs/coordinates/CN/q, bonds/PBC shifts, angles, raw histograms,
%       sharing links, uncertainty denominators and cutoff sensitivity.
%
% Bond rule is PRESERVED from v3.5: r < min(total_cutoff,pair_cutoff).
% Three-dimensional orthorhombic PBC only. Coordinates/cell lengths: Angstrom.
% New quantitative outputs NEVER use the v3.5 SG-smoothed histograms.
% GeSe4 chemistry != tetrahedral geometry. q4 is defined ONLY for CN=4.
% q4>=TetrahedralQThreshold (default 0.8) is an operational tetrahedral-like
% criterion, not a universal phase identification or an octahedral classifier.
% Shared-neighbor topology is computed with periodic image consistency.
% An atom can have both CS and ES links; disjoint unit categories are separate.
%
% CompactIncludeIndividuals=true retains every individual CN/BADF/environment/q
% series in the SAME files. PerStructureFiles/CompositionWideFiles=true enable
% optional v3.5 legacy CSVs (off by default). Their old SG behavior is retained.
%
% MATLAB target: R2019a or newer; no optional toolbox is required.
% SELFTEST_Origin_v37.m checks export blocks and missing-subset handling.
% Version 3.7 (export-layout update), 2026-09-08.

    if isempty(which('WRITE_Origin_blocks_v37'))
        error('Place WRITE_Origin_blocks_v37.m beside this batch code and add the folder to the path.');
    end

    if nargin < 1 || isempty(folderPath)
        folderPath = uigetdir(pwd, 'Select the folder containing XYZ files');
        if isequal(folderPath, 0)
            results = struct([]);
            fprintf('Folder selection cancelled.\n');
            return;
        end
    end
    if nargin < 2
        cellInput = [];
    end

    if isstring(folderPath)
        folderPath = char(folderPath);
    end
    if ~ischar(folderPath) || ~isfolder(folderPath)
        error('folderPath must be an existing folder.');
    end

    parser = inputParser;
    parser.FunctionName = mfilename;
    addParameter(parser, 'BinWidth', 0.01, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
    addParameter(parser, 'SmoothSigma', 0.02, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
    addParameter(parser, 'CutoffSmoothSigma', 0.05, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
    addParameter(parser, 'RMax', [], ...
        @(x) isempty(x) || (isnumeric(x) && isscalar(x) && isfinite(x) && x > 0));
    addParameter(parser, 'ReviewCutoffs', true, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'ShowCutoffFigure', true, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'TotalCutoff', [], ...
        @(x) isempty(x) || (isnumeric(x) && isscalar(x) && isfinite(x) && x > 0));
    addParameter(parser, 'PairCutoffs', [], @(x) true);
    addParameter(parser, 'OutputDirName', 'RDF_CN_BADF_results_v37', ...
        @(x) ischar(x) || (isstring(x) && isscalar(x)));
    addParameter(parser, 'DetectDuplicates', true, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'DuplicateTolerance', 1e-8, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
    addParameter(parser, 'Verbose', true, ...
        @(x) islogical(x) && isscalar(x));

    % BADF controls.
    addParameter(parser, 'BADFAngleBinWidth', 1.0, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x <= 30);
    addParameter(parser, 'BADFSGPoints', 7, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 3 && ...
        abs(x-round(x)) < 1e-12 && mod(round(x),2) == 1);
    addParameter(parser, 'BADFSGOrder', 2, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0 && ...
        abs(x-round(x)) < 1e-12);
    addParameter(parser, 'BADFNormalization', 'counts', ...
        @(x) ischar(x) || (isstring(x) && isscalar(x)));
    addParameter(parser, 'BADFIncludeRaw', false, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'BADFIncludeTriplets', false, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'BADFIncludeCompositionPooled', false, ...
        @(x) islogical(x) && isscalar(x));

    % Controls for automatic first-peak/first-minimum detection.
    addParameter(parser, 'PeakSearchRange', [1.2 3.8], ...
        @(x) isnumeric(x) && numel(x) == 2 && all(isfinite(x)) && x(2) > x(1));
    addParameter(parser, 'MinPeakToMinimum', 0.15, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
    addParameter(parser, 'MinimumSearchWidth', 1.80, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
    addParameter(parser, 'MinPeakRelativeHeight', 0.08, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
    addParameter(parser, 'MinPeakAbsoluteHeight', 0.10, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
    addParameter(parser, 'MinPeakProminenceFraction', 0.05, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
    addParameter(parser, 'MinPeakAbsoluteProminence', 0.05, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
    addParameter(parser, 'PeakProminenceWindow', 1.00, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
    addParameter(parser, 'MaxMinimumToPeakRatio', 0.90, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
    addParameter(parser, 'MaxPeakToPairCutoff', 0.85, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
    addParameter(parser, 'MaxPeakToTotalCutoff', 1.10, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
    addParameter(parser, 'UseCovalentRadiusGuard', true, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'CovalentRadiusScale', 1.35, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 1.0);
    addParameter(parser, 'RarePairMinBondCount', 5, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);

    % v3.5: low-statistics accuracy aids and per-structure output control.
    addParameter(parser, 'AdaptiveRareSmoothing', true, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'LowCountThreshold', 200, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 1);
    addParameter(parser, 'MaxCutoffSmoothSigma', 0.15, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
    addParameter(parser, 'MinimumDepthZ', 3.0, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
    addParameter(parser, 'PlateauHalfWidth', 0.05, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0);
    addParameter(parser, 'PlateauSlopeFlagPctPerA', 20, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
    addParameter(parser, 'JackknifeCutoffStd', true, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'PerStructureFiles', false, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'CompositionWideFiles', false, ...
        @(x) islogical(x) && isscalar(x));

    % v3.6 compact environment analysis controls.
    addParameter(parser, 'OriginBlankColumns', 1, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x>=1 && mod(x,1)==0);
    addParameter(parser, 'CompactIncludeIndividuals', true, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'TopEnvironmentsPerElement', 6, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 1 && x == round(x));
    addParameter(parser, 'PlotAngleBinWidth', 3, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x <= 30);
    addParameter(parser, 'TetrahedralQThreshold', 0.8, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > -3 && x <= 1);
    addParameter(parser, 'QBinWidth', 0.02, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x <= 0.5);
    addParameter(parser, 'CutoffSensitivityStep', 0.05, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
    addParameter(parser, 'UseXYZLattice', false, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'ReportRawAngles', true, ...
        @(x) islogical(x) && isscalar(x));

    parse(parser, varargin{:});
    opt = parser.Results;

    v36ValidateOptions(opt);

    % Bulk DFT structures are periodic along x, y, and z.
    opt.PBCDimensions = [true true true];
    opt.PeakSearchRange = reshape(opt.PeakSearchRange, 1, 2);
    opt.OutputDirName = char(opt.OutputDirName);
    opt.BADFSGPoints = round(opt.BADFSGPoints);
    opt.BADFSGOrder = round(opt.BADFSGOrder);
    if opt.BADFSGOrder >= opt.BADFSGPoints
        error('BADFSGOrder must be smaller than BADFSGPoints.');
    end
    opt.BADFNormalization = lower(strtrim(char(opt.BADFNormalization)));
    if ~any(strcmp(opt.BADFNormalization, {'counts','percent'}))
        error('BADFNormalization must be ''counts'' or ''percent''.');
    end

    files = listXYZFilesNatural(folderPath);
    if isempty(files)
        error('No *.xyz files were found in: %s', folderPath);
    end

    if opt.Verbose
        fprintf('RDF_CN_BADF_batch_v37 v3.6: compact environment build\n');
        fprintf('Reading %d XYZ file(s) from:\n  %s\n', numel(files), folderPath);
        fprintf('PBC axes: X=ON, Y=ON, Z=ON (fixed 3-D bulk PBC)\n');
        fprintf('BADF: %.4g-degree bins, %d-point order-%d SG, %s\n', ...
            opt.BADFAngleBinWidth, opt.BADFSGPoints, opt.BADFSGOrder, ...
            opt.BADFNormalization);
        fprintf('BADF output: one curve set per XYZ structure; composition pooled=%s\n', ...
            onOff(opt.BADFIncludeCompositionPooled));
        fprintf('Per-structure CSV (CN_/BADF_)=%s; composition wide CSV=%s\n', ...
            onOff(opt.PerStructureFiles), onOff(opt.CompositionWideFiles));
        fprintf(['Rare-pair aids: adaptive sigma=%s (N<%g, cap %.3f A), ', ...
            'depth z threshold=%.2g, jackknife=%s\n'], ...
            onOff(opt.AdaptiveRareSmoothing), opt.LowCountThreshold, ...
            opt.MaxCutoffSmoothSigma, opt.MinimumDepthZ, ...
            onOff(opt.JackknifeCutoffStd));
    end

    records = readAllXYZFiles(folderPath, files);
    if isempty(records)
        error('No valid XYZ frames were read.');
    end

    [groupKeys, groupLabels, groupRecordIndices] = ...
        describeCompositionGroups(records, opt.Verbose);
    if opt.UseXYZLattice
        records = v36AssignXYZBoxes(records);
    else
        boxesByGroup = resolveBoxes(cellInput, groupLabels, records, groupRecordIndices);
        records = assignBoxesToRecords(records, groupKeys, boxesByGroup);
        v36CheckXYZBoxes(records);
    end
    v36CheckRecordGeometry(records, opt);

    if opt.DetectDuplicates
        reportDuplicateStructures(records, opt.PBCDimensions, opt.DuplicateTolerance);
    end

    species = collectSpecies(records);
    [pairAtom1, pairAtom2, pairLabels, pairMap] = buildPairList(species);

    % One RDF and one cutoff set are pooled over every XYZ structure.
    rdf = calculateCommonRDF(records, species, pairAtom1, pairAtom2, ...
        pairLabels, pairMap, opt);
    proposal = proposeCommonCutoffs(rdf, opt);
    proposal = applyManualCutoffs(proposal, opt.PairCutoffs, opt.TotalCutoff);

    reviewFigure = [];
    if opt.ShowCutoffFigure
        try
            reviewFigure = plotCutoffReview(rdf, proposal);
        catch figureError
            warning('Cutoff review figure could not be generated: %s', figureError.message);
        end
    end
    if opt.ReviewCutoffs
        proposal = reviewCutoffsDialog(proposal);
    end
    proposal = finalizeCutoffs(proposal, rdf, opt);
    proposal = v36AuditCutoffs(proposal, records);
    if ~isempty(reviewFigure) && ishghandle(reviewFigure)
        close(reviewFigure);
    end

    % CN and BADF are written separately for each composition. CN and BADF
    % retain one independent series set for every XYZ structure.
    coordinationGroups = analyzeCoordinationByComposition(records, species, ...
        pairMap, proposal, opt, groupLabels, groupRecordIndices);
    badfGroups = analyzeBADFByComposition(records, species, pairMap, ...
        proposal, opt, groupLabels, groupRecordIndices);

    outputDir = fullfile(folderPath, opt.OutputDirName);
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end

    rdfPath = fullfile(outputDir, 'RDF_COMMON_all_XYZ.csv');
    cutoffPath = fullfile(outputDir, 'Cutoffs_COMMON.csv');
    writeRDFCSV(rdfPath, rdf);
    writeCutoffCSV(cutoffPath, proposal, opt.PBCDimensions);

    nGroups = numel(groupLabels);
    coordinationPaths = cell(nGroups, 1);
    badfPaths = cell(nGroups, 1);
    if opt.CompositionWideFiles
        for g = 1:nGroups
            safeLabel = sanitizeFilePart(groupLabels{g});
            coordinationPaths{g} = fullfile(outputDir, sprintf( ...
                'Coordination_%s_origin_wide.csv', safeLabel));
            badfPaths{g} = fullfile(outputDir, sprintf( ...
                'BADF_%s_origin_wide.csv', safeLabel));
            writeCoordinationCSV(coordinationPaths{g}, coordinationGroups(g).Coordination);
            writeBADFCSV(badfPaths{g}, badfGroups(g).BADF);
        end
    end

    % v3.5: one CN CSV and one BADF CSV for every individual XYZ structure.
    perStructureCNPaths = cell(0, 1);
    perStructureBADFPaths = cell(0, 1);
    if opt.PerStructureFiles
        usedNames = containers.Map('KeyType', 'char', 'ValueType', 'logical');
        overallMaxCN = 0;
        for g = 1:nGroups
            overallMaxCN = max(overallMaxCN, ...
                size(coordinationGroups(g).Coordination.data, 1) - 1);
        end
        padTo = max(overallMaxCN, 5);
        perStructureCNPaths = writePerStructureCoordinationFiles( ...
            outputDir, coordinationGroups, species, padTo, usedNames);
        perStructureBADFPaths = writePerStructureBADFFiles( ...
            outputDir, badfGroups, usedNames);
    end

    % Analyze all chemical environments on the SAME bond definition as v3.5.
    extended = v36AnalyzeAll(records, species, pairMap, proposal, opt, ...
        groupLabels, groupRecordIndices, coordinationGroups, badfGroups);
    [compactFiles, originLayout] = WRITE_Origin_blocks_v37(outputDir, extended, records, species, ...
        groupLabels, groupRecordIndices, opt);
    reportPath = fullfile(outputDir, 'ANALYSIS_ALL_IN_ONE.txt');
    v36WriteReport(reportPath, extended, records, species, proposal, opt, ...
        groupLabels, groupRecordIndices, compactFiles, rdfPath, cutoffPath, originLayout);

    if opt.Verbose
        fprintf('\nCommon cutoff used for every XYZ structure:\n');
        fprintf('  TOTAL = %.6f A (N=%d, depth z=%.2f, jackknife std=%.4f A)\n', ...
            proposal.totalFinal, proposal.totalBondCount, ...
            proposal.totalDepthZ, proposal.totalJackknifeStd);
        for p = 1:numel(proposal.pair)
            x = proposal.pair(p);
            fprintf(['  %-9s pair = %.6f A, effective = %.6f A, N=%d, ', ...
                'relerr=%.1f%%, z=%.2f, plateau=%.1f%%/A, jk=%.4f A\n'], ...
                x.Pair, x.FinalPairCutoff_A, x.FinalEffectiveCutoff_A, ...
                x.BondCountAtEffectiveCutoff, x.PoissonRelErr_pct, ...
                x.DepthSignificance_z, x.PlateauSlope_pctPerA, ...
                x.JackknifeStd_A);
        end
        fprintf('\nOutput files:\n');
        fprintf('  %s\n', rdfPath);
        fprintf('  %s\n', cutoffPath);
        if opt.CompositionWideFiles
            for g = 1:nGroups
                fprintf('  %s\n', coordinationPaths{g});
                fprintf('  %s\n', badfPaths{g});
            end
        end
        if opt.PerStructureFiles
            fprintf('  %d per-structure CN file(s):   CN_<xyz name>.csv\n', ...
                numel(perStructureCNPaths));
            fprintf('  %d per-structure BADF file(s): BADF_<xyz name>.csv\n', ...
                numel(perStructureBADFPaths));
        end
        fprintf('\n');
    end

    results = struct();
    results.Version = '3.7';
    results.OriginLayout = originLayout;
    results.Extended = extended;
    results.CompactFiles = compactFiles;
    results.AnalysisReportFile = reportPath;
    results.Options = opt;
    if opt.Verbose
        fprintf('\n6 compact plot CSV files + 2 diagnostic CSVs written.\n');
        fprintf('Upload this ONE file for analysis:\n  %s\n', reportPath);
    end
    results.Records = records;
    results.Species = species;
    results.RDF = rdf;
    results.Cutoffs = proposal;
    results.CoordinationByComposition = coordinationGroups;
    results.BADFByComposition = badfGroups;
    results.OutputDirectory = outputDir;
    results.RDFFile = rdfPath;
    results.CutoffFile = cutoffPath;
    results.CoordinationFiles = coordinationPaths;
    results.BADFFiles = badfPaths;
    results.PerStructureCoordinationFiles = perStructureCNPaths;
    results.PerStructureBADFFiles = perStructureBADFPaths;
end


function text = onOff(value)
    if value
        text = 'ON';
    else
        text = 'OFF';
    end
end


function files = listXYZFilesNatural(folderPath)
    entries = dir(folderPath);
    entries = entries(~[entries.isdir]);
    names = {entries.name};
    keep = false(size(names));
    for k = 1:numel(names)
        [~, ~, ext] = fileparts(names{k});
        keep(k) = strcmpi(ext, '.xyz');
    end
    files = entries(keep);
    if isempty(files)
        return;
    end

    keys = cell(numel(files), 1);
    for k = 1:numel(files)
        keys{k} = naturalSortKey(files(k).name);
    end
    [~, order] = sort(keys);
    files = files(order);
end


function key = naturalSortKey(name)
    parts = regexp(lower(name), '\d+|\D+', 'match');
    key = '';
    for k = 1:numel(parts)
        token = parts{k};
        if ~isempty(regexp(token, '^\d+$', 'once'))
            value = str2double(token);
            if isfinite(value)
                key = [key, sprintf('%020.0f', value)]; %#ok<AGROW>
            else
                key = [key, token]; %#ok<AGROW>
            end
        else
            key = [key, token]; %#ok<AGROW>
        end
    end
end


function records = readAllXYZFiles(folderPath, files)
    records = struct('fileName', {}, 'frameIndex', {}, 'displayName', {}, ...
        'symbols', {}, 'coords', {}, 'N', {}, 'groupKey', {}, ...
        'groupLabel', {}, 'compositionSpecies', {}, ...
        'compositionCounts', {}, 'box', {}, 'xyzComment', {}, 'xyzLattice', {});

    row = 0;
    for f = 1:numel(files)
        filePath = fullfile(folderPath, files(f).name);
        frames = readXYZFrames(filePath);
        for q = 1:numel(frames)
            [groupKey, groupLabel, compSpecies, compCounts] = ...
                compositionDescriptor(frames(q).symbols);
            row = row + 1;
            records(row).fileName = files(f).name; %#ok<AGROW>
            records(row).frameIndex = q;
            if numel(frames) == 1
                records(row).displayName = files(f).name;
            else
                records(row).displayName = sprintf('%s__frame%d', files(f).name, q);
            end
            records(row).symbols = frames(q).symbols;
            records(row).coords = frames(q).coords;
            records(row).N = numel(frames(q).symbols);
            records(row).groupKey = groupKey;
            records(row).groupLabel = groupLabel;
            records(row).compositionSpecies = compSpecies;
            records(row).compositionCounts = compCounts;
            records(row).box = [];
            records(row).xyzComment = frames(q).comment;
            records(row).xyzLattice = v36ParseLattice(frames(q).comment);
        end
    end
end


function frames = readXYZFrames(filePath)
    fid = fopen(filePath, 'rt');
    if fid < 0
        error('Could not open XYZ file: %s', filePath);
    end
    cleaner = onCleanup(@() fclose(fid)); %#ok<NASGU>

    frames = struct('symbols', {}, 'coords', {}, 'comment', {});
    frame = 0;
    while true
        firstLine = fgetl(fid);
        while ischar(firstLine) && isempty(strtrim(firstLine))
            firstLine = fgetl(fid);
        end
        if ~ischar(firstLine)
            break;
        end

        nAtoms = str2double(strtrim(firstLine));
        if ~isfinite(nAtoms) || nAtoms < 1 || abs(nAtoms-round(nAtoms)) > 0
            error('Invalid atom-count line in %s: %s', filePath, firstLine);
        end
        nAtoms = round(nAtoms);

        commentLine = fgetl(fid); %#ok<NASGU>
        if ~ischar(commentLine)
            error('Unexpected end of file after atom count in %s.', filePath);
        end

        symbols = cell(nAtoms, 1);
        coords = zeros(nAtoms, 3);
        for i = 1:nAtoms
            line = fgetl(fid);
            if ~ischar(line)
                error('Unexpected end of file in %s at atom %d/%d.', ...
                    filePath, i, nAtoms);
            end
            tokens = regexp(strtrim(line), '\s+', 'split');
            if numel(tokens) < 4
                error('XYZ line has fewer than four fields in %s at atom %d.', ...
                    filePath, i);
            end
            symbols{i} = canonicalElementSymbol(tokens{1});
            xyz = str2double(tokens(2:4));
            if any(~isfinite(xyz))
                error('Non-numeric coordinates in %s at atom %d.', filePath, i);
            end
            coords(i, :) = xyz;
        end

        frame = frame + 1;
        frames(frame).symbols = symbols; %#ok<AGROW>
        frames(frame).coords = coords;
        frames(frame).comment = commentLine;
    end
end


function symbol = canonicalElementSymbol(token)
    match = regexp(token, '^[A-Za-z]+', 'match', 'once');
    if isempty(match)
        error('Invalid element label: %s', token);
    end
    match = lower(match);
    symbol = [upper(match(1)), match(2:end)];
end


function [key, label, species, counts] = compositionDescriptor(symbols)
    species = v36OrderSpecies(unique(symbols));
    counts = zeros(numel(species), 1);
    for s = 1:numel(species)
        counts(s) = sum(strcmp(symbols, species{s}));
    end

    sortedSpecies = sort(species);
    sortedCounts = zeros(numel(sortedSpecies), 1);
    for s = 1:numel(sortedSpecies)
        sortedCounts(s) = sum(strcmp(symbols, sortedSpecies{s}));
    end
    divisor = sortedCounts(1);
    for s = 2:numel(sortedCounts)
        divisor = gcd(divisor, sortedCounts(s));
    end
    reducedCounts = sortedCounts / divisor;
    keyParts = cell(numel(sortedSpecies), 1);
    for s = 1:numel(sortedSpecies)
        keyParts{s} = sprintf('%s%d', sortedSpecies{s}, reducedCounts(s));
    end
    key = strjoin(keyParts, '_');

    atomicPercent = 100 * counts / sum(counts);
    label = '';
    for s = 1:numel(species)
        if abs(atomicPercent(s) - round(atomicPercent(s))) < 1e-10
            amountText = sprintf('%d', round(atomicPercent(s)));
        else
            amountText = sprintf('%.4g', atomicPercent(s));
        end
        label = [label, species{s}, amountText]; %#ok<AGROW>
    end
end


function [groupKeys, groupLabels, groupRecordIndices] = ...
        describeCompositionGroups(records, verbose)
    groupKeys = unique({records.groupKey}, 'stable');
    nGroups = numel(groupKeys);
    groupLabels = cell(nGroups, 1);
    groupRecordIndices = cell(nGroups, 1);

    if verbose
        fprintf('\nDetected composition group(s), in cell-input row order:\n');
    end
    for g = 1:nGroups
        idx = find(strcmp({records.groupKey}, groupKeys{g}));
        groupRecordIndices{g} = idx;
        groupLabels{g} = records(idx(1)).groupLabel;
        if verbose
            fprintf('  %d) %-20s : %d frame(s)\n', ...
                g, groupLabels{g}, numel(idx));
        end
    end
end


function boxes = resolveBoxes(cellInput, groupLabels, records, groupRecordIndices)
    nGroups = numel(groupLabels);
    if isempty(cellInput)
        prompts = cell(3*nGroups, 1);
        defaults = repmat({''}, 3*nGroups, 1);
        row = 0;
        for g = 1:nGroups
            sample = records(groupRecordIndices{g}(1));
            countText = compositionCountText(sample.compositionSpecies, ...
                sample.compositionCounts);
            row = row + 1;
            prompts{row} = sprintf('%s (%s): a [A]', groupLabels{g}, countText);
            row = row + 1;
            prompts{row} = sprintf('%s (%s): b [A]', groupLabels{g}, countText);
            row = row + 1;
            prompts{row} = sprintf('%s (%s): c [A]', groupLabels{g}, countText);
        end
        answers = inputdlg(prompts, 'Cell parameters for every composition', ...
            repmat([1 66], numel(prompts), 1), defaults);
        if isempty(answers)
            error('Cell-parameter input was cancelled.');
        end
        values = str2double(answers);
        if any(~isfinite(values)) || any(values <= 0)
            error('All cell parameters must be positive numeric values.');
        end
        boxes = reshape(values, 3, nGroups).';
    else
        if ~isnumeric(cellInput) || ndims(cellInput) ~= 2 || size(cellInput, 2) ~= 3
            error('cellInput must be [a b c] or an Ngroup-by-3 matrix.');
        end
        if size(cellInput, 1) == 1
            boxes = repmat(double(cellInput), nGroups, 1);
        elseif size(cellInput, 1) == nGroups
            boxes = double(cellInput);
        else
            error('cellInput has %d row(s), but %d composition group(s) were detected.', ...
                size(cellInput, 1), nGroups);
        end
        if any(~isfinite(boxes(:))) || any(boxes(:) <= 0)
            error('All box lengths must be positive finite values.');
        end
    end
end


function text = compositionCountText(species, counts)
    pieces = cell(numel(species), 1);
    for s = 1:numel(species)
        pieces{s} = sprintf('%s=%d', species{s}, counts(s));
    end
    text = strjoin(pieces, ', ');
end


function records = assignBoxesToRecords(records, groupKeys, boxes)
    for k = 1:numel(records)
        g = find(strcmp(groupKeys, records(k).groupKey), 1, 'first');
        records(k).box = boxes(g, :);
    end
end


function reportDuplicateStructures(records, pbcMask, tolerance)
    n = numel(records);
    found = false;
    for i = 1:(n-1)
        for j = (i+1):n
            if records(i).N ~= records(j).N || ...
                    ~isequal(records(i).symbols, records(j).symbols)
                continue;
            end
            if any(abs(records(i).box - records(j).box) > tolerance)
                continue;
            end
            a = wrapCoordinates(records(i).coords, records(i).box, pbcMask);
            b = wrapCoordinates(records(j).coords, records(j).box, pbcMask);
            delta = minimumImage(a-b, records(i).box, pbcMask);
            if max(abs(delta(:))) <= tolerance
                if ~found
                    fprintf('\nDuplicate-coordinate warning:\n');
                    found = true;
                end
                fprintf('  %s  ==  %s (within %.3g A)\n', ...
                    records(i).displayName, records(j).displayName, tolerance);
            end
        end
    end
end


function species = collectSpecies(records)
    symbols = vertcat(records.symbols);
    species = v36OrderSpecies(unique(symbols));
end


function [pairAtom1, pairAtom2, pairLabels, pairMap] = buildPairList(species)
    nSpecies = numel(species);
    pairAtom1 = [];
    pairAtom2 = [];
    pairLabels = {};

    % Heteropolar pairs first.
    for i = 1:(nSpecies-1)
        for j = (i+1):nSpecies
            pairAtom1(end+1, 1) = i; %#ok<AGROW>
            pairAtom2(end+1, 1) = j; %#ok<AGROW>
            pairLabels{end+1, 1} = sprintf('%s-%s', species{i}, species{j}); %#ok<AGROW>
        end
    end
    % Homopolar pairs next.
    for i = 1:nSpecies
        pairAtom1(end+1, 1) = i; %#ok<AGROW>
        pairAtom2(end+1, 1) = i; %#ok<AGROW>
        pairLabels{end+1, 1} = sprintf('%s-%s', species{i}, species{i}); %#ok<AGROW>
    end

    pairMap = zeros(nSpecies, nSpecies);
    for p = 1:numel(pairLabels)
        i = pairAtom1(p);
        j = pairAtom2(p);
        pairMap(i, j) = p;
        pairMap(j, i) = p;
    end
end


function rdf = calculateCommonRDF(records, species, pairAtom1, pairAtom2, ...
        pairLabels, pairMap, opt)
    nSpecies = numel(species);
    nPairs = numel(pairLabels);

    safeRMax = Inf;
    for k = 1:numel(records)
        safeRMax = min(safeRMax, 0.5*min(records(k).box));
    end
    if isempty(opt.RMax)
        requestedRMax = safeRMax;
    else
        requestedRMax = min(opt.RMax, safeRMax);
        if opt.RMax > safeRMax + 1e-12
            warning('RMax was reduced to min(a,b,c)/2 = %.6f A.', safeRMax);
        end
    end

    nBins = floor(requestedRMax/opt.BinWidth);
    if nBins < 10
        error('RMax/BinWidth gives fewer than ten bins.');
    end
    rMax = nBins*opt.BinWidth;
    edges = (0:nBins).'*opt.BinWidth;
    r = 0.5*(edges(1:end-1)+edges(2:end));
    shellVolume = (4*pi/3)*(edges(2:end).^3-edges(1:end-1).^3);

    observed = zeros(nBins, nPairs);
    expected = zeros(nBins, nPairs);
    nRecords = numel(records);
    observedPerRecord = zeros(nBins, nPairs, nRecords);
    expectedPerRecord = zeros(nBins, nPairs, nRecords);

    for frame = 1:numel(records)
        box = records(frame).box;
        volume = prod(box);
        coords = wrapCoordinates(records(frame).coords, box, opt.PBCDimensions);
        symbols = records(frame).symbols;
        typeIndex = symbolsToTypeIndex(symbols, species, records(frame).fileName);
        typeCounts = accumarray(typeIndex, 1, [nSpecies, 1]);
        nAtoms = records(frame).N;
        frameObserved = zeros(nBins, nPairs);

        for i = 1:(nAtoms-1)
            delta = bsxfun(@minus, coords((i+1):end, :), coords(i, :));
            delta = minimumImage(delta, box, opt.PBCDimensions);
            distances = sqrt(sum(delta.^2, 2));
            valid = distances < rMax;
            if ~any(valid)
                continue;
            end
            distances = distances(valid);
            otherTypes = typeIndex((i+1):end);
            otherTypes = otherTypes(valid);
            binIndex = floor(distances/opt.BinWidth)+1;
            pairIndex = pairMap(typeIndex(i), otherTypes);
            linearIndex = sub2ind([nBins, nPairs], binIndex(:), pairIndex(:));
            increment = accumarray(linearIndex, 1, [nBins*nPairs, 1]);
            frameObserved = frameObserved + reshape(increment, [nBins, nPairs]);
        end
        observed = observed + frameObserved;
        observedPerRecord(:, :, frame) = frameObserved;

        for p = 1:nPairs
            a = pairAtom1(p);
            b = pairAtom2(p);
            if a == b
                numberOfPairs = typeCounts(a)*(typeCounts(a)-1)/2;
            else
                numberOfPairs = typeCounts(a)*typeCounts(b);
            end
            frameExpected = numberOfPairs*shellVolume/volume;
            expected(:, p) = expected(:, p) + frameExpected;
            expectedPerRecord(:, p, frame) = frameExpected;
        end
    end

    gRaw = observed./expected;
    gRaw(expected == 0) = NaN;
    gSmooth = nan(size(gRaw));
    gCutoff = nan(size(gRaw));
    cutoffSigmaPerPair = repmat(opt.CutoffSmoothSigma, nPairs, 1);
    provisionalShellCount = zeros(nPairs, 1);
    for p = 1:nPairs
        % Provisional first-shell region for the count-adaptive bandwidth:
        % the covalent-radius cap, or the peak-search limit as fallback.
        regionUpper = pairCovalentCap(species{pairAtom1(p)}, ...
            species{pairAtom2(p)}, opt);
        if ~isfinite(regionUpper)
            regionUpper = opt.PeakSearchRange(2);
        end
        provisionalShellCount(p) = sum(observed(r <= regionUpper, p));
        cutoffSigmaPerPair(p) = computeAdaptiveSigma( ...
            provisionalShellCount(p), opt);
        gSmooth(:, p) = gaussianSmoothReflect(gRaw(:, p), ...
            opt.SmoothSigma, opt.BinWidth);
        gCutoff(:, p) = gaussianSmoothReflect(gRaw(:, p), ...
            cutoffSigmaPerPair(p), opt.BinWidth);
    end

    observedTotal = sum(observed, 2);
    expectedTotal = sum(expected, 2);
    gTotalRaw = observedTotal./expectedTotal;
    gTotalRaw(expectedTotal == 0) = NaN;
    gTotalSmooth = gaussianSmoothReflect(gTotalRaw, ...
        opt.SmoothSigma, opt.BinWidth);
    gTotalCutoff = gaussianSmoothReflect(gTotalRaw, ...
        opt.CutoffSmoothSigma, opt.BinWidth);

    pairDetection = repmat(emptyDetection(), nPairs, 1);
    for p = 1:nPairs
        pairDetection(p) = detectFirstPeakAndMinimum(r, gCutoff(:, p), opt, Inf);
    end
    totalDetection = detectFirstPeakAndMinimum(r, gTotalCutoff, opt, Inf);

    rdf = struct();
    rdf.species = species;
    rdf.pairAtom1 = pairAtom1;
    rdf.pairAtom2 = pairAtom2;
    rdf.pairLabels = pairLabels;
    rdf.pairMap = pairMap;
    rdf.r = r;
    rdf.edges = edges;
    rdf.rMax = rMax;
    rdf.observed = observed;
    rdf.expected = expected;
    rdf.gRaw = gRaw;
    rdf.gSmooth = gSmooth;
    rdf.gCutoff = gCutoff;
    rdf.observedTotal = observedTotal;
    rdf.expectedTotal = expectedTotal;
    rdf.gTotalRaw = gTotalRaw;
    rdf.gTotalSmooth = gTotalSmooth;
    rdf.gTotalCutoff = gTotalCutoff;
    rdf.observedPerRecord = observedPerRecord;
    rdf.expectedPerRecord = expectedPerRecord;
    rdf.cutoffSigmaPerPair = cutoffSigmaPerPair;
    rdf.provisionalShellCount = provisionalShellCount;
    rdf.pairDetection = pairDetection;
    rdf.totalDetection = totalDetection;
end


function coords = wrapCoordinates(coords, box, pbcMask)
    coords = double(coords);
    for dim = 1:3
        if pbcMask(dim)
            coords(:, dim) = mod(coords(:, dim), box(dim));
        end
    end
end


function delta = minimumImage(delta, box, pbcMask)
    for dim = 1:3
        if pbcMask(dim)
            delta(:, dim) = delta(:, dim) - ...
                round(delta(:, dim)/box(dim))*box(dim);
        end
    end
end


function typeIndex = symbolsToTypeIndex(symbols, species, fileName)
    typeIndex = zeros(numel(symbols), 1);
    for s = 1:numel(species)
        typeIndex(strcmp(symbols, species{s})) = s;
    end
    if any(typeIndex == 0)
        error('An element in %s was not mapped to the global species list.', fileName);
    end
end


function ySmooth = gaussianSmoothReflect(y, sigmaA, dr)
    y = y(:);
    if sigmaA <= 0 || numel(y) < 3
        ySmooth = y;
        return;
    end

    if any(~isfinite(y))
        finiteMask = isfinite(y);
        if nnz(finiteMask) < 2
            ySmooth = y;
            return;
        end
        y = interp1(find(finiteMask), y(finiteMask), (1:numel(y)).', ...
            'linear', 'extrap');
    end

    sigmaBins = sigmaA/dr;
    radius = max(1, ceil(4*sigmaBins));
    radius = min(radius, numel(y)-1);
    x = (-radius:radius).';
    kernel = exp(-0.5*(x/sigmaBins).^2);
    kernel = kernel/sum(kernel);

    leftPad = flipud(y(2:(radius+1)));
    rightPad = flipud(y((end-radius):(end-1)));
    padded = [leftPad; y; rightPad];
    ySmooth = conv(padded, kernel, 'valid');
end


function detected = emptyDetection()
    detected = struct('peakPosition', NaN, 'peakHeight', NaN, ...
        'peakProminence', NaN, 'minimumPosition', NaN, ...
        'minimumHeight', NaN, 'cutoff', NaN, ...
        'minimumToPeakRatio', NaN, 'usedPeakFallback', false, ...
        'usedMinimumFallback', false, 'status', 'REVIEW_NO_VALID_DATA');
end


function detected = detectFirstPeakAndMinimum(r, y, opt, upperLimit)
    detected = emptyDetection();
    r = r(:);
    y = y(:);
    valid = isfinite(r) & isfinite(y);
    if nnz(valid) < 5
        return;
    end

    localMax = find(y(2:end-1) >= y(1:end-2) & ...
                    y(2:end-1) > y(3:end)) + 1;
    localMin = find(y(2:end-1) <= y(1:end-2) & ...
                    y(2:end-1) < y(3:end)) + 1;

    peakStart = opt.PeakSearchRange(1);
    peakEnd = min([opt.PeakSearchRange(2), r(end), upperLimit]);
    searchIndex = find(r >= peakStart & r <= peakEnd & isfinite(y));
    if isempty(searchIndex)
        detected.status = 'REVIEW_PEAK_RANGE_OUTSIDE_RDF';
        return;
    end

    maxInSearch = max(y(searchIndex));
    heightThreshold = max(opt.MinPeakAbsoluteHeight, ...
        opt.MinPeakRelativeHeight*maxInSearch);
    prominenceThreshold = max(opt.MinPeakAbsoluteProminence, ...
        opt.MinPeakProminenceFraction*maxInSearch);

    candidates = localMax(r(localMax) >= peakStart & r(localMax) <= peakEnd);
    peakIndex = NaN;
    selectedProminence = NaN;
    usedPeakFallback = false;

    for q = 1:numel(candidates)
        candidate = candidates(q);
        rightEndR = min([r(candidate)+opt.PeakProminenceWindow, r(end), upperLimit]);
        rightEndIndex = find(r <= rightEndR, 1, 'last');
        leftMin = min(y(searchIndex(1):candidate));
        rightMin = min(y(candidate:rightEndIndex));
        prominence = y(candidate)-max(leftMin, rightMin);
        if y(candidate) >= heightThreshold && prominence >= prominenceThreshold
            peakIndex = candidate;
            selectedProminence = prominence;
            break;
        end
    end

    if ~isfinite(peakIndex)
        [~, relativeMaximum] = max(y(searchIndex));
        peakIndex = searchIndex(relativeMaximum);
        rightEndR = min([r(peakIndex)+opt.PeakProminenceWindow, r(end), upperLimit]);
        rightEndIndex = find(r <= rightEndR, 1, 'last');
        leftMin = min(y(searchIndex(1):peakIndex));
        rightMin = min(y(peakIndex:rightEndIndex));
        selectedProminence = y(peakIndex)-max(leftMin, rightMin);
        usedPeakFallback = true;
    end

    detected.peakPosition = r(peakIndex);
    detected.peakHeight = y(peakIndex);
    detected.peakProminence = selectedProminence;
    detected.usedPeakFallback = usedPeakFallback;

    minimumStartR = r(peakIndex)+opt.MinPeakToMinimum;
    minimumEndR = min([r(peakIndex)+opt.MinimumSearchWidth, r(end), upperLimit]);
    minimumCandidates = localMin(r(localMin) >= minimumStartR & ...
                                 r(localMin) <= minimumEndR);

    minimumIndex = NaN;
    usedMinimumFallback = false;
    depthThreshold = opt.MaxMinimumToPeakRatio*y(peakIndex);
    for q = 1:numel(minimumCandidates)
        candidate = minimumCandidates(q);
        if y(candidate) <= depthThreshold
            minimumIndex = candidate;
            break;
        end
    end

    if ~isfinite(minimumIndex)
        minimumSearchIndex = find(r >= minimumStartR & r <= minimumEndR);
        if isempty(minimumSearchIndex)
            if usedPeakFallback
                detected.status = 'REVIEW_PEAK_FALLBACK_AND_NO_MINIMUM_RANGE';
            else
                detected.status = 'REVIEW_NO_MINIMUM_RANGE';
            end
            return;
        end
        [~, relativeMinimum] = min(y(minimumSearchIndex));
        minimumIndex = minimumSearchIndex(relativeMinimum);
        usedMinimumFallback = true;
    end

    detected.minimumPosition = r(minimumIndex);
    detected.minimumHeight = y(minimumIndex);
    detected.cutoff = r(minimumIndex);
    detected.minimumToPeakRatio = y(minimumIndex)/max(y(peakIndex), eps);
    detected.usedMinimumFallback = usedMinimumFallback;

    if usedPeakFallback && usedMinimumFallback
        detected.status = 'REVIEW_PEAK_AND_MINIMUM_FALLBACK';
    elseif usedPeakFallback
        detected.status = 'REVIEW_PEAK_FALLBACK';
    elseif usedMinimumFallback
        detected.status = 'REVIEW_MINIMUM_FALLBACK';
    else
        detected.status = 'OK';
    end
end


function proposal = proposeCommonCutoffs(rdf, opt)
    nPairs = numel(rdf.pairLabels);

    totalRaw = rdf.totalDetection.cutoff;
    totalPeak = rdf.totalDetection.peakPosition;

    pairCaps = nan(nPairs, 1);
    for p = 1:nPairs
        atom1 = rdf.species{rdf.pairAtom1(p)};
        atom2 = rdf.species{rdf.pairAtom2(p)};
        pairCaps(p) = pairCovalentCap(atom1, atom2, opt);
    end
    finiteCaps = pairCaps(isfinite(pairCaps));
    if isempty(finiteCaps)
        maxCovalentCap = NaN;
    else
        maxCovalentCap = max(finiteCaps);
    end

    [totalAuto, totalCorrection, totalStatus] = autoTotalCutoffFromCurve( ...
        rdf.r, rdf.gTotalCutoff, rdf.totalDetection, opt, ...
        maxCovalentCap, rdf.rMax);
    totalDepthZ = minimumDepthSignificance(rdf.r, rdf.observedTotal, ...
        rdf.expectedTotal, rdf.totalDetection, opt.CutoffSmoothSigma);

    pair = repmat(struct('Pair', '', 'Atom1', '', 'Atom2', '', ...
        'FirstPeak_A', NaN, 'RawFirstMinimum_A', NaN, ...
        'AutoPairCutoff_A', NaN, 'FinalPairCutoff_A', NaN, ...
        'FinalEffectiveCutoff_A', NaN, ...
        'BondCountAtEffectiveCutoff', 0, 'PoissonRelErr_pct', NaN, ...
        'DepthSignificance_z', NaN, 'PlateauSlope_pctPerA', NaN, ...
        'DetectSigma_A', NaN, 'JackknifeStd_A', NaN, ...
        'Source', 'AUTO', 'Correction', '', 'Status', ''), nPairs, 1);

    for p = 1:nPairs
        atom1 = rdf.species{rdf.pairAtom1(p)};
        atom2 = rdf.species{rdf.pairAtom2(p)};
        raw = rdf.pairDetection(p);
        sigmaP = rdf.cutoffSigmaPerPair(p);

        [autoCut, correction, status] = autoPairCutoffFromCurve( ...
            rdf.r, rdf.gCutoff(:, p), raw, opt, pairCaps(p), ...
            totalAuto, rdf.rMax, rdf.pairLabels{p});
        if sigmaP > opt.CutoffSmoothSigma + 1e-12
            correction = appendStatus(correction, 'ADAPTIVE_SIGMA');
        end
        effective = min(autoCut, totalAuto);
        bondCount = countObservedPairsBelowCutoff(rdf, p, effective);
        if bondCount < opt.RarePairMinBondCount
            status = appendStatus(status, 'RARE_PAIR_REVIEW');
        end

        % Poisson significance of the detected first-minimum depth.
        depthZ = minimumDepthSignificance(rdf.r, rdf.observed(:, p), ...
            rdf.expected(:, p), raw, sigmaP);
        if isfinite(depthZ) && depthZ < opt.MinimumDepthZ
            status = appendStatus(status, 'MINIMUM_DEPTH_LOW_Z');
        end

        if isfinite(raw.cutoff) && raw.cutoff > totalAuto+1e-12
            correction = appendStatus(correction, 'CAPPED_BY_TOTAL_RDF');
        end

        pair(p).Pair = rdf.pairLabels{p};
        pair(p).Atom1 = atom1;
        pair(p).Atom2 = atom2;
        pair(p).FirstPeak_A = raw.peakPosition;
        pair(p).RawFirstMinimum_A = raw.cutoff;
        pair(p).AutoPairCutoff_A = autoCut;
        pair(p).FinalPairCutoff_A = autoCut;
        pair(p).FinalEffectiveCutoff_A = effective;
        pair(p).BondCountAtEffectiveCutoff = bondCount;
        if bondCount > 0
            pair(p).PoissonRelErr_pct = 100/sqrt(bondCount);
        end
        pair(p).DepthSignificance_z = depthZ;
        pair(p).DetectSigma_A = sigmaP;
        pair(p).Source = 'AUTO';
        pair(p).Correction = correction;
        pair(p).Status = status;
    end

    totalJackknifeStd = NaN;
    if opt.JackknifeCutoffStd
        [totalJackknifeStd, pairJackknifeStd] = jackknifeCutoffStd( ...
            rdf, opt, pairCaps, maxCovalentCap, totalAuto);
        for p = 1:nPairs
            pair(p).JackknifeStd_A = pairJackknifeStd(p);
        end
    end

    proposal = struct();
    proposal.totalPeak = totalPeak;
    proposal.totalRaw = totalRaw;
    proposal.totalAuto = totalAuto;
    proposal.totalFinal = totalAuto;
    proposal.totalSource = 'AUTO';
    proposal.totalCorrection = totalCorrection;
    proposal.totalStatus = totalStatus;
    proposal.totalDepthZ = totalDepthZ;
    proposal.totalDetectSigma = opt.CutoffSmoothSigma;
    proposal.totalJackknifeStd = totalJackknifeStd;
    proposal.totalBondCount = NaN;
    proposal.totalPoissonRelErr = NaN;
    proposal.totalPlateauSlope = NaN;
    proposal.pair = pair;
end


function cap = pairCovalentCap(atom1, atom2, opt)
    if ~opt.UseCovalentRadiusGuard
        cap = NaN;
        return;
    end
    r1 = covalentRadiusA(atom1);
    r2 = covalentRadiusA(atom2);
    if isfinite(r1) && isfinite(r2)
        cap = opt.CovalentRadiusScale*(r1+r2);
    else
        cap = NaN;
    end
end


function radius = covalentRadiusA(symbol)
    names = {'H','He','Li','Be','B','C','N','O','F','Ne', ...
        'Na','Mg','Al','Si','P','S','Cl','Ar','K','Ca', ...
        'Sc','Ti','V','Cr','Mn','Fe','Co','Ni','Cu','Zn', ...
        'Ga','Ge','As','Se','Br','Kr','Rb','Sr','Y','Zr', ...
        'Nb','Mo','Tc','Ru','Rh','Pd','Ag','Cd','In','Sn', ...
        'Sb','Te','I','Xe','Cs','Ba','La','Ce','Pr','Nd', ...
        'Hf','Ta','W','Re','Os','Ir','Pt','Au','Hg','Tl','Pb','Bi'};
    values = [0.31,0.28,1.28,0.96,0.84,0.76,0.71,0.66,0.57,0.58, ...
        1.66,1.41,1.21,1.11,1.07,1.05,1.02,1.06,2.03,1.76, ...
        1.70,1.60,1.53,1.39,1.39,1.32,1.26,1.24,1.32,1.22, ...
        1.22,1.20,1.19,1.20,1.20,1.16,2.20,1.95,1.90,1.75, ...
        1.64,1.54,1.47,1.46,1.42,1.39,1.45,1.44,1.42,1.39, ...
        1.39,1.38,1.39,1.40,2.44,2.15,2.07,2.04,2.03,2.01, ...
        1.75,1.70,1.62,1.51,1.44,1.41,1.36,1.36,1.32,1.45,1.46,1.48];
    idx = find(strcmp(names, symbol), 1, 'first');
    if isempty(idx)
        radius = NaN;
    else
        radius = values(idx);
    end
end


function [value, correction, status] = correctedMinimumWithinCap( ...
        r, y, rawDetection, lowerLimit, upperLimit, opt, label)
    value = rawDetection.cutoff;
    correction = 'NONE';
    status = rawDetection.status;

    if ~isfinite(rawDetection.peakPosition)
        value = min([upperLimit, opt.PeakSearchRange(2), r(end)]);
        correction = [label, '_NO_PEAK_USE_GUARD'];
        status = 'REVIEW_NO_PEAK_USE_GUARD';
        return;
    end
    upperLimit = min(upperLimit, r(end));
    if upperLimit <= lowerLimit
        value = upperLimit;
        correction = [label, '_GUARD_RANGE_COLLAPSED'];
        status = 'REVIEW_GUARD_RANGE_COLLAPSED';
        return;
    end

    acceptable = isfinite(value) && value >= lowerLimit && ...
        value <= upperLimit+1e-12 && ...
        rawDetection.minimumToPeakRatio <= opt.MaxMinimumToPeakRatio;
    if acceptable
        return;
    end

    constrained = detectFirstPeakAndMinimum(r, y, opt, upperLimit);
    if isfinite(constrained.cutoff) && constrained.cutoff >= lowerLimit && ...
            constrained.cutoff <= upperLimit+1e-12
        value = constrained.cutoff;
        correction = [label, '_REDETECTED_WITHIN_GUARD'];
        status = constrained.status;
        return;
    end

    searchIdx = find(r >= lowerLimit & r <= upperLimit & isfinite(y));
    if isempty(searchIdx)
        value = upperLimit;
        correction = [label, '_NO_VALID_MINIMUM_USE_GUARD'];
        status = 'REVIEW_NO_VALID_MINIMUM_USE_GUARD';
        return;
    end
    [~, local] = min(y(searchIdx));
    idx = searchIdx(local);
    value = r(idx);
    if idx == searchIdx(end)
        value = upperLimit;
        correction = [label, '_MONOTONIC_OR_WEAK_USE_GUARD'];
        status = 'REVIEW_MONOTONIC_OR_WEAK_USE_GUARD';
    else
        correction = [label, '_GLOBAL_MINIMUM_WITHIN_GUARD'];
        status = 'REVIEW_GLOBAL_MINIMUM_WITHIN_GUARD';
    end
end


function count = countObservedPairsBelowCutoff(rdf, pairIndex, cutoff)
    if ~isfinite(cutoff)
        count = 0;
    else
        count = sum(rdf.observed(rdf.r <= cutoff, pairIndex));
    end
end


function sigma = computeAdaptiveSigma(shellCount, opt)
%COMPUTEADAPTIVESIGMA Count-adaptive detection bandwidth for rare pairs.
%   Gaussian smoothing of g(r) is a kernel-density estimate; its noise per
%   point scales as 1/sqrt(N*h). When the first-shell count N drops, the
%   bandwidth must widen or Poisson noise creates spurious first minima.
%   MISE-optimal KDE bandwidths grow as N^(-1/5) (Silverman 1986); a
%   slightly stronger N^(-1/3) is used because the first-shell support is
%   fixed. MaxCutoffSmoothSigma bounds the growth so genuine peak/minimum
%   structure (0.4-0.6 A scale) is never washed out. Only the cutoff
%   DETECTION curve adapts; the reported gSmooth columns are unchanged.
    sigma = opt.CutoffSmoothSigma;
    if ~opt.AdaptiveRareSmoothing
        return;
    end
    n = max(shellCount, 1);
    if n >= opt.LowCountThreshold
        return;
    end
    sigma = opt.CutoffSmoothSigma * (opt.LowCountThreshold/n)^(1/3);
    sigma = min(sigma, opt.MaxCutoffSmoothSigma);
    sigma = max(sigma, opt.CutoffSmoothSigma);
end


function [value, correction, status] = autoTotalCutoffFromCurve( ...
        r, y, rawDetection, opt, maxCovalentCap, rMax)
%AUTOTOTALCUTOFFFROMCURVE Guarded automatic total cutoff from one curve.
    if isfinite(rawDetection.peakPosition)
        peakForGuard = rawDetection.peakPosition;
    else
        peakForGuard = opt.PeakSearchRange(1);
    end
    totalUpper = min(rMax, peakForGuard+opt.MaxPeakToTotalCutoff);
    if opt.UseCovalentRadiusGuard && isfinite(maxCovalentCap)
        totalUpper = min(totalUpper, maxCovalentCap);
    end
    totalLower = peakForGuard+opt.MinPeakToMinimum;
    [value, correction, status] = correctedMinimumWithinCap( ...
        r, y, rawDetection, totalLower, totalUpper, opt, 'TOTAL');
end


function [value, correction, status] = autoPairCutoffFromCurve( ...
        r, y, rawDetection, opt, covCap, totalRef, rMax, label)
%AUTOPAIRCUTOFFFROMCURVE Guarded automatic pair cutoff from one curve.
%   Shared by the full-sample proposal and every jackknife replicate so
%   that both paths use the identical correction ladder.
    if isfinite(rawDetection.peakPosition)
        peakForGuard = rawDetection.peakPosition;
    else
        peakForGuard = opt.PeakSearchRange(1);
    end
    pairUpper = min([rMax, totalRef, peakForGuard+opt.MaxPeakToPairCutoff]);
    if opt.UseCovalentRadiusGuard && isfinite(covCap)
        pairUpper = min(pairUpper, covCap);
    end
    pairLower = peakForGuard+opt.MinPeakToMinimum;
    [value, correction, status] = correctedMinimumWithinCap( ...
        r, y, rawDetection, pairLower, pairUpper, opt, label);
end


function z = minimumDepthSignificance(r, observedColumn, expectedColumn, ...
        detection, sigmaA)
%MINIMUMDEPTHSIGNIFICANCE Poisson z-score of the first-minimum depth.
%   Histogram counts are Poisson distributed, so g = O/E carries the
%   counting error sigma_g = sqrt(O)/E per integration window. The score
%   z = (g_peak - g_min)/sqrt(s_peak^2 + s_min^2) states how many standard
%   errors separate the detected peak from the detected minimum. Below the
%   MinimumDepthZ threshold the minimum cannot be distinguished from noise
%   and the automatic cutoff must be reviewed or entered manually.
    z = NaN;
    if numel(r) < 3
        return;
    end
    if ~isfinite(detection.peakPosition) || ~isfinite(detection.minimumPosition)
        return;
    end
    dr = r(2) - r(1);
    halfWidthBins = max(2, round(sigmaA/dr));
    [gPk, sPk] = windowGAndSigma(r, observedColumn, expectedColumn, ...
        detection.peakPosition, halfWidthBins);
    [gMn, sMn] = windowGAndSigma(r, observedColumn, expectedColumn, ...
        detection.minimumPosition, halfWidthBins);
    if ~all(isfinite([gPk, sPk, gMn, sMn]))
        return;
    end
    z = (gPk - gMn)/sqrt(sPk^2 + sMn^2 + eps);
end


function [g, s] = windowGAndSigma(r, observedColumn, expectedColumn, ...
        center, halfWidthBins)
%WINDOWGANDSIGMA Windowed g = O/E and its Poisson standard error sqrt(O)/E.
    idx = find(r >= center, 1, 'first');
    if isempty(idx)
        idx = numel(r);
    end
    lo = max(1, idx - halfWidthBins);
    hi = min(numel(r), idx + halfWidthBins);
    O = sum(observedColumn(lo:hi));
    E = sum(expectedColumn(lo:hi));
    if ~isfinite(E) || E <= 0
        g = NaN;
        s = NaN;
        return;
    end
    g = O/E;
    s = sqrt(max(O, 1))/E;
end


function slope = plateauSlopeAtCutoff(r, observedColumn, cutoff, opt)
%PLATEAUSLOPEATCUTOFF Percent of first-shell bonds added per Angstrom.
%   The first minimum of g(r) coincides with a plateau of the running
%   coordination integral n(r) (cumulative bond count). The relative slope
%   of that integral at the cutoff measures how well the first and second
%   shells separate; because it is an integral quantity it is far less
%   noisy than g(r) itself, which makes it the more reliable diagnostic
%   for rare pairs. Small values (a few %/A) indicate a clean plateau.
    slope = NaN;
    if ~isfinite(cutoff)
        return;
    end
    C = cumsum(double(observedColumn(:)));
    rLo = max(r(1), cutoff - opt.PlateauHalfWidth);
    rHi = min(r(end), cutoff + opt.PlateauHalfWidth);
    if rHi <= rLo
        return;
    end
    cAt = interpCumulative(r, C, cutoff);
    if ~isfinite(cAt) || cAt <= 0
        return;
    end
    slope = 100*(interpCumulative(r, C, rHi) - interpCumulative(r, C, rLo)) ...
        / (cAt*(rHi - rLo));
end


function v = interpCumulative(r, C, x)
    x = min(max(x, r(1)), r(end));
    v = interp1(r(:), C(:), x, 'linear');
end


function [totalStd, pairStd] = jackknifeCutoffStd(rdf, opt, pairCaps, ...
        maxCovalentCap, totalAutoFull)
%JACKKNIFECUTOFFSTD Leave-one-structure-out SE of every automatic cutoff.
%   Standard delete-1 jackknife (Tukey 1958; Efron 1982):
%       se = sqrt((m-1)/m * sum((theta_i - mean(theta))^2)).
%   Each replicate removes one XYZ structure from the pooled histograms and
%   reruns the identical detection ladder. Detection bandwidths and the
%   total-cutoff reference are held at their full-sample values so the
%   spread reflects sampling variability of the data only. A large SE
%   means the pooled minimum is dominated by individual structures - the
%   clearest sign that a rare pair needs a manually entered cutoff.
    nPairs = numel(rdf.pairLabels);
    pairStd = nan(nPairs, 1);
    totalStd = NaN;
    m = size(rdf.observedPerRecord, 3);
    if m < 3
        return;
    end

    obsSum = sum(rdf.observedPerRecord, 3);
    expSum = sum(rdf.expectedPerRecord, 3);
    totalValues = nan(m, 1);
    pairValues = nan(m, nPairs);

    for i = 1:m
        obsI = obsSum - rdf.observedPerRecord(:, :, i);
        expI = expSum - rdf.expectedPerRecord(:, :, i);

        obsTotI = sum(obsI, 2);
        expTotI = sum(expI, 2);
        gTotI = obsTotI./expTotI;
        gTotI(expTotI == 0) = NaN;
        yTot = gaussianSmoothReflect(gTotI, opt.CutoffSmoothSigma, opt.BinWidth);
        rawTot = detectFirstPeakAndMinimum(rdf.r, yTot, opt, Inf);
        totalValues(i) = autoTotalCutoffFromCurve(rdf.r, yTot, rawTot, ...
            opt, maxCovalentCap, rdf.rMax);

        for p = 1:nPairs
            gP = obsI(:, p)./expI(:, p);
            gP(expI(:, p) == 0) = NaN;
            yP = gaussianSmoothReflect(gP, ...
                rdf.cutoffSigmaPerPair(p), opt.BinWidth);
            rawP = detectFirstPeakAndMinimum(rdf.r, yP, opt, Inf);
            pairValues(i, p) = autoPairCutoffFromCurve(rdf.r, yP, rawP, ...
                opt, pairCaps(p), totalAutoFull, rdf.rMax, rdf.pairLabels{p});
        end
    end

    totalStd = jackknifeSE(totalValues);
    for p = 1:nPairs
        pairStd(p) = jackknifeSE(pairValues(:, p));
    end
end


function se = jackknifeSE(values)
    v = values(isfinite(values));
    m = numel(v);
    if m < 2
        se = NaN;
        return;
    end
    se = sqrt((m-1)/m * sum((v - mean(v)).^2));
end


function out = appendStatus(base, addition)

    if isempty(base) || strcmp(base, 'NONE')
        out = addition;
    elseif isempty(addition) || strcmp(addition, 'NONE')
        out = base;
    elseif ~isempty(strfind(base, addition)) %#ok<STREMP>
        out = base;
    else
        out = [base, ';', addition];
    end
end


function proposal = applyManualCutoffs(proposal, pairInput, totalInput)
    if ~isempty(totalInput)
        proposal.totalFinal = double(totalInput);
        proposal.totalSource = 'RUNNER_OR_NAME_VALUE';
        proposal.totalStatus = appendStatus(proposal.totalStatus, 'USER_OVERRIDE');
    end

    if isempty(pairInput)
        return;
    end

    nPairs = numel(proposal.pair);
    values = nan(nPairs, 1);

    if isnumeric(pairInput)
        if numel(pairInput) ~= nPairs
            error('Numeric PairCutoffs must contain exactly %d values.', nPairs);
        end
        values = double(pairInput(:));
    elseif isstruct(pairInput)
        fields = fieldnames(pairInput);
        for p = 1:nPairs
            target = matlab.lang.makeValidName(strrep(proposal.pair(p).Pair, '-', '_'));
            idx = find(strcmpi(fields, target), 1, 'first');
            if isempty(idx)
                reverse = matlab.lang.makeValidName([proposal.pair(p).Atom2, '_', proposal.pair(p).Atom1]);
                idx = find(strcmpi(fields, reverse), 1, 'first');
            end
            if ~isempty(idx)
                values(p) = pairInput.(fields{idx});
            end
        end
    elseif istable(pairInput)
        names = pairInput.Properties.VariableNames;
        pairCol = find(strcmpi(names, 'Pair'), 1, 'first');
        cutCol = find(strcmpi(names, 'Cutoff_A'), 1, 'first');
        if isempty(pairCol) || isempty(cutCol)
            error('PairCutoffs table must contain Pair and Cutoff_A.');
        end
        pairText = columnToCellstr(pairInput.(names{pairCol}));
        cutValue = columnToDouble(pairInput.(names{cutCol}));
        for p = 1:nPairs
            idx = find(strcmpi(pairText, proposal.pair(p).Pair), 1, 'last');
            if isempty(idx)
                reverse = [proposal.pair(p).Atom2, '-', proposal.pair(p).Atom1];
                idx = find(strcmpi(pairText, reverse), 1, 'last');
            end
            if ~isempty(idx)
                values(p) = cutValue(idx);
            end
        end
    else
        error('PairCutoffs must be empty, numeric, struct, or table.');
    end

    for p = 1:nPairs
        if isfinite(values(p))
            if values(p) <= 0
                error('Manual cutoff for %s must be positive.', proposal.pair(p).Pair);
            end
            proposal.pair(p).FinalPairCutoff_A = values(p);
            proposal.pair(p).Source = 'RUNNER_OR_NAME_VALUE';
            proposal.pair(p).Status = appendStatus( ...
                proposal.pair(p).Status, 'USER_OVERRIDE');
        end
    end
end


function text = columnToCellstr(column)
    if iscell(column)
        text = cell(numel(column), 1);
        for k = 1:numel(column)
            item = column{k};
            if ischar(item)
                text{k} = item;
            elseif isstring(item)
                text{k} = char(item);
            else
                text{k} = char(string(item));
            end
        end
    elseif ischar(column)
        text = cellstr(column);
    elseif isstring(column) || iscategorical(column)
        text = cellstr(column);
    else
        text = cellstr(string(column));
    end
    text = text(:);
end


function value = columnToDouble(column)
    if isnumeric(column)
        value = double(column(:));
    else
        value = str2double(columnToCellstr(column));
    end
end


function fig = plotCutoffReview(rdf, proposal)
    nPlots = 1+numel(rdf.pairLabels);
    nCols = 2;
    nRows = ceil(nPlots/nCols);
    fig = figure('Name', 'Common RDF cutoff review', 'NumberTitle', 'off', ...
        'Position', [80 80 1050 min(900, 280*nRows)]);

    subplot(nRows, nCols, 1);
    plot(rdf.r, rdf.gTotalCutoff, 'LineWidth', 1.2);
    hold on;
    addVerticalLine(proposal.totalRaw, '--');
    addVerticalLine(proposal.totalFinal, '-');
    hold off;
    xlabel('r (A)'); ylabel('g_{total}(r)'); grid on;
    title(sprintf('TOTAL: used %.3f A', proposal.totalFinal), ...
        'Interpreter', 'none');

    for p = 1:numel(rdf.pairLabels)
        subplot(nRows, nCols, p+1);
        plot(rdf.r, rdf.gCutoff(:, p), 'LineWidth', 1.2);
        hold on;
        addVerticalLine(proposal.pair(p).RawFirstMinimum_A, '--');
        effective = min(proposal.pair(p).FinalPairCutoff_A, proposal.totalFinal);
        addVerticalLine(effective, '-');
        hold off;
        xlabel('r (A)'); ylabel('g(r)'); grid on;
        title(sprintf('%s: effective %.3f A (sigma %.3f A)', ...
            rdf.pairLabels{p}, effective, ...
            rdf.cutoffSigmaPerPair(p)), 'Interpreter', 'none');
    end
    drawnow;
end


function addVerticalLine(x, lineStyle)
    if ~isfinite(x)
        return;
    end
    yl = ylim;
    line([x x], yl, 'LineStyle', lineStyle, 'LineWidth', 1.1);
end


function proposal = reviewCutoffsDialog(proposal)
    nPairs = numel(proposal.pair);
    prompts = cell(nPairs+1, 1);
    defaults = cell(nPairs+1, 1);

    prompts{1} = sprintf(['COMMON first minimum of TOTAL RDF [A]\n', ...
        'auto=%.4f, raw=%.4f, status=%s'], ...
        proposal.totalFinal, proposal.totalRaw, proposal.totalStatus);
    defaults{1} = sprintf('%.6f', proposal.totalFinal);

    for p = 1:nPairs
        x = proposal.pair(p);
        prompts{p+1} = sprintf(['COMMON %s cutoff [A]\n', ...
            'auto=%.4f, raw minimum=%.4f, current effective=%.4f\n', ...
            'status=%s'], x.Pair, x.FinalPairCutoff_A, ...
            x.RawFirstMinimum_A, min(x.FinalPairCutoff_A, proposal.totalFinal), ...
            x.Status);
        defaults{p+1} = sprintf('%.6f', x.FinalPairCutoff_A);
    end

    try
        answers = inputdlg(prompts, 'Review ONE common cutoff set', ...
            repmat([3 80], numel(prompts), 1), defaults);
    catch dialogError
        warning('Cutoff dialog could not open; current values are used: %s', ...
            dialogError.message);
        return;
    end
    if isempty(answers)
        warning('Cutoff review was cancelled; current values are used.');
        return;
    end

    values = str2double(answers);
    if any(~isfinite(values)) || any(values <= 0)
        error('Every reviewed cutoff must be a positive number.');
    end

    if abs(values(1)-proposal.totalFinal) > 1e-12
        proposal.totalSource = 'INTERACTIVE_REVIEW';
        proposal.totalStatus = appendStatus(proposal.totalStatus, 'USER_OVERRIDE');
    end
    proposal.totalFinal = values(1);

    for p = 1:nPairs
        if abs(values(p+1)-proposal.pair(p).FinalPairCutoff_A) > 1e-12
            proposal.pair(p).Source = 'INTERACTIVE_REVIEW';
            proposal.pair(p).Status = appendStatus( ...
                proposal.pair(p).Status, 'USER_OVERRIDE');
        end
        proposal.pair(p).FinalPairCutoff_A = values(p+1);
    end
end


function proposal = finalizeCutoffs(proposal, rdf, opt)
    if ~isfinite(proposal.totalFinal) || proposal.totalFinal <= 0
        error('Final total cutoff is invalid.');
    end
    if proposal.totalFinal > rdf.rMax
        warning('Total cutoff was reduced to RDF RMax %.6f A.', rdf.rMax);
        proposal.totalFinal = rdf.rMax;
        proposal.totalStatus = appendStatus( ...
            proposal.totalStatus, 'REDUCED_TO_RMAX');
    end
    proposal.totalBondCount = sum(rdf.observedTotal(rdf.r <= proposal.totalFinal));
    if proposal.totalBondCount > 0
        proposal.totalPoissonRelErr = 100/sqrt(proposal.totalBondCount);
    else
        proposal.totalPoissonRelErr = NaN;
    end
    proposal.totalPlateauSlope = plateauSlopeAtCutoff(rdf.r, ...
        rdf.observedTotal, proposal.totalFinal, opt);

    for p = 1:numel(proposal.pair)
        value = proposal.pair(p).FinalPairCutoff_A;
        if ~isfinite(value) || value <= 0
            error('Final cutoff for %s is invalid.', proposal.pair(p).Pair);
        end
        if value > rdf.rMax
            value = rdf.rMax;
            proposal.pair(p).Status = appendStatus( ...
                proposal.pair(p).Status, 'REDUCED_TO_RMAX');
        end
        proposal.pair(p).FinalPairCutoff_A = value;
        proposal.pair(p).FinalEffectiveCutoff_A = min(value, proposal.totalFinal);
        bondCount = countObservedPairsBelowCutoff(rdf, p, ...
            proposal.pair(p).FinalEffectiveCutoff_A);
        proposal.pair(p).BondCountAtEffectiveCutoff = bondCount;
        if bondCount > 0
            proposal.pair(p).PoissonRelErr_pct = 100/sqrt(bondCount);
        else
            proposal.pair(p).PoissonRelErr_pct = NaN;
        end
        proposal.pair(p).PlateauSlope_pctPerA = plateauSlopeAtCutoff( ...
            rdf.r, rdf.observed(:, p), ...
            proposal.pair(p).FinalEffectiveCutoff_A, opt);
        if bondCount < opt.RarePairMinBondCount
            proposal.pair(p).Status = appendStatus( ...
                proposal.pair(p).Status, 'RARE_PAIR_REVIEW');
        end
        if isfinite(proposal.pair(p).PlateauSlope_pctPerA) && ...
                proposal.pair(p).PlateauSlope_pctPerA > opt.PlateauSlopeFlagPctPerA
            proposal.pair(p).Status = appendStatus( ...
                proposal.pair(p).Status, 'NO_CLEAR_PLATEAU');
        end
        if value > proposal.totalFinal+1e-12
            proposal.pair(p).Status = appendStatus( ...
                proposal.pair(p).Status, ...
                'EFFECTIVE_LIMITED_BY_TOTAL_RDF');
        end
    end
end


function groups = analyzeCoordinationByComposition(records, species, pairMap, ...
        proposal, opt, groupLabels, groupRecordIndices)
    nGroups = numel(groupLabels);
    groups = repmat(struct('Group', '', 'Coordination', struct()), nGroups, 1);
    for g = 1:nGroups
        subset = records(groupRecordIndices{g});
        groups(g).Group = groupLabels{g};
        groups(g).Coordination = analyzeCoordinationGroup( ...
            subset, species, pairMap, proposal, opt);
    end
end


function coordination = analyzeCoordinationGroup(records, species, pairMap, ...
        proposal, opt)
    nSpecies = numel(species);
    nRecords = numel(records);
    pairCutoffs = [proposal.pair.FinalPairCutoff_A].';
    totalCutoff = proposal.totalFinal;

    one = repmat(struct('displayName', '', 'present', [], ...
        'percent', {{}}, 'maxCN', 0), nRecords, 1);
    presentInGroup = false(nSpecies, 1);
    globalMaxCN = 0;

    for k = 1:nRecords
        record = records(k);
        coords = wrapCoordinates(record.coords, record.box, opt.PBCDimensions);
        typeIndex = symbolsToTypeIndex(record.symbols, species, record.fileName);
        nAtoms = record.N;
        neighborCounts = zeros(nAtoms, 1);

        for i = 1:(nAtoms-1)
            delta = bsxfun(@minus, coords((i+1):end, :), coords(i, :));
            delta = minimumImage(delta, record.box, opt.PBCDimensions);
            distances = sqrt(sum(delta.^2, 2));
            otherTypes = typeIndex((i+1):end);
            pairIndex = pairMap(typeIndex(i), otherTypes);
            pairLimit = pairCutoffs(pairIndex(:));
            isBond = distances < totalCutoff & distances < pairLimit;
            if ~any(isBond)
                continue;
            end
            localJ = find(isBond);
            globalJ = i + localJ;
            neighborCounts(i) = neighborCounts(i) + numel(globalJ);
            neighborCounts(globalJ) = neighborCounts(globalJ) + 1;
        end

        maxCN = max(neighborCounts);
        globalMaxCN = max(globalMaxCN, maxCN);
        percent = cell(nSpecies, 1);
        present = false(nSpecies, 1);
        for s = 1:nSpecies
            idx = find(typeIndex == s);
            if isempty(idx)
                percent{s} = zeros(maxCN+1, 1);
                continue;
            end
            present(s) = true;
            presentInGroup(s) = true;
            counts = accumarray(neighborCounts(idx)+1, 1, [maxCN+1, 1]);
            percent{s} = 100 * counts / numel(idx);
        end
        one(k).displayName = record.displayName;
        one(k).present = present;
        one(k).percent = percent;
        one(k).maxCN = maxCN;
    end

    headers = {'CoordinationNumber'};
    columns = {(0:globalMaxCN).'};
    for k = 1:nRecords
        for s = 1:nSpecies
            if ~presentInGroup(s) || ~one(k).present(s)
                continue;
            end
            % Keep the user's real XYZ filename exactly in the CSV header.
            headers{end+1} = sprintf('%s__%s', ...
                one(k).displayName, species{s}); %#ok<AGROW>
            columns{end+1} = padVector(one(k).percent{s}, ...
                globalMaxCN+1); %#ok<AGROW>
        end
    end

    data = zeros(globalMaxCN+1, numel(columns));
    for c = 1:numel(columns)
        data(:, c) = columns{c};
    end
    coordination = struct('headers', {headers}, 'data', data, ...
        'perStructure', one);
end


function groups = analyzeBADFByComposition(records, species, pairMap, ...
        proposal, opt, groupLabels, groupRecordIndices)
    nGroups = numel(groupLabels);
    groups = repmat(struct('Group', '', 'BADF', struct()), nGroups, 1);
    for g = 1:nGroups
        subset = records(groupRecordIndices{g});
        groups(g).Group = groupLabels{g};
        groups(g).BADF = analyzeBADFGroupWide(subset, species, pairMap, ...
            proposal, opt);
    end
end


function wide = analyzeBADFGroupWide(records, species, pairMap, proposal, opt)
%ANALYZEBADFGROUPWIDE One independent BADF set per XYZ/frame.
%   The composition-level CSV is wide: Angle_deg followed by one prefixed
%   set of Total/centered/(optional raw or triplet) columns per input record.

    nRecords = numel(records);
    if nRecords < 1
        error('No XYZ records were supplied for BADF analysis.');
    end

    perStructure = repmat(struct('displayName', '', 'BADF', struct()), ...
        nRecords, 1);
    headers = {'Angle_deg'};
    columns = cell(0, 1);
    referenceAngle = [];

    for k = 1:nRecords
        oneBADF = calculateBADFForRecords(records(k), species, pairMap, ...
            proposal, opt);
        if k == 1
            referenceAngle = oneBADF.angle_deg;
            columns{1,1} = referenceAngle;
        else
            if numel(oneBADF.angle_deg) ~= numel(referenceAngle) || ...
                    any(abs(oneBADF.angle_deg - referenceAngle) > 1e-12)
                error('BADF angle grids differ between XYZ structures.');
            end
        end

        perStructure(k).displayName = records(k).displayName;
        perStructure(k).BADF = oneBADF;

        for c = 2:numel(oneBADF.headers)
            headers{end+1} = sprintf('%s__%s', ...
                records(k).displayName, oneBADF.headers{c}); %#ok<AGROW>
            columns{end+1,1} = oneBADF.data(:, c); %#ok<AGROW>
        end
    end

    pooledBADF = struct();
    if opt.BADFIncludeCompositionPooled && nRecords > 1
        pooledBADF = calculateBADFForRecords(records, species, pairMap, ...
            proposal, opt);
        if numel(pooledBADF.angle_deg) ~= numel(referenceAngle) || ...
                any(abs(pooledBADF.angle_deg - referenceAngle) > 1e-12)
            error('Pooled BADF angle grid differs from per-structure grids.');
        end
        for c = 2:numel(pooledBADF.headers)
            headers{end+1} = sprintf('POOLED__%s', ...
                pooledBADF.headers{c}); %#ok<AGROW>
            columns{end+1,1} = pooledBADF.data(:, c); %#ok<AGROW>
        end
    end

    nRows = numel(referenceAngle);
    data = zeros(nRows, numel(columns));
    for c = 1:numel(columns)
        if numel(columns{c}) ~= nRows
            error('BADF column length mismatch while building wide CSV.');
        end
        data(:, c) = columns{c}(:);
    end

    wide = struct('headers', {headers}, 'data', data, ...
        'angle_deg', referenceAngle, 'perStructure', perStructure, ...
        'pooled', pooledBADF, 'nStructures', nRecords, ...
        'normalization', opt.BADFNormalization, ...
        'SGPoints', opt.BADFSGPoints, 'SGOrder', opt.BADFSGOrder);
end


function badf = calculateBADFForRecords(records, species, pairMap, proposal, opt)
    nSpecies = numel(species);
    pairCutoffs = [proposal.pair.FinalPairCutoff_A].';
    totalCutoff = proposal.totalFinal;

    [edges, angleAxis] = makeBADFAngleGrid(opt.BADFAngleBinWidth);
    nBins = numel(angleAxis);
    [tripletOuter1, tripletCenter, tripletOuter2, ...
        tripletLabels, tripletMap] = buildAngleTripletList(species);
    nTriplets = numel(tripletLabels);

    % Fundamental accumulator: one column per unordered A-B-C triplet,
    % where B is the central species and A/C are the two neighbor species.
    rawByTriplet = zeros(nBins, nTriplets);
    presentInGroup = false(nSpecies, 1);
    enumeratedAngleCount = 0;

    for k = 1:numel(records)
        record = records(k);
        coords = wrapCoordinates(record.coords, record.box, opt.PBCDimensions);
        typeIndex = symbolsToTypeIndex(record.symbols, species, record.fileName);
        presentInGroup(unique(typeIndex)) = true;
        nAtoms = record.N;

        neighborVectors = cell(nAtoms, 1);
        neighborTypes = cell(nAtoms, 1);
        for atom = 1:nAtoms
            neighborVectors{atom} = zeros(0, 3);
            neighborTypes{atom} = zeros(0, 1);
        end

        % Build a symmetric bonded-neighbor list using exactly the same
        % total-RDF and pair-specific cutoff rule as the CN calculation.
        for i = 1:(nAtoms-1)
            delta = bsxfun(@minus, coords((i+1):end, :), coords(i, :));
            delta = minimumImage(delta, record.box, opt.PBCDimensions);
            distances = sqrt(sum(delta.^2, 2));
            otherTypes = typeIndex((i+1):end);
            pairIndex = pairMap(typeIndex(i), otherTypes);
            pairLimit = pairCutoffs(pairIndex(:));
            isBond = distances < totalCutoff & distances < pairLimit;
            if ~any(isBond)
                continue;
            end

            localJ = find(isBond);
            globalJ = i + localJ;
            bondedDelta = delta(isBond, :);
            bondedTypes = otherTypes(isBond);
            for q = 1:numel(globalJ)
                j = globalJ(q);
                vectorIJ = bondedDelta(q, :);   % i -> j
                neighborVectors{i}(end+1, :) = vectorIJ; %#ok<AGROW>
                neighborTypes{i}(end+1, 1) = bondedTypes(q); %#ok<AGROW>
                neighborVectors{j}(end+1, :) = -vectorIJ; %#ok<AGROW>
                neighborTypes{j}(end+1, 1) = typeIndex(i); %#ok<AGROW>
            end
        end

        % Each unordered pair of bonded neighbors around center B contributes
        % exactly once to A-B-C. A-B-C and C-B-A are the same angle class.
        for centerAtom = 1:nAtoms
            vectors = neighborVectors{centerAtom};
            outerTypes = neighborTypes{centerAtom};
            nNeighbors = size(vectors, 1);
            if nNeighbors < 2
                continue;
            end

            centerType = typeIndex(centerAtom);
            expectedHere = nNeighbors * (nNeighbors - 1) / 2;
            enumeratedAngleCount = enumeratedAngleCount + expectedHere;

            for a = 1:(nNeighbors-1)
                v1 = vectors(a, :);
                norm1 = sqrt(sum(v1.^2));
                v2 = vectors((a+1):end, :);
                norm2 = sqrt(sum(v2.^2, 2));
                denominator = norm1 * norm2;
                denominator(denominator < eps) = eps;
                cosine = (v2 * v1.') ./ denominator;
                cosine = max(-1, min(1, cosine));
                angles = acosd(cosine);

                outerType1 = repmat(outerTypes(a), numel(angles), 1);
                outerType2 = outerTypes((a+1):end);
                centerTypes = repmat(centerType, numel(angles), 1);
                mapLinear = sub2ind([nSpecies, nSpecies, nSpecies], ...
                    outerType1, centerTypes, outerType2);
                tripletIndex = tripletMap(mapLinear);
                if any(tripletIndex == 0)
                    error('Internal BADF triplet mapping failed.');
                end

                binIndex = floor(angles / opt.BADFAngleBinWidth) + 1;
                % histcounts includes exactly 180 degrees in the final bin.
                binIndex(angles >= 180 - 100*eps(180)) = nBins;
                valid = isfinite(angles) & angles >= 0 & angles <= 180 & ...
                    binIndex >= 1 & binIndex <= nBins;
                if any(~valid)
                    error('BADF produced an invalid bond angle outside [0,180] degrees.');
                end

                linearIndex = sub2ind([nBins, nTriplets], ...
                    binIndex(:), tripletIndex(:));
                increment = accumarray(linearIndex, 1, ...
                    [nBins*nTriplets, 1]);
                rawByTriplet = rawByTriplet + ...
                    reshape(increment, [nBins, nTriplets]);
            end
        end
    end

    % Derive requested centered and total curves from the triplet-resolved
    % histograms, rather than accumulating them independently.
    rawByCenter = zeros(nBins, nSpecies);
    for t = 1:nTriplets
        rawByCenter(:, tripletCenter(t)) = ...
            rawByCenter(:, tripletCenter(t)) + rawByTriplet(:, t);
    end
    totalRaw = sum(rawByTriplet, 2);

    validateBADFCounts(totalRaw, rawByCenter, rawByTriplet, ...
        enumeratedAngleCount);

    if strcmp(opt.BADFNormalization, 'percent')
        totalForOutput = vectorToPercent(totalRaw);
        byCenterForOutput = zeros(size(rawByCenter));
        tripletForOutput = zeros(size(rawByTriplet));
        for s = 1:nSpecies
            byCenterForOutput(:, s) = vectorToPercent(rawByCenter(:, s));
        end
        for t = 1:nTriplets
            tripletForOutput(:, t) = vectorToPercent(rawByTriplet(:, t));
        end
    else
        totalForOutput = totalRaw;
        byCenterForOutput = rawByCenter;
        tripletForOutput = rawByTriplet;
    end

    totalSmooth = savitzkyGolayLocal(totalForOutput, ...
        opt.BADFSGPoints, opt.BADFSGOrder);
    smoothByCenter = zeros(size(byCenterForOutput));
    for s = 1:nSpecies
        smoothByCenter(:, s) = savitzkyGolayLocal( ...
            byCenterForOutput(:, s), opt.BADFSGPoints, opt.BADFSGOrder);
    end
    smoothByTriplet = zeros(size(tripletForOutput));
    for t = 1:nTriplets
        smoothByTriplet(:, t) = savitzkyGolayLocal( ...
            tripletForOutput(:, t), opt.BADFSGPoints, opt.BADFSGOrder);
    end

    % SG is linear. In counts mode the centered curves must still sum to Total.
    if strcmp(opt.BADFNormalization, 'counts')
        mismatch = max(abs(totalSmooth - sum(smoothByCenter, 2)));
        scale = max(1, max(abs(totalSmooth)));
        if mismatch > 1e-10 * scale
            error('BADF SG consistency check failed: centered curves do not sum to Total.');
        end
    end

    headers = {'Angle_deg'};
    columns = {angleAxis};
    if opt.BADFIncludeRaw
        headers{end+1} = 'Total_raw'; %#ok<AGROW>
        columns{end+1} = totalForOutput; %#ok<AGROW>
        headers{end+1} = sprintf('Total_SG%d', opt.BADFSGPoints); %#ok<AGROW>
        columns{end+1} = totalSmooth; %#ok<AGROW>
    else
        headers{end+1} = 'Total'; %#ok<AGROW>
        columns{end+1} = totalSmooth; %#ok<AGROW>
    end

    for s = 1:nSpecies
        if ~presentInGroup(s)
            continue;
        end
        centeredName = sprintf('%s-centered', species{s});
        if opt.BADFIncludeRaw
            headers{end+1} = [centeredName, '_raw']; %#ok<AGROW>
            columns{end+1} = byCenterForOutput(:, s); %#ok<AGROW>
            headers{end+1} = sprintf('%s_SG%d', ...
                centeredName, opt.BADFSGPoints); %#ok<AGROW>
            columns{end+1} = smoothByCenter(:, s); %#ok<AGROW>
        else
            headers{end+1} = centeredName; %#ok<AGROW>
            columns{end+1} = smoothByCenter(:, s); %#ok<AGROW>
        end
    end

    % Optional ISAACS-style chemical-triplet curves are appended to the same
    % CSV; no additional files are created. The default remains false.
    if opt.BADFIncludeTriplets
        for t = 1:nTriplets
            if ~presentInGroup(tripletOuter1(t)) || ...
                    ~presentInGroup(tripletCenter(t)) || ...
                    ~presentInGroup(tripletOuter2(t)) || ...
                    sum(rawByTriplet(:, t)) == 0
                continue;
            end
            name = tripletLabels{t};
            if opt.BADFIncludeRaw
                headers{end+1} = [name, '_raw']; %#ok<AGROW>
                columns{end+1} = tripletForOutput(:, t); %#ok<AGROW>
                headers{end+1} = sprintf('%s_SG%d', ...
                    name, opt.BADFSGPoints); %#ok<AGROW>
                columns{end+1} = smoothByTriplet(:, t); %#ok<AGROW>
            else
                headers{end+1} = name; %#ok<AGROW>
                columns{end+1} = smoothByTriplet(:, t); %#ok<AGROW>
            end
        end
    end

    data = zeros(nBins, numel(columns));
    for c = 1:numel(columns)
        data(:, c) = columns{c};
    end
    badf = struct('headers', {headers}, 'data', data, ...
        'angle_deg', angleAxis, 'rawTotal', totalRaw, ...
        'rawByCenter', rawByCenter, 'rawByTriplet', rawByTriplet, ...
        'tripletLabels', {tripletLabels}, ...
        'tripletOuter1', tripletOuter1, ...
        'tripletCenter', tripletCenter, ...
        'tripletOuter2', tripletOuter2, ...
        'angleCount', enumeratedAngleCount, ...
        'normalization', opt.BADFNormalization, ...
        'SGPoints', opt.BADFSGPoints, 'SGOrder', opt.BADFSGOrder);
end


function [outer1, center, outer2, labels, map] = buildAngleTripletList(species)
%BUILDANGLETRIPLETLIST Unique A-B-C classes; B=center and A/C unordered.
    nSpecies = numel(species);
    outer1 = zeros(0, 1);
    center = zeros(0, 1);
    outer2 = zeros(0, 1);
    labels = cell(0, 1);
    map = zeros(nSpecies, nSpecies, nSpecies);

    t = 0;
    for b = 1:nSpecies
        for a = 1:nSpecies
            for c = a:nSpecies
                t = t + 1;
                outer1(t, 1) = a; %#ok<AGROW>
                center(t, 1) = b; %#ok<AGROW>
                outer2(t, 1) = c; %#ok<AGROW>
                labels{t, 1} = sprintf('%s-%s-%s', ...
                    species{a}, species{b}, species{c}); %#ok<AGROW>
                map(a, b, c) = t;
                map(c, b, a) = t;
            end
        end
    end
end


function validateBADFCounts(totalRaw, rawByCenter, rawByTriplet, expectedCount)
%VALIDATEBADFCOUNTS Exact combinatorial and aggregation checks.
    totalHistogramCount = sum(totalRaw);
    centeredHistogramCount = sum(rawByCenter(:));
    tripletHistogramCount = sum(rawByTriplet(:));

    if totalHistogramCount ~= expectedCount
        error(['BADF angle-count check failed: histogram=%g but ', ...
            'sum_j CN_j(CN_j-1)/2=%g.'], totalHistogramCount, expectedCount);
    end
    if centeredHistogramCount ~= expectedCount
        error('BADF centered-curve count check failed.');
    end
    if tripletHistogramCount ~= expectedCount
        error('BADF triplet-curve count check failed.');
    end
    if any(totalRaw ~= sum(rawByCenter, 2)) || ...
            any(totalRaw ~= sum(rawByTriplet, 2))
        error('BADF aggregation check failed: Total is not the exact component sum.');
    end
end


function [edges, centers] = makeBADFAngleGrid(binWidth)
    nBins = round(180/binWidth);
    if abs(nBins*binWidth - 180) > 1e-9
        error(['BADFAngleBinWidth must divide 180 degrees exactly. ', ...
            'Examples: 0.5, 1, 2, 5.']);
    end
    edges = (0:nBins).' * binWidth;
    centers = 0.5 * (edges(1:end-1) + edges(2:end));
end


function out = vectorToPercent(values)
    total = sum(values);
    if total > 0
        out = 100 * values / total;
    else
        out = zeros(size(values));
    end
end


function ySmooth = savitzkyGolayLocal(y, frameLength, polynomialOrder)
%SAVITZKYGOLAYLOCAL Toolbox-free SG smoothing with shifted edge windows.
% For interior points, frameLength=7 and polynomialOrder=2 gives the
% standard central coefficients [-2 3 6 7 6 3 -2]/21.
    y = double(y(:));
    n = numel(y);
    if n < 3 || frameLength <= 1
        ySmooth = y;
        return;
    end

    frameLength = min(frameLength, n);
    if mod(frameLength, 2) == 0
        frameLength = frameLength - 1;
    end
    polynomialOrder = min(polynomialOrder, frameLength-1);
    halfWindow = floor(frameLength/2);
    ySmooth = zeros(n, 1);

    for i = 1:n
        first = max(1, min(i-halfWindow, n-frameLength+1));
        idx = (first:(first+frameLength-1)).';
        x = idx - i;
        design = ones(frameLength, polynomialOrder+1);
        for power = 1:polynomialOrder
            design(:, power+1) = x.^power;
        end
        coefficients = design \ y(idx);
        ySmooth(i) = coefficients(1);  % evaluate fitted polynomial at x=0
    end
end


function writeBADFCSV(path, badf)
    nRows = size(badf.data, 1);
    nCols = size(badf.data, 2);
    output = cell(nRows+1, nCols);
    output(1, :) = badf.headers;
    for c = 1:nCols
        output(2:end, c) = num2cell(badf.data(:, c));
    end
    writecell(output, path);
end


function safe = sanitizeFilePart(text)
    if isstring(text)
        text = char(text);
    end
    safe = regexprep(text, '[^A-Za-z0-9_-]+', '_');
    safe = regexprep(safe, '_+', '_');
    safe = regexprep(safe, '^_|_$', '');
    if isempty(safe)
        safe = 'Composition';
    end
end


function stem = structureFileStem(displayName)
%STRUCTUREFILESTEM Filename stem for one XYZ structure (extension removed).
    stem = regexprep(displayName, '\.xyz', '', 'ignorecase');
    stem = sanitizeFilePart(stem);
end


function key = uniqueFileStem(usedNames, key)
%UNIQUEFILESTEM Register a file stem, suffixing _2, _3, ... on collision.
    candidate = key;
    suffix = 2;
    while isKey(usedNames, candidate)
        candidate = sprintf('%s_%d', key, suffix);
        suffix = suffix + 1;
    end
    usedNames(candidate) = true;
    key = candidate;
end


function paths = writePerStructureCoordinationFiles(outputDir, ...
        coordinationGroups, species, padTo, usedNames)
%WRITEPERSTRUCTURECOORDINATIONFILES One Origin-ready CN CSV per XYZ file.
%   Layout: CoordinationNumber, <El1>, <El2>, ... where each element column
%   is the percentage of that element's atoms with the given CN (columns
%   sum to 100 per element). Every file shares the identical
%   CoordinationNumber axis so grouped bar charts can be batch-plotted.
    paths = cell(0, 1);
    for g = 1:numel(coordinationGroups)
        per = coordinationGroups(g).Coordination.perStructure;
        for k = 1:numel(per)
            key = uniqueFileStem(usedNames, ...
                ['CN_', structureFileStem(per(k).displayName)]);
            path = fullfile(outputDir, [key, '.csv']);
            headers = {'CoordinationNumber'};
            columns = {(0:padTo).'};
            for s = 1:numel(species)
                if numel(per(k).present) >= s && per(k).present(s)
                    headers{end+1} = species{s}; %#ok<AGROW>
                    columns{end+1} = padVector(per(k).percent{s}, ...
                        padTo+1); %#ok<AGROW>
                end
            end
            writeMixedCSV(path, headers, columns);
            paths{end+1, 1} = path; %#ok<AGROW>
        end
    end
end


function paths = writePerStructureBADFFiles(outputDir, badfGroups, usedNames)
%WRITEPERSTRUCTUREBADFFILES One Origin-ready BADF CSV per XYZ file.
%   Layout: Angle_deg, Total, <El>-centered, ... exactly the line-plot
%   worksheet of the reference figure (counts per angle bin by default).
    paths = cell(0, 1);
    for g = 1:numel(badfGroups)
        per = badfGroups(g).BADF.perStructure;
        for k = 1:numel(per)
            key = uniqueFileStem(usedNames, ...
                ['BADF_', structureFileStem(per(k).displayName)]);
            path = fullfile(outputDir, [key, '.csv']);
            writeBADFCSV(path, per(k).BADF);
            paths{end+1, 1} = path; %#ok<AGROW>
        end
    end
end


function padded = padVector(vector, n)
    padded = zeros(n, 1);
    if isempty(vector)
        return;
    end
    m = min(numel(vector), n);
    padded(1:m) = vector(1:m);
end


function writeRDFCSV(path, rdf)
    headers = {'r_A', 'total_raw', 'total_smooth'};
    columns = {rdf.r, rdf.gTotalRaw, rdf.gTotalSmooth};
    for p = 1:numel(rdf.pairLabels)
        headers{end+1} = [rdf.pairLabels{p}, '_raw']; %#ok<AGROW>
        columns{end+1} = rdf.gRaw(:, p); %#ok<AGROW>
        headers{end+1} = [rdf.pairLabels{p}, '_smooth']; %#ok<AGROW>
        columns{end+1} = rdf.gSmooth(:, p); %#ok<AGROW>
    end
    writeMixedCSV(path, headers, columns);
end


function writeCutoffCSV(path, proposal, pbcMask)
    headers = {'Pair', 'FirstPeak_A', 'RawFirstMinimum_A', ...
        'UsedPairCutoff_A', 'EffectiveCutoff_A', 'BondCount', ...
        'PoissonRelErr_pct', 'DepthSignificance_z', ...
        'PlateauSlope_pctPerA', 'DetectSigma_A', 'JackknifeStd_A', ...
        'Source', 'Correction', 'Status', 'PBC_X', 'PBC_Y', 'PBC_Z'};
    nRows = numel(proposal.pair)+1;
    output = cell(nRows+1, numel(headers));
    output(1, :) = headers;

    output{2, 1} = 'TOTAL';
    output{2, 2} = proposal.totalPeak;
    output{2, 3} = proposal.totalRaw;
    output{2, 4} = proposal.totalFinal;
    output{2, 5} = proposal.totalFinal;
    output{2, 6} = proposal.totalBondCount;
    output{2, 7} = proposal.totalPoissonRelErr;
    output{2, 8} = proposal.totalDepthZ;
    output{2, 9} = proposal.totalPlateauSlope;
    output{2, 10} = proposal.totalDetectSigma;
    output{2, 11} = proposal.totalJackknifeStd;
    output{2, 12} = proposal.totalSource;
    output{2, 13} = proposal.totalCorrection;
    output{2, 14} = proposal.totalStatus;
    output{2, 15} = double(pbcMask(1));
    output{2, 16} = double(pbcMask(2));
    output{2, 17} = double(pbcMask(3));

    for p = 1:numel(proposal.pair)
        row = p+2;
        x = proposal.pair(p);
        output{row, 1} = x.Pair;
        output{row, 2} = x.FirstPeak_A;
        output{row, 3} = x.RawFirstMinimum_A;
        output{row, 4} = x.FinalPairCutoff_A;
        output{row, 5} = x.FinalEffectiveCutoff_A;
        output{row, 6} = x.BondCountAtEffectiveCutoff;
        output{row, 7} = x.PoissonRelErr_pct;
        output{row, 8} = x.DepthSignificance_z;
        output{row, 9} = x.PlateauSlope_pctPerA;
        output{row, 10} = x.DetectSigma_A;
        output{row, 11} = x.JackknifeStd_A;
        output{row, 12} = x.Source;
        output{row, 13} = x.Correction;
        output{row, 14} = x.Status;
        output{row, 15} = double(pbcMask(1));
        output{row, 16} = double(pbcMask(2));
        output{row, 17} = double(pbcMask(3));
    end
    writecell(output, path);
end


function writeCoordinationCSV(path, coordination)
    nRows = size(coordination.data, 1);
    nCols = size(coordination.data, 2);
    output = cell(nRows+1, nCols);
    output(1, :) = coordination.headers;
    for c = 1:nCols
        output(2:end, c) = num2cell(coordination.data(:, c));
    end
    writecell(output, path);
end


function writeMixedCSV(path, headers, columns)
    nRows = numel(columns{1});
    nCols = numel(columns);
    output = cell(nRows+1, nCols);
    output(1, :) = headers;
    for c = 1:nCols
        output(2:end, c) = num2cell(columns{c}(:));
    end
    writecell(output, path);
end

% ====================== v3.6 extension ===============================
function v36ValidateOptions(opt)
    a = 180/opt.BADFAngleBinWidth;
    b = opt.PlotAngleBinWidth/opt.BADFAngleBinWidth;
    c = 180/opt.PlotAngleBinWidth;
    if abs(a-round(a)) > 1e-9 || abs(b-round(b)) > 1e-9 || ...
            abs(c-round(c)) > 1e-9 || b < 1
        error(['PlotAngleBinWidth must be an integer multiple of ', ...
            'BADFAngleBinWidth, and both must divide 180 exactly.']);
    end
    if abs(4/opt.QBinWidth-round(4/opt.QBinWidth)) > 1e-9
        error('QBinWidth must divide the full q4 range [-3,1] exactly.');
    end
end

function species = v36OrderSpecies(species)
    species = sort(species(:));
    first = {'Ge'; 'Se'};
    order = {};
    for k = 1:numel(first)
        if any(strcmp(species,first{k})), order{end+1,1} = first{k}; end %#ok<AGROW>
    end
    species = [order; species(~ismember(species,order))];
end

function lattice = v36ParseLattice(comment)
    lattice = [];
    token = regexp(comment,'Lattice\s*=\s*"([^"]+)"','tokens','once');
    if isempty(token), return; end
    nums = sscanf(token{1},'%f');
    if numel(nums) ~= 9 || any(~isfinite(nums))
        error('Malformed extended-XYZ Lattice: expected nine finite numbers.');
    end
    lattice = reshape(nums,3,3).';
end

function records = v36AssignXYZBoxes(records)
    for k = 1:numel(records)
        L = records(k).xyzLattice;
        if isempty(L)
            error('UseXYZLattice=true, but Lattice is missing in %s.',records(k).displayName);
        end
        v36CheckDiagonalLattice(L,records(k).displayName);
        records(k).box = diag(L).';
    end
end

function v36CheckDiagonalLattice(L,name)
    if max(abs(reshape(L-diag(diag(L)),[],1))) > 1e-8 || any(diag(L)<=0)
        error(['%s has a rotated/nonorthogonal or nonpositive Lattice. ', ...
            'v3.6 only supports positive axis-aligned orthorhombic cells; ', ...
            'do not replace a triclinic cell by its three vector lengths.'],name);
    end
end

function v36CheckXYZBoxes(records)
    for k = 1:numel(records)
        L = records(k).xyzLattice;
        if isempty(L), continue; end
        v36CheckDiagonalLattice(L,records(k).displayName);
        if max(abs(diag(L).'-records(k).box)) > 1e-4
            warning('v36:CellMismatch', ...
                ['Manual cell differs from XYZ Lattice in %s. Manual cell is being used. ', ...
                 'For variable-cell results set UseXYZLattice=true.'],records(k).displayName);
        end
    end
end

function v36CheckRecordGeometry(records,opt)
    for k = 1:numel(records)
        r = records(k);
        x = wrapCoordinates(r.coords,r.box,opt.PBCDimensions);
        for i = 1:r.N-1
            d = minimumImage(bsxfun(@minus,x(i+1:end,:),x(i,:)),r.box,opt.PBCDimensions);
            if any(sum(d.^2,2)<1e-16)
                error('Coincident atoms under PBC in %s. Angles would be undefined.',r.displayName);
            end
        end
        % XYZ must be symbol x y z. Extended-XYZ property order is not inferred.
        prop = regexp(r.xyzComment,'Properties=([^\s]+)','tokens','once');
        if ~isempty(prop) && isempty(regexp(prop{1},'^species:S:1:pos:R:3','once'))
            warning('v36:XYZProperties', ...
                'Check column order in %s: reader expects symbol x y z.',r.displayName);
        end
    end
end

function proposal = v36AuditCutoffs(proposal,records)
    halfBox = min(arrayfun(@(r) min(r.box)/2, records));
    for p = 1:numel(proposal.pair)
        x = proposal.pair(p);
        if x.FinalEffectiveCutoff_A > halfBox+1e-10
            error('Cutoff exceeds the half-box limit for unique minimum-image neighbors.');
        end
        if isfinite(x.FirstPeak_A) && x.FinalEffectiveCutoff_A <= x.FirstPeak_A
            proposal.pair(p).Status = appendStatus(x.Status,'CUTOFF_AT_OR_BELOW_FIRST_PEAK');
            warning('v36:CutoffBelowPeak', ...
                '%s cutoff %.4f A is at/below its detected first peak %.4f A. Review it.', ...
                x.Pair,x.FinalEffectiveCutoff_A,x.FirstPeak_A);
        end
    end
end

function ext = v36AnalyzeAll(records,species,pairMap,proposal,opt,groupLabels,groupIdx,cnGroups,badfGroups)
    n = numel(records);
    models = cell(n,1);
    eff = [proposal.pair.FinalEffectiveCutoff_A].';
    [~,centers] = makeBADFAngleGrid(opt.BADFAngleBinWidth);
    [o1,cen,o2,tlabels,tmap] = buildAngleTripletList(species); %#ok<ASGLU>
    for k = 1:n
        if opt.Verbose
            fprintf('Environment analysis %d/%d: %s\n',k,n,records(k).displayName);
        end
        m = v36BuildGraph(records(k),species,pairMap,eff,opt);
        m = v36AddAngles(m,species,tmap,numel(tlabels),opt);
        m.Sharing = v36AllSharing(m,species,opt);
        [m.MetricNames,m.MetricValues] = v36Metrics(m,species,proposal,opt);
        m.Sensitivity = v36Sensitivity(records(k),species,pairMap,eff,opt);
        % Exact regression checks against the original v3.5 CN/BADF engine.
        for g = 1:numel(groupIdx)
            local = find(groupIdx{g}==k,1);
            if isempty(local), continue; end
            old = badfGroups(g).BADF.perStructure(local).BADF;
            assert(isequal(m.RawByTriplet,old.rawByTriplet), ...
                'v36:BADFRegression','New graph disagrees with v3.5 raw triplet BADF.');
            oldCN = cnGroups(g).Coordination.perStructure(local);
            for s = 1:numel(species)
                if m.SpeciesCounts(s)==0, continue; end
                cnt = accumarray(m.CN(m.Types==s)+1,1,[max(m.CN)+1,1]);
                pct = 100*cnt/m.SpeciesCounts(s);
                assert(numel(pct)==numel(oldCN.percent{s}) && ...
                    max(abs(pct-oldCN.percent{s}))<1e-10, ...
                    'v36:CNRegression','New graph disagrees with v3.5 CN.');
            end
        end
        models{k} = m;
    end
    ext = struct();
    ext.Models = vertcat(models{:});
    ext.AngleAxis = centers;
    ext.TripletLabels = tlabels;
    ext.TripletCenter = cen;
    ext.TripletOuter1 = o1;
    ext.TripletOuter2 = o2;
    ext.EffectiveCutoffs_A = eff;
    ext.GroupLabels = groupLabels;
    ext.GroupIndices = groupIdx;
    ext.CurveDefs = v36CurveDefinitions(ext.Models,species);
    for k = 1:n
        ext.Models(k).CurveRaw = v36CurveHistograms(ext.Models(k),ext.CurveDefs,species,opt);
    end
    ext.EnvCatalog = v36EnvironmentCatalog(ext.Models,species,groupIdx,opt);
end

function m = v36BuildGraph(record,species,pairMap,eff,opt)
    n = record.N; ns = numel(species);
    coords = wrapCoordinates(record.coords,record.box,opt.PBCDimensions);
    types = symbolsToTypeIndex(record.symbols,species,record.fileName);
    nn = cell(n,1); vv = cell(n,1); ss = cell(n,1);
    for i = 1:n
        nn{i} = zeros(0,1); vv{i} = zeros(0,3); ss{i} = zeros(0,3);
    end
    bonds = zeros(n*(n-1)/2,10); nb = 0;
    for i = 1:n-1
        d0 = bsxfun(@minus,coords(i+1:end,:),coords(i,:));
        shift = -round(bsxfun(@rdivide,d0,record.box));
        dv = d0 + bsxfun(@times,shift,record.box);
        dist = sqrt(sum(dv.^2,2));
        pi = pairMap(types(i),types(i+1:end)); pi = pi(:);
        sel = find(dist<eff(pi));
        for z = 1:numel(sel)
            a = sel(z); j = i+a;
            if dist(a)<1e-8, error('Coincident bonded atoms: %s.',record.displayName); end
            nn{i}(end+1,1)=j; vv{i}(end+1,:)=dv(a,:); ss{i}(end+1,:)=shift(a,:);
            nn{j}(end+1,1)=i; vv{j}(end+1,:)=-dv(a,:); ss{j}(end+1,:)=-shift(a,:);
            nb=nb+1;
            bonds(nb,:)=[i,j,pi(a),dist(a),dv(a,:),shift(a,:)];
        end
    end
    bonds=bonds(1:nb,:);
    cn=cellfun(@numel,nn);
    partial=zeros(n,ns); q4=nan(n,1); env=cell(n,1);
    for i=1:n
        if ~isempty(nn{i})
            partial(i,:)=accumarray(types(nn{i}),1,[ns,1]).';
        end
        if cn(i)==4
            u=bsxfun(@rdivide,vv{i},sqrt(sum(vv{i}.^2,2)));
            C=u*u.'; vals=C(triu(true(4),1));
            q4(i)=1-3/8*sum((min(1,max(-1,vals))+1/3).^2);
            if q4(i)>1 && q4(i)<1+1e-12, q4(i)=1; end
        end
        parts=cell(1,ns);
        for s=1:ns, parts{s}=sprintf('%s%d',species{s},partial(i,s)); end
        env{i}=sprintf('%s__CN%d__%s',species{types(i)},cn(i),strjoin(parts,'_'));
    end
    assert(sum(cn)==2*nb,'v36:DegreeSum','Sum of CN must equal twice the bond count.');
    assert(all(sum(partial,2)==cn),'v36:PartialCN','Partial CN must sum to total CN.');
    m=struct();
    m.Name=record.displayName; m.FileName=record.fileName; m.FrameIndex=record.frameIndex;
    m.Group=record.groupLabel; m.N=n; m.Box=record.box;
    m.Coordinates=record.coords; m.WrappedCoordinates=coords; m.Types=types;
    m.SpeciesCounts=accumarray(types,1,[ns,1]);
    m.Neighbors=nn; m.NeighborVectors=vv; m.NeighborShifts=ss;
    m.Bonds=bonds; m.CN=cn; m.PartialCN=partial; m.Q4=q4; m.Environment=env;
    m.PairCounts=zeros(numel(eff),1);
    if ~isempty(bonds), m.PairCounts=accumarray(bonds(:,3),1,[numel(eff),1]); end
    % Verify two independent chemical endpoint counts for every heteropair.
    for s=1:ns
        for t=s+1:ns
            lhs=sum(partial(types==s,t)); rhs=sum(partial(types==t,s));
            assert(lhs==rhs,'v36:BondBalance','Chemical endpoint counts are inconsistent.');
        end
    end
end

function m = v36AddAngles(m,species,tmap,nt,opt)
    ns=numel(species); bins=round(180/opt.BADFAngleBinWidth);
    na=sum(m.CN.*(m.CN-1)/2);
    % columns: central_atom, outer_atom_i, outer_atom_k, angle_deg, triplet_id
    ang=zeros(na,5); raw=zeros(bins,nt); at=0;
    for j=1:m.N
        neigh=m.Neighbors{j}; vec=m.NeighborVectors{j}; z=numel(neigh);
        for a=1:z-1
            for b=a+1:z
                c=(vec(b,:)*vec(a,:).')/(sqrt(sum(vec(a,:).^2))*sqrt(sum(vec(b,:).^2)));
                theta=acosd(min(1,max(-1,c)));
                t=tmap(m.Types(neigh(a)),m.Types(j),m.Types(neigh(b)));
                ib=min(bins,floor(theta/opt.BADFAngleBinWidth)+1);
                at=at+1; ang(at,:)=[j,neigh(a),neigh(b),theta,t];
                raw(ib,t)=raw(ib,t)+1;
            end
        end
    end
    assert(at==na,'v36:Angles','Angle count must equal sum CN*(CN-1)/2.');
    centered=zeros(bins,ns);
    for s=1:ns
        rows=m.Types(ang(:,1))==s;
        centered(:,s)=v36Histogram(ang(rows,4),0,180,opt.BADFAngleBinWidth);
    end
    assert(sum(raw(:))==na && sum(centered(:))==na,'v36:HistCount','BADF count mismatch.');
    m.Angles=ang; m.RawByTriplet=raw; m.RawByCenter=centered; m.RawTotal=sum(centered,2);
end

function counts=v36Histogram(x,lo,hi,step)
    bins=round((hi-lo)/step); x=x(:);
    if isempty(x), counts=zeros(bins,1); return; end
    if any(~isfinite(x)) || any(x<lo-1e-10 | x>hi+1e-10)
        error('Histogram values outside the requested support.');
    end
    ii=min(bins,max(1,floor((x-lo)/step)+1));
    counts=accumarray(ii,1,[bins,1]);
end

function sharing=v36AllSharing(m,species,opt)
    pairs={'Ge','Se';'Se','Ge'};
    sharing=struct('Name',{},'Center',{},'Ligand',{},'UnitIDs',{},'Links',{}, ...
        'Topo',{},'QPass',{});
    for a=1:size(pairs,1)
        c=find(strcmp(species,pairs{a,1}),1); l=find(strcmp(species,pairs{a,2}),1);
        if isempty(c)||isempty(l), continue; end
        ids=find(m.Types==c & m.CN==4 & m.PartialCN(:,l)==4);
        % columns: center_i,center_j,j_image_x/y/z,n_shared, shared IDs (4 slots)
        links=zeros(0,10);
        for ii=1:numel(ids)-1
            for jj=ii+1:numel(ids)
                i=ids(ii); j=ids(jj);
                [common,ai,aj]=intersect(m.Neighbors{i},m.Neighbors{j});
                if isempty(common), continue; end
                % A common atom ID is not enough across PBC. All shared
                % ligands of a link must connect the SAME image of center j.
                rel=m.NeighborShifts{i}(ai,:)-m.NeighborShifts{j}(aj,:);
                [images,~,ic]=unique(rel,'rows');
                for u=1:size(images,1)
                    shared=common(ic==u); padded=zeros(1,4);
                    padded(1:numel(shared))=shared;
                    links(end+1,:)=[i,j,images(u,:),numel(shared),padded]; %#ok<AGROW>
                end
            end
        end
        topo=v36SharingStats(ids,links,m.N);
        qids=ids(m.Q4(ids)>=opt.TetrahedralQThreshold);
        use=ismember(links(:,1),qids)&ismember(links(:,2),qids);
        qp=v36SharingStats(qids,links(use,:),m.N);
        z=numel(sharing)+1;
        sharing(z).Name=[pairs{a,1},pairs{a,2},'4'];
        sharing(z).Center=c; sharing(z).Ligand=l; sharing(z).UnitIDs=ids;
        sharing(z).Links=links; sharing(z).Topo=topo; sharing(z).QPass=qp;
    end
end

function stats=v36SharingStats(ids,links,nAtoms)
    cs=false(nAtoms,1); es=cs; other=cs;
    for k=1:size(links,1)
        pair=links(k,1:2);
        if links(k,6)==1, cs(pair)=true;
        elseif links(k,6)==2, es(pair)=true;
        else, other(pair)=true;
        end
    end
    nc=sum(links(:,6)==1); ne=sum(links(:,6)==2); no=sum(links(:,6)>=3);
    % OtherShared has explicit priority. The following five categories sum
    % to the selected unit population, even if CS/ES membership overlaps.
    cat=zeros(nAtoms,1);
    cat(ids)=5; % no shared link within selected subnetwork
    cat(ids(cs(ids)&~es(ids)&~other(ids)))=1;
    cat(ids(es(ids)&~cs(ids)&~other(ids)))=2;
    cat(ids(es(ids)&cs(ids)&~other(ids)))=3;
    cat(ids(other(ids)))=4;
    ncat=zeros(5,1);
    if ~isempty(ids), ncat=accumarray(cat(ids),1,[5,1]); end
    assert(sum(ncat)==numel(ids),'v36:SharingUnits','Sharing unit partition failed.');
    stats=struct('UnitIDs',ids,'NUnits',numel(ids),'NCSLinks',nc,'NESLinks',ne, ...
        'NOtherLinks',no,'CSLinkPct',v36Percent(nc,nc+ne), ...
        'ESLinkPct',v36Percent(ne,nc+ne),'HasCS',cs,'HasES',es,'HasOther',other, ...
        'Categories',cat,'CategoryCounts',ncat, ...
        'CategoryNames',{{'CS_only';'ES_only';'CS_and_ES';'OtherShared';'NoSharedLink'}}, ...
        'UnitAnyCSPct',v36Percent(sum(cs(ids)),numel(ids)), ...
        'UnitAnyESPct',v36Percent(sum(es(ids)),numel(ids)));
end

function value=v36Percent(num,den)
    if den>0, value=100*num/den; else, value=NaN; end
end

function value=v36Mean(x)
    x=x(isfinite(x));
    if isempty(x), value=NaN; else, value=mean(x); end
end

function value=v36SD(x)
    x=x(isfinite(x));
    if numel(x)<2, value=NaN; else, value=std(x,0); end
end

function [names,values]=v36Metrics(m,species,proposal,opt)
    names={'N_atoms','Volume_A3','NumberDensity_per_A3','BondCount_all','CNmean_all'};
    values=[m.N,prod(m.Box),m.N/prod(m.Box),size(m.Bonds,1),mean(m.CN)];
    for p=1:numel(proposal.pair)
        key=strrep(proposal.pair(p).Pair,'-','_');
        names=[names,{['Bond_',key,'_count'],['Bond_',key,'_pctAllBonds']}]; %#ok<AGROW>
        values=[values,m.PairCounts(p),v36Percent(m.PairCounts(p),size(m.Bonds,1))]; %#ok<AGROW>
    end
    for s=1:numel(species)
        el=species{s}; sel=m.Types==s; nn=sum(sel); cn=m.CN(sel);
        labels={['N_',el],[el,'_CNmean']}; vals=[nn,v36Mean(cn)];
        for z=0:6
            labels{end+1}=sprintf('%s_CN%d_pctAtoms',el,z); %#ok<AGROW>
            vals(end+1)=v36Percent(sum(cn==z),nn); %#ok<AGROW>
        end
        labels{end+1}=[el,'_CNge7_pctAtoms']; vals(end+1)=v36Percent(sum(cn>=7),nn);
        for t=1:numel(species)
            labels{end+1}=[el,'_to_',species{t},'_meanCN']; %#ok<AGROW>
            vals(end+1)=v36Mean(m.PartialCN(sel,t)); %#ok<AGROW>
        end
        q=m.Q4(sel); n4=sum(cn==4); nt=sum(q>=opt.TetrahedralQThreshold);
        labels=[labels,{[el,'_sameElementNeighbor_pctAtoms'], ...
            [el,'_q4_mean'],[el,'_TetraLike_pctAllAtoms'], ...
            [el,'_TetraLike_pctCN4'],[el,'_CN4_nonTetra_pctAllAtoms']}];
        vals=[vals,v36Percent(sum(m.PartialCN(sel,s)>0),nn),v36Mean(q), ...
            v36Percent(nt,nn),v36Percent(nt,n4),v36Percent(n4-nt,nn)];
        ang=m.Angles(m.Types(m.Angles(:,1))==s,4);
        a90=v36Percent(sum(ang>=80&ang<100),numel(ang));
        a109=v36Percent(sum(ang>=100&ang<120),numel(ang));
        ratio=NaN; if a109>0, ratio=a90/a109; end
        labels=[labels,{[el,'_A80_100_pctAngles'],[el,'_A100_120_pctAngles'], ...
            [el,'_A90_over_A109'],[el,'_Angle_mean_deg'],[el,'_Angle_populationSD_deg']}];
        popsd=NaN; if ~isempty(ang), popsd=std(ang,1); end
        vals=[vals,a90,a109,ratio,v36Mean(ang),popsd];
        names=[names,labels]; values=[values,vals]; %#ok<AGROW>
    end
    for k=1:numel(m.Sharing)
        sh=m.Sharing(k);
        sets={sh.Topo,sh.QPass}; suffix={'topology','qpass'};
        for z=1:2
            st=sets{z}; key=[sh.Name,'_',suffix{z}];
            labels={ [key,'_unitCount'],[key,'_pctCenterAtoms'],[key,'_CS_linkCount'], ...
                [key,'_ES_linkCount'],[key,'_CS_pctCSplusESlinks'], ...
                [key,'_ES_pctCSplusESlinks'],[key,'_AnyES_pctUnits'], ...
                [key,'_AnyCS_pctUnits'],[key,'_Other_linkCount']};
            vals=[st.NUnits,v36Percent(st.NUnits,m.SpeciesCounts(sh.Center)), ...
                st.NCSLinks,st.NESLinks,st.CSLinkPct,st.ESLinkPct, ...
                st.UnitAnyESPct,st.UnitAnyCSPct,st.NOtherLinks];
            names=[names,labels]; values=[values,vals]; %#ok<AGROW>
        end
    end
end

function sensitivity=v36Sensitivity(record,species,pairMap,eff,opt)
    names={'Scenario','PairPerturbed','Delta_A','BondCount_all','CNmean_all'};
    for s=1:numel(species)
        names=[names,{[species{s},'_CNmean'],[species{s},'_CN2_pctAtoms'], ...
            [species{s},'_CN3_pctAtoms'],[species{s},'_CN4_pctAtoms'], ...
            [species{s},'_TetraLike_pctAllAtoms']}]; %#ok<AGROW>
    end
    [~,~,pairNames]=buildPairList(species);
    for p=1:numel(eff), names{end+1}=['Bond_',strrep(pairNames{p},'-','_'),'_count']; end
    data=cell(0,numel(names));
    if opt.CutoffSensitivityStep<=0
        sensitivity=struct('Headers',{names},'Data',{data}); return;
    end
    % Perturb effective cutoffs, NOT the total-cutoff cap or the RDF detector.
    targets=[0,1:numel(eff)]; row=0;
    for target=targets
        for sign=[-1,1]
            delta=sign*opt.CutoffSensitivityStep; cuts=eff;
            if target==0, cuts=cuts+delta; pair='ALL_EFFECTIVE';
            else, cuts(target)=cuts(target)+delta; pair=pairNames{target}; end
            if any(cuts<=0)||any(cuts>min(record.box)/2), continue; end
            m=v36BuildGraph(record,species,pairMap,cuts,opt);
            vals=[size(m.Bonds,1),mean(m.CN)];
            for s=1:numel(species)
                sel=m.Types==s; n=sum(sel); cn=m.CN(sel);
                vals=[vals,v36Mean(cn),v36Percent(sum(cn==2),n), ...
                    v36Percent(sum(cn==3),n),v36Percent(sum(cn==4),n), ...
                    v36Percent(sum(m.Q4(sel)>=opt.TetrahedralQThreshold),n)]; %#ok<AGROW>
            end
            vals=[vals,m.PairCounts.']; row=row+1;
            data(row,:)=[{sprintf('%s_%+.3fA',pair,delta),pair,delta},num2cell(vals)]; %#ok<AGROW>
        end
    end
    sensitivity=struct('Headers',{names},'Data',{data});
end

function defs=v36CurveDefinitions(models,species)
    defs=struct('Label',{},'Center',{},'Mode',{},'CNValues',{},'Partition',{});
    for s=1:numel(species)
        if strcmp(species{s},'Ge'), top=[3,4];
        elseif strcmp(species{s},'Se'), top=[2,3];
        else
            counts=zeros(1,12);
            for k=1:numel(models)
                cn=models(k).CN(models(k).Types==s);
                for z=0:11, counts(z+1)=counts(z+1)+sum(cn==z); end
            end
            [~,ix]=sort(counts,'descend'); top=sort(ix(1:2)-1);
        end
        for z=1:2
            defs(end+1)=v36Def(sprintf('%s_CN%d',species{s},top(z)),s, ...
                'CN',top(z),['CN_partition_',species{s}]); %#ok<AGROW>
        end
        defs(end+1)=v36Def([species{s},'_CN_other'],s,'CN_OTHER',top, ...
            ['CN_partition_',species{s}]); %#ok<AGROW>
    end
    g=find(strcmp(species,'Ge'),1); se=find(strcmp(species,'Se'),1);
    if ~isempty(g)
        defs(end+1)=v36Def('Ge_CN4_qpass',g,'QPASS',4,'Ge_CN4_geometry');
        defs(end+1)=v36Def('Ge_CN4_qfail',g,'QFAIL',4,'Ge_CN4_geometry');
        if ~isempty(se)
            defs(end+1)=v36Def('Ge_CN4_Se4',g,'GESE4',4,'Ge_CN4_chemistry');
            defs(end+1)=v36Def('Ge_CN4_with_Ge',g,'GE_WITH_GE',4,'Ge_CN4_chemistry');
            defs(end+1)=v36Def('Ge_CN4_other_chemistry',g,'GE_OTHER',4,'Ge_CN4_chemistry');
            defs(end+1)=v36Def('GeSe4_CS_bridge_Ge_Se_Ge',se,'BRIDGE_CS',[],'sharing_bridge');
            defs(end+1)=v36Def('GeSe4_ES_bridge_Ge_Se_Ge',se,'BRIDGE_ES',[],'sharing_bridge');
        end
    end
end

function d=v36Def(label,center,mode,cn,partition)
    d=struct('Label',label,'Center',center,'Mode',mode,'CNValues',cn,'Partition',partition);
end

function [mask,isBridge]=v36CurveMask(m,d,species,opt)
    sel=m.Types==d.Center; mask=false(m.N,1); isBridge=false;
    switch d.Mode
        case 'CN', mask=sel&ismember(m.CN,d.CNValues);
        case 'CN_OTHER', mask=sel&~ismember(m.CN,d.CNValues);
        case 'QPASS', mask=sel&m.CN==4&m.Q4>=opt.TetrahedralQThreshold;
        case 'QFAIL', mask=sel&m.CN==4&m.Q4<opt.TetrahedralQThreshold;
        case {'GESE4','GE_WITH_GE','GE_OTHER'}
            ge=find(strcmp(species,'Ge'),1); se=find(strcmp(species,'Se'),1);
            pure=sel&m.CN==4&m.PartialCN(:,se)==4;
            hom=sel&m.CN==4&m.PartialCN(:,ge)>0;
            if strcmp(d.Mode,'GESE4'), mask=pure;
            elseif strcmp(d.Mode,'GE_WITH_GE'), mask=hom;
            else, mask=sel&m.CN==4&~pure&~hom; end
        case {'BRIDGE_CS','BRIDGE_ES'}, isBridge=true;
        otherwise, error('Unknown environment-curve mode.');
    end
end

function raw=v36CurveHistograms(m,defs,species,opt)
    bins=round(180/opt.BADFAngleBinWidth); raw=zeros(bins,numel(defs));
    for d=1:numel(defs)
        [mask,isBridge]=v36CurveMask(m,defs(d),species,opt);
        if ~isBridge
            raw(:,d)=v36Histogram(m.Angles(mask(m.Angles(:,1)),4),0,180,opt.BADFAngleBinWidth);
        else
            wanted=1; if strcmp(defs(d).Mode,'BRIDGE_ES'), wanted=2; end
            sh=find(strcmp({m.Sharing.Name},'GeSe4'),1); theta=[];
            if ~isempty(sh)
                links=m.Sharing(sh).Links;
                for r=1:size(links,1)
                    if links(r,6)~=wanted, continue; end
                    i=links(r,1); j=links(r,2);
                    for k=links(r,7:6+wanted)
                        a=find(m.Neighbors{k}==i,1); b=find(m.Neighbors{k}==j,1);
                        v=m.NeighborVectors{k}(a,:); w=m.NeighborVectors{k}(b,:);
                        theta(end+1,1)=acosd(min(1,max(-1,dot(v,w)/(norm(v)*norm(w))))); %#ok<AGROW>
                    end
                end
            end
            raw(:,d)=v36Histogram(theta,0,180,opt.BADFAngleBinWidth);
        end
    end
    for s=1:numel(species)
        idx=find(strcmp({defs.Partition},['CN_partition_',species{s}]));
        assert(isequal(sum(raw(:,idx),2),m.RawByCenter(:,s)), ...
            'v36:EnvironmentPartition','CN-conditioned histograms must reconstruct centered BADF.');
    end
end

function catalog=v36EnvironmentCatalog(models,species,groupIdx,opt)
    labels=unique(vertcat(models.Environment)); ne=numel(labels); nm=numel(models);
    center=zeros(ne,1); cn=zeros(ne,1); pc=zeros(ne,numel(species));
    counts=zeros(ne,nm); pct=nan(ne,nm);
    for e=1:ne
        for k=1:nm
            id=find(strcmp(models(k).Environment,labels{e}),1);
            if ~isempty(id)
                center(e)=models(k).Types(id); cn(e)=models(k).CN(id); pc(e,:)=models(k).PartialCN(id,:); break;
            end
        end
        for k=1:nm
            counts(e,k)=sum(strcmp(models(k).Environment,labels{e}));
            pct(e,k)=v36Percent(counts(e,k),models(k).SpeciesCounts(center(e)));
        end
    end
    plotLabels={}; plotCenter=[]; plotPct=zeros(0,nm); members={};
    for s=1:numel(species)
        idx=find(center==s); scores=zeros(numel(idx),1);
        for a=1:numel(idx)
            mu=nan(numel(groupIdx),1);
            for g=1:numel(groupIdx), mu(g)=v36Mean(pct(idx(a),groupIdx{g})); end
            finite=mu(isfinite(mu)); if ~isempty(finite), scores(a)=max(finite); end
        end
        [~,order]=sort(scores,'descend'); idx=idx(order);
        selected=idx(1:min(numel(idx),opt.TopEnvironmentsPerElement));
        remainder=idx(numel(selected)+1:end);
        for a=1:numel(selected)
            e=selected(a); plotLabels{end+1,1}=labels{e}; plotCenter(end+1,1)=s; %#ok<AGROW>
            plotPct(end+1,:)=pct(e,:); members{end+1,1}=e; %#ok<AGROW>
        end
        if ~isempty(remainder)
            plotLabels{end+1,1}=[species{s},'__OTHER_ENVIRONMENTS']; %#ok<AGROW>
            plotCenter(end+1,1)=s; plotPct(end+1,:)=sum(pct(remainder,:),1); %#ok<AGROW>
            members{end+1,1}=remainder; %#ok<AGROW>
        end
    end
    for s=1:numel(species)
        for k=1:nm
            if models(k).SpeciesCounts(s)==0, continue; end
            assert(abs(sum(plotPct(plotCenter==s,k))-100)<1e-8, ...
                'v36:EnvironmentPercent','Environment + Other must sum to 100%% within each element.');
        end
    end
    catalog=struct('Labels',{labels},'Center',center,'CN',cn,'PartialCN',pc, ...
        'Counts',counts,'Pct',pct,'PlotLabels',{plotLabels},'PlotCenter',plotCenter, ...
        'PlotPct',plotPct,'PlotMembers',{members});
end

function v36WriteCSV(path,headers,data)
    if isnumeric(data)||islogical(data), data=num2cell(data); end
    tmp=[path,'.part']; fid=fopen(tmp,'w','n','UTF-8');
    if fid<0
        error('Cannot write %s. Close the file in Excel/Origin and check folder permissions.',path);
    end
    try
        % UTF-8 BOM enables Korean/Unicode XYZ names in Excel and Origin.
        fwrite(fid,uint8([239,187,191]),'uint8');
        v36WriteRows(fid,headers,data);
        fclose(fid); fid=-1;
        [ok,msg]=movefile(tmp,path,'f');
        if ~ok, error('Cannot replace %s: %s. Close open CSV files.',path,msg); end
    catch ex
        if fid>=0, fclose(fid); end
        if exist(tmp,'file'), delete(tmp); end
        rethrow(ex);
    end
end

function v36WriteRows(fid,headers,data)
    if isnumeric(data)||islogical(data), data=num2cell(data); end
    if size(data,2)~=numel(headers), error('CSV header/data column mismatch.'); end
    v36WriteRow(fid,headers);
    for r=1:size(data,1), v36WriteRow(fid,data(r,:)); end
end

function v36WriteRow(fid,row)
    tokens=cell(1,numel(row));
    for c=1:numel(row)
        v=row{c};
        if isnumeric(v)||islogical(v)
            if isempty(v)||(~isfinite(v(1))), text='';
            elseif isscalar(v), text=sprintf('%.15g',double(v));
            else, text=sprintf('%.15g;',v(:)); text=text(1:end-1); end
        elseif isstring(v), text=char(v);
        elseif ischar(v), text=v;
        elseif isempty(v), text='';
        else, error('Unsupported value type in CSV writer.'); end
        if any(text==',')||any(text=='"')||any(text==char(10))||any(text==char(13))
            text=['"',strrep(text,'"','""'),'"'];
        end
        tokens{c}=text;
    end
    fprintf(fid,'%s\n',strjoin(tokens,','));
end

function v36WriteReport(path,ext,records,species,proposal,opt,groupLabels,groupIdx,compact,rdfPath,cutoffPath,originLayout)
    tmp=[path,'.part']; fid=fopen(tmp,'w','n','UTF-8');
    if fid<0, error('Could not write the unified report: %s',path); end
    try
        fprintf(fid,'# GE-SE STRUCTURE ANALYSIS: ALL-IN-ONE REPORT\n');
        fprintf(fid,'Schema: HMJ_GESE_STRUCTURE_V37\nCreated: %s\nMATLAB: %s\n',datestr(now,31),version);
        fprintf(fid,'Completion marker is at END OF REPORT. A missing marker means an incomplete file.\n');
        fprintf(fid,'Source engine: user-supplied RDF_CN_BADF_batch_v35.m, extended as v3.6; v3.7 changes CSV export layout only.\n');
        fprintf(fid,'Code SHA256: %s\n',v36SHA256([mfilename('fullpath'),'.m']));
        fprintf(fid,'Export writer SHA256: %s\n',v36SHA256(which('WRITE_Origin_blocks_v37')));
        fprintf(fid,'Records: %d; input XYZ files: %d; composition groups: %d.\n', ...
            numel(records),numel(unique({records.fileName})),numel(groupLabels));
        fprintf(fid,'Species index order: %s\n\n',strjoin(species,', '));
        fprintf(fid,'## DEFINITIONS AND NON-INFERENCES\n');
        fprintf(fid,['1. Distance-defined, undirected neighbors: r < min(TotalCutoff,PairCutoff). ', ...
            'These contacts are not a direct electronic bond-order measurement.\n', ...
            '2. Full X/Y/Z minimum-image PBC, positive axis-aligned orthorhombic cells; Angstrom.\n', ...
            '3. Atom IDs are 1-based XYZ row numbers. CN and partial CN are exact integer counts.\n', ...
            '4. GeSe4 denotes CN=4 Ge with four Se neighbors; it does NOT imply tetrahedral geometry.\n', ...
            '5. q4 = 1 - (3/8)*sum_{six neighbor pairs}(cos(theta)+1/3)^2, ONLY for CN=4.\n']);
        fprintf(fid,'   Tetrahedral-like criterion: CN=4 AND q4 >= %.8g. q4 below this threshold is NOT an octahedral label.\n',opt.TetrahedralQThreshold);
        fprintf(fid,['6. Angle histogram: each unordered neighbor pair contributes once. ', ...
            'Total angle count = sum_j CN_j*(CN_j-1)/2. No sin(theta) correction.\n', ...
            '7. New quantitative results use exact raw angles/counts, never SG smoothing. ', ...
            'Legacy v3.5 SG outputs, if enabled, are NOT used in this report.\n']);
        fprintf(fid,'   Raw angle bins: %.8g deg. Plot-only rebin width: %.8g deg. Densities have units percent/degree.\n', ...
            opt.BADFAngleBinWidth,opt.PlotAngleBinWidth);
        fprintf(fid,['8. Every model is normalized independently and then equally weighted within composition. ', ...
            'SD is the between-record sample SD (N-1), NOT SEM and NOT an atomic confidence interval.\n', ...
            '   Missing species/empty conditional population: undefined, represented as empty CSV fields. ', ...
            'A single contributing record has an undefined SD, not an artificially zero SD.\n', ...
            '   Independent melt-quench models may be treated as models; correlated trajectory frames ', ...
            'are NOT independent realizations. All frames are retained, as in v3.5.\n', ...
            '9. conditional BADF: each selected environment distribution integrates to 100 when present.\n', ...
            '   contribution BADF: normalized by ALL angles of that central element. It includes zero ', ...
            'contribution for an absent environment when the element has angles.\n', ...
            '   Only the three CN partition curves of one element sum to its centered curve. ', ...
            'Do not add overlapping chemistry and q subclasses together.\n', ...
            '10. CS/ES links connect two pure E(L4) units sharing exactly 1/2 ligand atoms in ', ...
            'a consistent periodic image. Three/four shared ligands are OtherShared, not ES.\n', ...
            '    topology: all chemically selected E(L4) units. qpass: both endpoints must pass q4.\n', ...
            '    Link percentages use CS+ES links as denominator. Unit-any-CS/ES percentages ', ...
            'use selected units and can overlap. Disjoint categories are CS_only, ES_only, ', ...
            'CS_and_ES, OtherShared (priority), NoSharedLink within this selected subnetwork.\n', ...
            '11. Angular weights [80,100) and [100,120) deg are descriptive windows, ', ...
            'NOT tetrahedral/octahedral atom fractions. Window comparisons and q thresholds ', ...
            'are operational choices, not universal standards.\n', ...
            '12. RDF cutoff diagnostics retained from v3.5 are review aids. Poisson-style scores ', ...
            'and the adaptive bandwidth do not establish independent-sample statistical significance.\n', ...
            '13. Cutoff sensitivity is a fixed-coordinate perturbation of EFFECTIVE pair cutoffs. ', ...
            'It is not another relaxed structure or an automatic RDF refit.\n', ...
            '14. No electronic traps, orbital hybridization, physical transition pathway or OTS ', ...
            'causality is established by this geometry-only report.\n\n']);
        fprintf(fid,'## REFERENCE FIGURES (plot/method inspiration, NOT imported data)\n');
        fprintf(fid,['Raty et al., Nature Communications 6, 7467 (2015), Fig. 1: tetrahedral fraction versus homopolar bonds.\n', ...
            'DOI: 10.1038/ncomms8467; https://www.nature.com/articles/ncomms8467\n', ...
            'Our bond fraction uses unique bonds / all unique bonds. Do not assume identical normalization ', ...
            'to every literature axis without checking its methods.\n', ...
            'Caravati et al., Applied Physics Letters 91, 171906 (2007), Fig. 2: centered BADF and CN; ', ...
            'Fig. 3: q distributions, chemistry-resolved CN=4 subset.\n', ...
            'DOI: 10.1063/1.2801626; https://arxiv.org/pdf/0708.1302\n', ...
            'Tavanti et al., ACS Applied Electronic Materials 2, 2961-2969 (2020), ', ...
            'SI Figs. S3-S4: neighbor-chemistry bars; SI Figs. S5-S6: fold-conditioned angle distributions.\n', ...
            'DOI: 10.1021/acsaelm.0c00581; https://arxiv.org/pdf/2102.08683\n', ...
            'The paper-specific fold/geometry classifier and cutoff are NOT copied wholesale. ', ...
            'Our q4 and contact definitions are explicitly given above.\n\n']);
        fprintf(fid,'## OPTIONS\n%s\n',evalc('disp(opt)'));
        meta=cell(numel(records),10);
        for k=1:numel(records)
            r=records(k);
            meta(k,:)={r.displayName,r.fileName,r.frameIndex,r.groupLabel,r.N, ...
                r.box(1),r.box(2),r.box(3),v36SHA256(fullfile(fileparts(fileparts(path)),r.fileName)),r.xyzComment};
        end
        v36ReportBlock(fid,'INPUT MANIFEST', ...
            {'Model','XYZ','Frame','Composition','Nat','a_A','b_A','c_A','XYZ_SHA256','XYZ_comment'},meta);
        fprintf(fid,'## DUPLICATE / TRAJECTORY / CELL AUDIT\n');
        for k=1:numel(records)
            nframe=sum(strcmp({records.fileName},records(k).fileName));
            if nframe>1 && records(k).frameIndex==1
                fprintf(fid,'MULTIFRAME: %s contains %d retained frames; correlation/independence not evaluated.\n', ...
                    records(k).fileName,nframe);
            end
            L=records(k).xyzLattice;
            if ~isempty(L)&&max(abs(diag(L).'-records(k).box))>1e-4
                fprintf(fid,'CELL_MISMATCH: %s, manual cell is used instead of XYZ Lattice.\n',records(k).displayName);
            end
        end
        for g=1:numel(groupIdx)
            ids=groupIdx{g}; sizes=[records(ids).N];
            if numel(unique(sizes))>1
                fprintf(fid,'MIXED_NAT: %s has several atom counts; verify cells/densities and weighting.\n',groupLabels{g});
            end
        end
        for i=1:numel(records)-1
            for j=i+1:numel(records)
                if records(i).N~=records(j).N||~isequal(records(i).symbols,records(j).symbols)|| ...
                        max(abs(records(i).box-records(j).box))>opt.DuplicateTolerance, continue; end
                d=minimumImage(ext.Models(i).WrappedCoordinates-ext.Models(j).WrappedCoordinates, ...
                    records(i).box,opt.PBCDimensions);
                if max(abs(d(:)))<=opt.DuplicateTolerance
                    fprintf(fid,'IDENTICAL_ORDERED_COORDINATES: %s == %s; both retained.\n', ...
                        records(i).displayName,records(j).displayName);
                end
            end
        end
        fprintf(fid,'Duplicate audit does not identify permutations, arbitrary translations or rotations.\n\n');
        fprintf(fid,'%s\n',originLayout.ReportText);
        fprintf(fid,'## EFFECTIVE CUTOFFS / RDF / ORIGIN TABLES\n');
        files=[{cutoffPath;rdfPath};compact(:)];
        for k=1:numel(files)
            [~,name,ex]=fileparts(files{k}); fprintf(fid,'\n### %s%s\n```csv\n',name,ex);
            text=fileread(files{k});
            if ~isempty(text)&&double(text(1))==65279, text=text(2:end); end
            fprintf(fid,'%s\n```\n',text);
        end
        fprintf(fid,'\n## FULL PER-RECORD METRICS (all species and reverse SeGe4 sharing included)\n');
        vals=vertcat(ext.Models.MetricValues);
        data=[{records.displayName}.',{records.groupLabel}.',num2cell(vals)];
        v36ReportBlock(fid,'FULL_METRICS',[{'Model','Composition'},ext.Models(1).MetricNames],data);
        defData=cell(numel(ext.CurveDefs),4);
        for d=1:numel(ext.CurveDefs)
            df=ext.CurveDefs(d); defData(d,:)={df.Label,species{df.Center},df.Mode,df.Partition};
        end
        v36ReportBlock(fid,'ENVIRONMENT_CURVE_DICTIONARY',{'Curve','Center','Mode','Partition'},defData);
        tripData=[num2cell((1:numel(ext.TripletLabels)).'),ext.TripletLabels(:)];
        v36ReportBlock(fid,'TRIPLET_DICTIONARY',{'TripletID','Outer-Center-Outer'},tripData);
        fprintf(fid,'\n## PER-RECORD DETAILS\n');
        for k=1:numel(records)
            m=ext.Models(k); fprintf(fid,'\n# MODEL %d: %s\n',k,m.Name);
            fprintf(fid,'Composition: %s; Nat=%d; cell=[%.15g %.15g %.15g] A.\n',m.Group,m.N,m.Box);
            fprintf(fid,'Checked: CN/partial-CN endpoint sums; angle combinatorics; exact v3.5 CN/raw-BADF agreement.\n');
            v36WriteModelReport(fid,m,ext,species,opt,k);
        end
        fprintf(fid,'\n# END OF REPORT: COMPLETE\n');
        fclose(fid); fid=-1;
        [ok,msg]=movefile(tmp,path,'f'); if ~ok, error('Report replacement failed: %s',msg); end
    catch ex
        if fid>=0, fclose(fid); end
        if exist(tmp,'file'), delete(tmp); end
        rethrow(ex);
    end
end

function v36WriteModelReport(fid,m,ext,species,opt,index)
    % Complete environment table: nothing is discarded by top-K plotting.
    cat=ext.EnvCatalog; rows=find(cat.Counts(:,index)>0); ne=numel(rows);
    headers={'Environment','Center','CN','AtomCount','pctWithinElement','pctAllAtoms','AngleCount','pctElementAngles','Mean_q4','AtomIDs'};
    data=cell(ne,numel(headers));
    for a=1:ne
        e=rows(a); ids=find(strcmp(m.Environment,cat.Labels{e})); s=cat.Center(e);
        na=sum(m.CN(ids).*(m.CN(ids)-1)/2); den=sum(m.RawByCenter(:,s));
        data(a,:)={cat.Labels{e},species{s},cat.CN(e),numel(ids),cat.Pct(e,index), ...
            v36Percent(numel(ids),m.N),na,v36Percent(na,den),v36Mean(m.Q4(ids)),v36IDs(ids)};
    end
    v36ReportBlock(fid,'ALL_CHEMICAL_ENVIRONMENTS',headers,data);
    pcNames=strcat('Nneighbor_',species(:)).';
    atomData=[num2cell((1:m.N).'),species(m.Types),num2cell(m.Coordinates), ...
        num2cell(m.CN),num2cell(m.PartialCN),num2cell(m.Q4),m.Environment];
    v36ReportBlock(fid,'ATOMS_WITH_ORIGINAL_COORDINATES', ...
        [{'AtomID','Element','x_A','y_A','z_A','CN'},pcNames,{'q4_CN4_only','Environment'}],atomData);
    fprintf(fid,'Bond vectors/images below use wrapped coordinates mod(position,cell).\n');
    v36ReportBlock(fid,'UNIQUE_BONDS', ...
        {'Atom_i','Atom_j','PairID','Distance_A','Vector_ij_x_A','Vector_ij_y_A','Vector_ij_z_A', ...
         'j_image_x','j_image_y','j_image_z'},m.Bonds);
    [~,~,pl]=buildPairList(species);
    v36ReportBlock(fid,'PAIR_DICTIONARY',{'PairID','Pair'},[num2cell((1:numel(pl)).'),pl(:)]);
    if opt.ReportRawAngles
        v36ReportBlock(fid,'ALL_RAW_ANGLES', ...
            {'CenterAtom','OuterAtom_i','OuterAtom_k','Angle_deg','TripletID'},m.Angles);
    end
    rawNames=[{'Angle_deg','Total_count'},strcat(species(:).','_centered_count'),ext.TripletLabels(:).'];
    v36ReportBlock(fid,'RAW_BADF_COUNTS',rawNames,[ext.AngleAxis,m.RawTotal,m.RawByCenter,m.RawByTriplet]);
    v36ReportBlock(fid,'RAW_ENVIRONMENT_CURVE_COUNTS', ...
        [{'Angle_deg'},{ext.CurveDefs.Label}],[ext.AngleAxis,m.CurveRaw]);
    stats=cell(numel(ext.CurveDefs),6);
    for d=1:numel(ext.CurveDefs)
        [mask,isBridge]=v36CurveMask(m,ext.CurveDefs(d),species,opt);
        nat=sum(mask); if isBridge, nat=NaN; end
        stats(d,:)={ext.CurveDefs(d).Label,nat,sum(m.CurveRaw(:,d)), ...
            sum(m.RawByCenter(:,ext.CurveDefs(d).Center)), ...
            sum(m.CurveRaw(:,d))>0,m.SpeciesCounts(ext.CurveDefs(d).Center)};
    end
    v36ReportBlock(fid,'ENVIRONMENT_CURVE_DENOMINATORS', ...
        {'Curve','SelectedAtoms','SelectedAngles','AllCenterAngles','ConditionalIsDefined','CenterAtoms'},stats);
    % Exact window sensitivity, not integration of a smoothed/rebinned curve.
    windows=[80,100,100,120;85,95,105,115;82,98,102,118;85,95,104.4712206345,114.4712206345];
    data=cell(numel(species)*size(windows,1),8); r=0;
    for s=1:numel(species)
        angles=m.Angles(m.Types(m.Angles(:,1))==s,4);
        for w=1:size(windows,1)
            lim=windows(w,:); low=sum(angles>=lim(1)&angles<lim(2)); high=sum(angles>=lim(3)&angles<lim(4));
            ratio=NaN; if high>0,ratio=low/high;end
            r=r+1; data(r,:)={species{s},sprintf('[%.6g,%.6g)',lim(1:2)), ...
                sprintf('[%.6g,%.6g)',lim(3:4)),numel(angles),low,high, ...
                v36Percent(low,numel(angles)),ratio};
        end
    end
    v36ReportBlock(fid,'ANGLE_WINDOW_SENSITIVITY', ...
        {'Center','LowWindow_deg','HighWindow_deg','TotalAngles','LowCount','HighCount','Low_pctAngles','Low_over_High'},data);
    th=unique([0.75,0.8,0.85,opt.TetrahedralQThreshold]); data=cell(numel(species)*numel(th),6);r=0;
    for s=1:numel(species)
        n=m.SpeciesCounts(s);q=m.Q4(m.Types==s); n4=sum(isfinite(q));
        for t=th
            r=r+1;nt=sum(q>=t);
            data(r,:)={species{s},t,n4,nt,v36Percent(nt,n),v36Percent(nt,n4)};
        end
    end
    v36ReportBlock(fid,'Q_THRESHOLD_SENSITIVITY', ...
        {'Center','q_min','N_CN4','N_qpass','pctAllCenterAtoms','pctCN4'},data);
    for a=1:numel(m.Sharing)
        sh=m.Sharing(a); fprintf(fid,'\n### SHARING: %s (pure CN4 chemical shells)\n',sh.Name);
        v36ReportBlock(fid,'PERIODICALLY_RESOLVED_LINKS', ...
            {'Center_i','Center_j','j_image_x','j_image_y','j_image_z','Nshared', ...
            'SharedLigand_1','SharedLigand_2','SharedLigand_3','SharedLigand_4'},sh.Links);
        sets={sh.Topo,sh.QPass}; scopes={'topology','qpass_both_endpoints'};
        for b=1:2
            st=sets{b}; fprintf(fid,'Scope: %s; unit IDs: %s\n',scopes{b},v36IDs(st.UnitIDs));
            header={'Nunits','N_CS_links','N_ES_links','N_Other_links','CS_pctCSplusES', ...
                'ES_pctCSplusES','AnyCS_pctUnits','AnyES_pctUnits'};
            row=[st.NUnits,st.NCSLinks,st.NESLinks,st.NOtherLinks,st.CSLinkPct,st.ESLinkPct,st.UnitAnyCSPct,st.UnitAnyESPct];
            v36ReportBlock(fid,'SHARING_SUMMARY',header,row);
            d=cell(5,4);
            for c=1:5
                ids=find(st.Categories==c); d(c,:)={st.CategoryNames{c},numel(ids), ...
                    v36Percent(numel(ids),st.NUnits),v36IDs(ids)};
            end
            v36ReportBlock(fid,'DISJOINT_UNIT_CATEGORIES',{'Category','Count','pctSelectedUnits','AtomIDs'},d);
        end
    end
    v36ReportBlock(fid,'EFFECTIVE_CUTOFF_SENSITIVITY',m.Sensitivity.Headers,m.Sensitivity.Data);
end

function v36ReportBlock(fid,title,headers,data)
    fprintf(fid,'\n### %s\n```csv\n',title);
    v36WriteRows(fid,headers,data);
    fprintf(fid,'```\n');
end

function text=v36IDs(ids)
    if isempty(ids),text='';return;end
    text=sprintf('%d;',ids(:));text=text(1:end-1);
end

function h=v36SHA256(path)
    h='unavailable';
    if ~exist(path,'file'),return;end
    fid=fopen(path,'rb');if fid<0,return;end
    bytes=fread(fid,Inf,'*uint8');fclose(fid);
    try
        md=java.security.MessageDigest.getInstance('SHA-256');
        md.update(bytes); digest=typecast(md.digest(),'uint8');
        h=lower(reshape(dec2hex(digest,2).',1,[]));
    catch
        % SHA256 is supplementary provenance; no JVM is required to analyze.
    end
end
