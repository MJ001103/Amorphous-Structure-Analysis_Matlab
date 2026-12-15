function [paths, layout] = WRITE_Origin_blocks_v37(out, ext, records, species, groups, groupIdx, opt)
%WRITE_ORIGIN_BLOCKS_V37 Export-only layout, shared by batch and TXT re-export.
% ONE header row. Complete MODEL blocks first; composition MEAN/SD last.
% Each block repeats its own X/category column and is separated by a truly
% empty column. Undefined subsets are RETAINED as empty Y columns, not zero.
% HMJ_BADF_CSV_SG7_COUNTS_V1: only 02_BADF_Origin.csv export is changed.
% Geometry, quantitative analysis and the other five plot CSVs are unchanged.
% Set badfCSVMode below to 'percent_density' to restore the original 02 export.
    if ~isfolder(out), mkdir(out); end
    nm=numel(records); ns=numel(species);
    if nm==0 || numel(ext.Models)~=nm, error('Model/record count mismatch.'); end
    if ~isfield(opt,'CompactIncludeIndividuals'), opt.CompactIncludeIndividuals=true; end
    if ~isfield(opt,'OriginBlankColumns'), opt.OriginBlankColumns=1; end
    if opt.OriginBlankColumns<1 || mod(opt.OriginBlankColumns,1)~=0
        error('OriginBlankColumns must be a positive integer.');
    end
    labels=shortModelLabels(records);
    layout=struct(); layout.ModelLabels=labels;
    layout.ModelMap=cell(nm,5);
    for k=1:nm
        layout.ModelMap(k,:)={labels{k},records(k).displayName,records(k).fileName, ...
            records(k).frameIndex,records(k).groupLabel};
    end
    layout.Blocks=cell(0,8); layout.Curves=cell(0,4); layout.Metrics=cell(0,3);
    layout.Populations=cell(0,5); paths=cell(6,1);
    maxCN=max(arrayfun(@(m) max(m.CN),ext.Models)); axis=(0:max(6,maxCN)).';
    a=nan(numel(axis),ns,nm);
    for k=1:nm
        m=ext.Models(k);
        for s=1:ns
            cn=m.CN(m.Types==s);
            if ~isempty(cn), a(:,s,k)=100*accumarray(cn+1,1,[numel(axis),1])/numel(cn); end
        end
    end
    [paths{1},blocks]=curveFile('01_CN_Origin.csv','CN',axis,species,species,'%',a,[], ...
        out,labels,records,groups,groupIdx,opt);
    layout.Blocks=[layout.Blocks;blocks];

    factor=round(opt.PlotAngleBinWidth/opt.BADFAngleBinWidth);
    if factor<1 || abs(factor-opt.PlotAngleBinWidth/opt.BADFAngleBinWidth)>1e-9 || ...
            mod(numel(ext.AngleAxis),factor)~=0
        error('Plot bin width must preserve whole raw angle bins.');
    end
    ax=mean(reshape(ext.AngleAxis,factor,[]),1).';
    keys=[{'Total'};strcat(species(:),'_centered')]; shorts=[{'Total'};strcat(species(:),'-center')];
    if isfield(opt,'BADFIncludeTriplets') && opt.BADFIncludeTriplets
        keys=[keys;ext.TripletLabels(:)]; shorts=[shorts;ext.TripletLabels(:)];
    end
    % EXPORT SETTING: this affects ONLY 02_BADF_Origin.csv.
    % Do NOT change opt.PlotAngleBinWidth: 05 keeps its original 3-degree
    % grid with the supplied runner. No analysis or raw histogram is edited.
    badfCSVMode = 'sg7_counts';   % 'sg7_counts' OR 'percent_density'
    switch badfCSVMode
        case 'sg7_counts'
            badfAxis=ext.AngleAxis(:);  % original raw grid (currently 1 deg)
            badfUnit='count';
            badfShorts=cellfun(@(s) [s,' SG7'],shorts,'UniformOutput',false);
            if numel(badfAxis)<7
                error('SG7 CSV export requires at least seven raw angle bins.');
            end
        case 'percent_density'
            badfAxis=ax;
            badfUnit='%/deg';
            badfShorts=shorts;
        otherwise
            error('Unknown badfCSVMode. Use sg7_counts or percent_density.');
    end
    a=nan(numel(badfAxis),numel(keys),nm);
    for k=1:nm
        m=ext.Models(k);
        for j=1:numel(keys)
            if j==1, raw=m.RawTotal;
            elseif j<=1+ns, raw=m.RawByCenter(:,j-1);
            else, raw=m.RawByTriplet(:,j-1-ns); end
            if strcmp(badfCSVMode,'sg7_counts')
                % Preserve the original empty-population-as-blank policy.
                % For defined curves, smooth COUNTS directly: no percent
                % conversion, no rebinning, no clipping or rescaling.
                if sum(raw)>0
                    a(:,j,k)=badfSGCountsLocal(raw,7,2);
                end
            else
                a(:,j,k)=density(raw,factor,opt.PlotAngleBinWidth,sum(raw));
            end
        end
    end
    [paths{2},blocks]=curveFile('02_BADF_Origin.csv','Angle_deg',badfAxis,badfShorts,keys,badfUnit,a,[], ...
        out,labels,records,groups,groupIdx,opt);
    layout.Blocks=[layout.Blocks;blocks];
    layout.Curves=addCurveMap(layout.Curves,'02_BADF_Origin.csv',badfShorts,keys,badfUnit);

    a=reshape(ext.EnvCatalog.PlotPct,numel(ext.EnvCatalog.PlotLabels),1,nm);
    [paths{3},blocks]=curveFile('03_Environment_Origin.csv','Environment', ...
        ext.EnvCatalog.PlotLabels,{'Fraction'},{'pctWithinElement'},'%',a,[], ...
        out,labels,records,groups,groupIdx,opt);
    layout.Blocks=[layout.Blocks;blocks];

    allNames=ext.Models(1).MetricNames; ix=trendSelection(allNames);
    values=vertcat(ext.Models.MetricValues); values=values(:,ix);
    metNames=allNames(ix); mshort=cell(numel(ix),1); munits=mshort;
    for j=1:numel(ix), [mshort{j},munits{j}]=metricLabel(metNames{j}); end
    if numel(unique(mshort))~=numel(mshort), error('Ambiguous shortened metric names.'); end
    layout.Metrics=[mshort,metNames(:),munits];
    [paths{4},blocks]=metricFile('04_Structure_Trends_Origin.csv',mshort,munits,values, ...
        out,labels,records,groups,groupIdx,opt);
    layout.Blocks=[layout.Blocks;blocks];

    nd=numel(ext.CurveDefs); a=nan(numel(ax),2*nd,nm); shorts=cell(2*nd,1);keys=shorts;
    for d=1:nd
        df=ext.CurveDefs(d); short=curveLabel(df.Label);
        shorts{2*d-1}=[short,' cond']; shorts{2*d}=[short,' ctr'];
        keys{2*d-1}=[df.Label,'__conditional'];keys{2*d}=[df.Label,'__contribution'];
        for k=1:nm
            m=ext.Models(k);raw=m.CurveRaw(:,d); den=sum(m.RawByCenter(:,df.Center));
            a(:,2*d-1,k)=density(raw,factor,opt.PlotAngleBinWidth,sum(raw));
            a(:,2*d,k)=density(raw,factor,opt.PlotAngleBinWidth,den);
        end
    end
    [paths{5},blocks]=curveFile('05_BADF_Environment_Origin.csv','Angle_deg',ax, ...
        shorts,keys,'%/deg',a,[],out,labels,records,groups,groupIdx,opt);
    layout.Blocks=[layout.Blocks;blocks];
    layout.Curves=addCurveMap(layout.Curves,'05_BADF_Environment_Origin.csv',shorts,keys,'%/deg');

    nq=round(4/opt.QBinWidth);
    if abs(nq*opt.QBinWidth-4)>1e-9, error('QBinWidth must divide [-3,1].'); end
    qa=-3+((0:nq-1).'+0.5)*opt.QBinWidth;
    [qkeys,qcenters,qmodes]=qDefinitions(species); qshort=cellfun(@curveLabel,qkeys,'UniformOutput',false);
    a=nan(nq,numel(qkeys),nm); counts=zeros(numel(qkeys),nm);
    ge=find(strcmp(species,'Ge'),1); se=find(strcmp(species,'Se'),1);
    for d=1:numel(qkeys)
        for k=1:nm
            m=ext.Models(k); sel=m.Types==qcenters(d)&m.CN==4;
            if strcmp(qmodes{d},'SE4'), sel=sel&m.PartialCN(:,se)==4;
            elseif strcmp(qmodes{d},'WITH_GE'),sel=sel&m.PartialCN(:,ge)>0; end
            v=m.Q4(sel);counts(d,k)=numel(v);
            if any(~isfinite(v)),error('Nonfinite q in CN4 subset: %s.',records(k).displayName);end
            if any(v < -3-1e-10 | v > 1+1e-10),error('q outside its support.');end
            idx=floor((v+3)/opt.QBinWidth)+1;idx=max(1,min(nq,idx));
            raw=accumarray(idx(:),ones(numel(idx),1),[nq,1]);
            a(:,d,k)=density(raw,1,opt.QBinWidth,sum(raw));
            layout.Populations(end+1,:)={labels{k},qshort{d},qkeys{d},counts(d,k),counts(d,k)>0}; %#ok<AGROW>
        end
    end
    [paths{6},blocks]=curveFile('06_Tetrahedral_q_Origin.csv','q4',qa, ...
        qshort,qkeys,'%/q',a,counts,out,labels,records,groups,groupIdx,opt);
    layout.Blocks=[layout.Blocks;blocks];
    layout.Curves=addCurveMap(layout.Curves,'06_Tetrahedral_q_Origin.csv',qshort,qkeys,'%/q');
    layout.ReportText=layoutText(layout,opt);
    if strcmp(badfCSVMode,'sg7_counts')
        % CSV metadata only; numerical report results still use raw counts.
        % This note overrides the stock report's generic density description
        % for 02 ONLY. All other CSV definitions remain unchanged.
        note=sprintf(['\n## 02_BADF_Origin.csv EXPORT OVERRIDE\n', ...
            '02 uses SG7-smoothed counts, not percent/degree.\n', ...
            'Grid: original raw angle bins, width %.15g deg; no plot rebinning.\n', ...
            'Smoothing: 7-point order-2 local polynomial, shifted edge windows.\n', ...
            'No raw Y columns; no clipping or normalization of smoothed values.\n', ...
            'MEAN/SD: arithmetic mean and sample SD of model-wise SG counts.\n', ...
            'Missing/empty populations remain blank, as in the original exporter.\n', ...
            'Other plot CSVs and all raw/quantitative report results are unchanged.\n'], ...
            opt.BADFAngleBinWidth);
        layout.ReportText=[note,layout.ReportText];
    end
end

function labels=shortModelLabels(records)
    n=numel(records);labels=cell(n,1);used={};
    for k=1:n
        [~,base,~]=fileparts(records(k).fileName);
        base=regexprep(base,'(?i)_relax_final$','');
        if isempty(base),base=sprintf('record_%d',k);end
        if sum(strcmp({records.fileName},records(k).fileName))>1 || records(k).frameIndex>1
            base=sprintf('%s_f%d',base,records(k).frameIndex);
        end
        candidate=base;extra=1;
        while any(strcmp(used,candidate))
            candidate=sprintf('%s_r%d',base,extra);extra=extra+1;
        end
        labels{k}=candidate;used{end+1}=candidate; %#ok<AGROW>
    end
end

function [path,blocks]=curveFile(file,xkey,x,shorts,keys,unit,a,counts,out,labels,records,groups,groupIdx,opt)
    nr=numel(x);ncur=numel(shorts);h={};dat=cell(nr,0);blocks=cell(0,8);
    if iscell(x),xc=x(:);else,xc=num2cell(x(:));end
    if numel(unique(shorts))~=ncur,error('Curve labels are not unique in %s.',file);end
    if opt.CompactIncludeIndividuals
        for k=1:numel(records)
            if ~isempty(h),[h,dat]=gap(h,dat,nr,opt.OriginBlankColumns);end
            first=numel(h)+1;prefix=labels{k};h{end+1}=[prefix,' | ',xkey];dat=[dat,xc]; %#ok<AGROW>
            for j=1:ncur
                key=shorts{j};
                if ~isempty(counts),key=sprintf('%s(n=%d)',key,counts(j,k));end
                h{end+1}=sprintf('%s | %s [%s]',prefix,key,unit); %#ok<AGROW>
                dat=[dat,num2cell(a(:,j,k))]; %#ok<AGROW>
            end
            blocks(end+1,:)={file,'MODEL',prefix,records(k).displayName,first,numel(h),first,ncur}; %#ok<AGROW>
        end
    end
    for g=1:numel(groups)
        ids=groupIdx{g};prefix=sprintf('AVG_%s_n%d',groups{g},numel(ids));
        if ~isempty(h),[h,dat]=gap(h,dat,nr,opt.OriginBlankColumns);end
        first=numel(h)+1;h{end+1}=[prefix,' | ',xkey];dat=[dat,xc]; %#ok<AGROW>
        for j=1:ncur
            [mu,sd,nv]=rowStats(reshape(a(:,j,ids),nr,numel(ids)));
            suffix='';
            if ~isempty(counts),suffix=sprintf('(valid=%d/%d)',nv(1),numel(ids));end
            h{end+1}=sprintf('%s | %s mean%s [%s]',prefix,shorts{j},suffix,unit); %#ok<AGROW>
            h{end+1}=sprintf('%s | %s SD%s [%s]',prefix,shorts{j},suffix,unit); %#ok<AGROW>
            dat=[dat,num2cell(mu),num2cell(sd)]; %#ok<AGROW>
        end
        blocks(end+1,:)={file,'MEAN_SD',prefix,groups{g},first,numel(h),first,2*ncur}; %#ok<AGROW>
    end
    path=fullfile(out,file);writeCSV(path,h,dat);
    %#ok<INUSD> keys are kept by the calling code in the unified dictionary.
end

function [path,blocks]=metricFile(file,metric,units,values,out,labels,records,groups,groupIdx,opt)
% Scalar metrics are TRANSPOSED into rows, one complete column block/model.
% Units stay next to their row; unlike curve tables they are not homogeneous.
    nr=numel(metric);h={};dat=cell(nr,0);blocks=cell(0,8);
    if opt.CompactIncludeIndividuals
        for k=1:numel(records)
            if ~isempty(h),[h,dat]=gap(h,dat,nr,opt.OriginBlankColumns);end
            first=numel(h)+1;prefix=labels{k};
            h=[h,{[prefix,' | Metric'],[prefix,' | Unit'],[prefix,' | Value']}]; %#ok<AGROW>
            dat=[dat,metric(:),units(:),num2cell(values(k,:).')]; %#ok<AGROW>
            blocks(end+1,:)={file,'MODEL',prefix,records(k).displayName,first,numel(h),first,1}; %#ok<AGROW>
        end
    end
    for g=1:numel(groups)
        ids=groupIdx{g};prefix=sprintf('AVG_%s_n%d',groups{g},numel(ids));
        if ~isempty(h),[h,dat]=gap(h,dat,nr,opt.OriginBlankColumns);end
        first=numel(h)+1;
        [mu,sd,nv]=rowStats(values(ids,:).');
        h=[h,{[prefix,' | Metric'],[prefix,' | Unit'],[prefix,' | Mean'], ...
            [prefix,' | SD'],[prefix,' | Nvalid']}]; %#ok<AGROW>
        dat=[dat,metric(:),units(:),num2cell(mu),num2cell(sd),num2cell(nv)]; %#ok<AGROW>
        blocks(end+1,:)={file,'MEAN_SD',prefix,groups{g},first,numel(h),first,3}; %#ok<AGROW>
    end
    path=fullfile(out,file);writeCSV(path,h,dat);
end

function [h,dat]=gap(h,dat,nr,n)
    h=[h,repmat({''},1,n)];dat=[dat,cell(nr,n)];
end

function v=density(raw,factor,width,den)
    raw=double(raw(:));
    if mod(numel(raw),factor)~=0,error('Histogram cannot be exactly rebinned.');end
    b=sum(reshape(raw,factor,[]),1).';
    if den>0,v=100*b/(den*width);else,v=nan(size(b));end
end

function [mu,sd,nv]=rowStats(a)
    nr=size(a,1);mu=nan(nr,1);sd=mu;nv=zeros(nr,1);
    for r=1:nr
        v=a(r,isfinite(a(r,:)));nv(r)=numel(v);
        if ~isempty(v),mu(r)=mean(v);end
        if numel(v)>1,sd(r)=std(v,0);end
    end
end

function ix=trendSelection(names)
% Identical set of metrics to the v3.6 plot CSV; only its orientation changes.
    ix=[];
    for k=1:numel(names)
        n=names{k};keep=strcmp(n,'CNmean_all')|| ...
            ~isempty(regexp(n,'_CNmean$|_meanCN$|_pctAllBonds$|_sameElementNeighbor_pctAtoms$','once'));
        keep=keep||~isempty(regexp(n,'^Ge_(q4_mean|TetraLike_pctAllAtoms|TetraLike_pctCN4|A80_100_pctAngles|A100_120_pctAngles|A90_over_A109)$','once'));
        keep=keep||~isempty(regexp(n,'^(GeSe4|SeGe4)_(topology|qpass)_(unitCount|pctCenterAtoms|CS_pctCSplusESlinks|ES_pctCSplusESlinks|AnyES_pctUnits|AnyCS_pctUnits)$','once'));
        if keep,ix(end+1)=k;end %#ok<AGROW>
    end
end

function [short,unit]=metricLabel(key)
    short=key;unit='1';
    if strcmp(key,'CNmean_all'),short='All.CNmean';unit='neighbors/atom';return;end
    m=regexp(key,'^Bond_(.+)_pctAllBonds$','tokens','once');
    if ~isempty(m),short=[strrep(m{1},'_','-'),'/all-bonds'];unit='%';return;end
    m=regexp(key,'^([A-Za-z]+)_CNmean$','tokens','once');
    if ~isempty(m),short=[m{1},'.CNmean'];unit='neighbors/atom';return;end
    m=regexp(key,'^([A-Za-z]+)_to_([A-Za-z]+)_meanCN$','tokens','once');
    if ~isempty(m),short=[m{1},'.to_',m{2},'.CN'];unit='neighbors/center';return;end
    m=regexp(key,'^([A-Za-z]+)_sameElementNeighbor_pctAtoms$','tokens','once');
    if ~isempty(m),short=[m{1},'.same-neighbor/atoms'];unit='%';return;end
    old={'Ge_q4_mean','Ge_TetraLike_pctAllAtoms','Ge_TetraLike_pctCN4', ...
        'Ge_A80_100_pctAngles','Ge_A100_120_pctAngles','Ge_A90_over_A109'};
    new={'Ge.q4mean','Ge.tetra/all-Ge','Ge.tetra/Ge4', ...
        'Ge.angle80-100','Ge.angle100-120','Ge.A90/A109'};
    pos=find(strcmp(old,key),1);
    if ~isempty(pos),short=new{pos};if pos>=2&&pos<=5,unit='%';end;return;end
    m=regexp(key,'^(GeSe4|SeGe4)_(topology|qpass)_(.+)$','tokens','once');
    if ~isempty(m)
        mode='topo';if strcmp(m{2},'qpass'),mode='qPass';end
        olds={'unitCount','pctCenterAtoms','CS_pctCSplusESlinks','ES_pctCSplusESlinks','AnyES_pctUnits','AnyCS_pctUnits'};
        news={'Nunit','unit/centers','CS/links','ES/links','anyES/units','anyCS/units'};
        j=find(strcmp(olds,m{3}),1);
        if ~isempty(j),short=[m{1},'.',mode,'.',news{j}];if j==1,unit='count';else,unit='%';end;end
    end
end

function short=curveLabel(key)
    old={'Ge_CN3','Ge_CN4','Ge_CN_other','Se_CN2','Se_CN3','Se_CN_other', ...
        'Ge_CN4_qpass','Ge_CN4_qfail','Ge_CN4_Se4','Ge_CN4_with_Ge', ...
        'Ge_CN4_other_chemistry','GeSe4_CS_bridge_Ge_Se_Ge','GeSe4_ES_bridge_Ge_Se_Ge', ...
        'Ge_CN4_all','Se_CN4_all'};
    new={'Ge3','Ge4','GeOtherCN','Se2','Se3','SeOtherCN', ...
        'Ge4_qPass','Ge4_qFail','GeSe4','Ge4_GeNbr','Ge4_OtherChem', ...
        'CS_Ge-Se-Ge','ES_Ge-Se-Ge','Ge4_all','Se4_all'};
    i=find(strcmp(old,key),1);
    if isempty(i),short=key;else,short=new{i};end
end

function [keys,centers,modes]=qDefinitions(species)
    keys=strcat(species(:),'_CN4_all');centers=(1:numel(species)).';modes=repmat({'ALL'},numel(species),1);
    g=find(strcmp(species,'Ge'),1);s=find(strcmp(species,'Se'),1);
    if ~isempty(g)&&~isempty(s)
        keys=[keys;{'Ge_CN4_Se4';'Ge_CN4_with_Ge'}];centers=[centers;g;g];modes=[modes;{'SE4';'WITH_GE'}];
    end
end

function out=addCurveMap(out,file,shorts,keys,unit)
    for j=1:numel(keys),out(end+1,:)={file,shorts{j},keys{j},unit};end %#ok<AGROW>
end

function txt=layoutText(l,opt)
    txt=sprintf(['\n## ORIGIN V3.7 LAYOUT AND EXPORT AUDIT\n', ...
        'One header row; numeric/category data start on physical line 2.\n', ...
        'Every model is one contiguous block with its own X/category column.\n', ...
        '%d truly empty column(s) separate blocks; MODEL blocks first, MEAN_SD last.\n', ...
        'All six plot CSVs include individual records when CompactIncludeIndividuals=true.\n', ...
        '05 and 06 individual exports are NEW; v3.6 exported composition statistics only.\n', ...
        '04 is transposed: metrics are rows, each model has Metric/Unit/Value columns.\n', ...
        'Common RDF and cutoff files remain pooled diagnostics, NOT individual-model curves.\n', ...
        'n in q headers is selected CN4 atom count; valid=a/b is the number of contributing models.\n', ...
        'Undefined conditional or q subset remains an empty named column, not zero and not omitted.\n', ...
        'cond: subset-normalized BADF; ctr: contribution to all angles of the center element.\n', ...
        'qPass requires CN4 and q >= %.15g; qFail is NOT an octahedral classification.\n', ...
        'Short labels only omit the exact trailing _relax_final and .xyz; full names are mapped below.\n'], ...
        opt.OriginBlankColumns,opt.TetrahedralQThreshold);
    txt=[txt,textTable('MODEL_LABEL_MAP',{'ShortLabel','FullModel','XYZ','Frame','Composition'},l.ModelMap)];
    txt=[txt,textTable('ORIGIN_BLOCK_COLUMN_MAP', ...
        {'CSV','Scope','Label','FullModelOrComposition','FirstColumn_1based','LastColumn_1based','XColumn_1based','YStatColumns'},l.Blocks)];
    txt=[txt,textTable('ORIGIN_CURVE_LABEL_MAP',{'CSV','ShortCurve','OriginalDefinition','Unit'},l.Curves)];
    txt=[txt,textTable('ORIGIN_METRIC_LABEL_MAP',{'ShortMetric','OriginalMetric','Unit'},l.Metrics)];
    txt=[txt,textTable('Q_MODEL_POPULATIONS',{'Model','ShortCurve','OriginalDefinition','NselectedAtoms','Defined'},l.Populations)];
end

function txt=textTable(title,h,d)
    rows=cell(size(d,1)+4,1);rows{1}=['### ',title];rows{2}='```csv';rows{3}=csvRow(h);
    for j=1:size(d,1),rows{j+3}=csvRow(d(j,:));end
    rows{end}='```';txt=[sprintf('\n'),strjoin(rows,sprintf('\n')),sprintf('\n')];
end

function writeCSV(path,headers,data)
    if size(data,2)~=numel(headers),error('CSV shape mismatch: %s.',path);end
    tmp=[path,'.part'];fid=fopen(tmp,'w','n','UTF-8');
    if fid<0,error('Cannot write %s. Check permissions and close it in Excel/Origin.',path);end
    try
        fwrite(fid,uint8([239,187,191]),'uint8');fprintf(fid,'%s\n',csvRow(headers));
        for r=1:size(data,1),fprintf(fid,'%s\n',csvRow(data(r,:)));end
        fclose(fid);fid=-1;[ok,msg]=movefile(tmp,path,'f');
        if ~ok,error('Cannot replace %s: %s. Close open files.',path,msg);end
    catch ex
        if fid>=0,fclose(fid);end
        if exist(tmp,'file'),delete(tmp);end
        rethrow(ex);
    end
end

function line=csvRow(row)
    toks=cell(1,numel(row));
    for c=1:numel(row)
        v=row{c};
        if isempty(v),s='';
        elseif isnumeric(v)||islogical(v)
            if ~isscalar(v),error('Expected scalar CSV cell.');end
            if isfinite(v),s=sprintf('%.15g',double(v));else,s='';end
        elseif isstring(v),s=char(v);
        elseif ischar(v),s=v;
        else,error('Unsupported CSV value.');end
        if any(s==',')||any(s=='"')||any(s==char(10))||any(s==char(13)),s=['"',strrep(s,'"','""'),'"'];end
        toks{c}=s;
    end
    line=strjoin(toks,',');
end

function ySmooth = badfSGCountsLocal(y, frameLength, polynomialOrder)
%BADFSGCOUNTSLOCAL Same shifted-window least squares as the v3.7 legacy SG.
% Interior SG7/order-2 coefficients: [-2 3 6 7 6 3 -2]/21.
% Called only for 02_BADF_Origin.csv; never changes stored raw counts.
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
        ySmooth(i) = coefficients(1);
    end
end
