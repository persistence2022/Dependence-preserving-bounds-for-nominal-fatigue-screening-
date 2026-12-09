function result = run_margin_pilot(projectRoot)
outdir = fileparts(mfilename('fullpath'));
if nargin < 1, projectRoot = fileparts(fileparts(outdir)); end
dataRoot = fullfile(projectRoot,'Submission Materials','Code and Data');
started = char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd HH:mm:ss'));
clockStart = tic;
source = readtable(fullfile(dataRoot,'expected_target','global_coverage', ...
    'all_four_step_decomposition.csv'),TextType='string');
source = source(source.Spectrum=="original",:);
cases = unique(source.CaseID); channels = {'My','Mz'};
spec = struct;
for c = 1:2
    raw = readmatrix(fullfile(dataRoot,'Raw_Data','original_matlab','data', ...
        'Markov_matrices.xlsx'),'Sheet',channels{c},'Range','A2:DY130');
    counts = raw(2:end,2:end); [ii,jj] = find(counts>0);
    ss.means = raw(ii+1,1)*1e6;
    ss.ranges = raw(1,jj+1)'*1e6;
    ss.counts = counts(counts>0);
    spec.(channels{c}) = ss;
end
files = dir(fullfile(dataRoot,'assembled_model','beam_model','reference', ...
    'formal_continuous','04_results','formal','**','member_summary.csv'));
curveCase = strings(0,1); curveEps = []; curveU = []; curveMember = [];
summaries = struct([]); reproductionError = 0;
for k = 1:numel(cases)
    g = source(source.CaseID==cases(k),:);
    matched = false;
    for f = 1:numel(files)
        parent = fileparts(files(f).folder); [~,caseName] = fileparts(parent);
        if string(caseName)==cases(k)
            members = readtable(fullfile(files(f).folder,files(f).name));
            matched = true; break
        end
    end
    assert(matched,'DirectionPilot:MemberTable','No member table');
    [found,loc] = ismember(g.ElementID,members.ElementID); assert(all(found));
    beta = 1.265*max(1,(members.T_mm(loc)/25).^0.25);
    a1 = 10.^(11.261+0.594*(g.MemberClass==1));
    a2 = 10.^(14.101+0.990*(g.MemberClass==1));
    env = [g.EnvelopeTransferMy,g.EnvelopeTransferMz];
    [u0,member0,all0] = evaluate(0,env,spec,beta,a1,a2,g.ElementID);
    err = max(abs(all0-g.JPlusMinus)./max(abs(g.JPlusMinus),realmin));
    assert(err<=2e-12); reproductionError = max(reproductionError,err);
    grid = (0:0.005:0.2)'; values = zeros(size(grid));
    for e = 1:numel(grid)
        [values(e),member] = evaluate(grid(e),env,spec,beta,a1,a2,g.ElementID);
        curveCase(end+1,1) = cases(k);
        curveEps(end+1,1) = grid(e);
        curveU(end+1,1) = values(e);
        curveMember(end+1,1) = member;
    end
    assert(all(diff(values)>=-1e-12));
    domain = inf;
    for c = 1:2
        ss = spec.(channels{c});
        domain = min(domain,min(345./(env(:,c)*abs(ss.means')+1e-300),[],'all')-1);
    end
    lo = 0; hi = min(0.5,0.99*domain);
    if u0>=0.8
        critical = 0; status = 'already_above_at_zero';
    elseif evaluate(hi,env,spec,beta,a1,a2,g.ElementID)<0.8
        critical = NaN; status = 'no_crossing_in_declared_bracket';
    else
        for j = 1:40
            mid = (lo+hi)/2;
            if evaluate(mid,env,spec,beta,a1,a2,g.ElementID)<=0.8, lo=mid; else, hi=mid; end
        end
        critical = (lo+hi)/2; status = 'crossing_bracketed';
    end
    summaries(k) = struct('CaseID',char(cases(k)), ...
        'archived_signed_max',max(g.J4CommonSigned),'upper_at_zero',u0, ...
        'conditional_epsilon_limit',critical,'root_status',status, ...
        'finite_domain_epsilon_limit',domain,'baseline_relative_error',err, ...
        'root_bracket',[lo,hi],'controlling_member_at_zero',member0);
end
curves = table(curveCase,curveEps,curveU,curveMember, ...
    VariableNames={'CaseID','epsilon','nominal_upper_bound','controlling_element'});
writetable(curves,fullfile(outdir,'margin_pilot_matlab_curves.csv'));
result = struct('protocol','error_budget','matlab_version',version, ...
    'matlab_release',version('-release'),'matlab_executed',true,'new_structural_solves',0, ...
    'started_utc',started,'finished_utc',char(datetime('now','TimeZone','UTC', ...
    'Format','yyyy-MM-dd HH:mm:ss')),'elapsed_seconds',toc(clockStart), ...
    'source_rows',height(source),'grid_rows',height(curves),'max_baseline_relative_error', ...
    reproductionError,'all_checks_passed',true,'cases',summaries);
fid = fopen(fullfile(outdir,'margin_pilot_matlab_results.json'),'w','n','UTF-8');
assert(fid>=0); cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'%s',jsonencode(result,PrettyPrint=true));
fig = figure('Visible','off','Units','centimeters','Position',[2 2 18 12],'Color','w');
ax = axes(fig); hold(ax,'on'); colors = [0 .447 .698;.835 .369 0;0 .620 .451;.8 .475 .655];
styles = {'-','--','-.',':'};
for k = 1:numel(cases)
    rows = curves.CaseID==cases(k);
    plot(ax,100*curves.epsilon(rows),curves.nominal_upper_bound(rows), ...
        'Color',colors(k,:),'LineStyle',styles{k},'LineWidth',1.4);
end
yline(ax,0.8,'k--','Inherited nominal threshold');
xlabel(ax,'Hypothetical envelope-relative transfer error (%)');
ylabel(ax,'Conservative nominal upper bound U');
set(ax,'FontName','Times New Roman','FontSize',10,'Box','off');
legend(ax,strrep(cases,'D17_section_',''),'Interpreter','none','Location','northwest');
savefig(fig,fullfile(outdir,'margin_pilot_matlab.fig'));
print(fig,fullfile(outdir,'margin_pilot_matlab.svg'),'-dsvg');
print(fig,fullfile(outdir,'margin_pilot_matlab.pdf'),'-dpdf','-painters');
close(fig);
disp('DIRECTION_MARGIN_PILOT_PASSED');
end
function [u,member,total] = evaluate(eps,env,spec,beta,a1,a2,ids)
channels = {'My','Mz'}; total = zeros(size(ids));
for c = 1:2
    ss = spec.(channels{c}); C = (1+eps)*env(:,c); pair = zeros(numel(C),2);
    for j = 1:2
        s = 2*j-3; den = 1-max(s*C*ss.means'/345,0);
        invalid = any(den<=0,2);
        x = beta.*C.*ss.ranges'./den;
        terms = x.^3./a1;
        below = x<sqrt(a2./a1); fifth = x.^5./a2;
        terms(below) = fifth(below);
        pair(:,j) = sum(terms.*ss.counts',2);
        pair(invalid,j) = inf;
    end
    total = total+max(pair,[],2);
end
[u,k] = max(total); member = ids(k);
end
