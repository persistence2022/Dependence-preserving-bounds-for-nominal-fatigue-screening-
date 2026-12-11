function plot_tower_solver_benchmark(resultRoot,figureRoot)
arguments
 resultRoot (1,:) char=fullfile(fileparts(mfilename('fullpath')),'results')
 figureRoot (1,:) char=fullfile(fileparts(mfilename('fullpath')),'figures')
end
if ~isfolder(figureRoot),mkdir(figureRoot);end
T=readtable(fullfile(resultRoot,'neumann_validation.csv'),'TextType','string');C=readtable(fullfile(resultRoot,'query_costs.csv'),'TextType','string');
blue=[0,.4471,.6980];orange=[.8353,.3686,0];green=[0,.6196,.4510];gray=[.48,.5,.52];
f=figure('Color','w','Units','centimeters','Position',[2,2,18,13]);layout=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
set(f,'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman','DefaultAxesFontSize',10,'DefaultAxesLineWidth',.75);
for k=1:2
 ax=nexttile(layout);hold(ax,'on');tag="range_only";if k==2,tag="inherited_mean";end
 U=T(T.Kernel==tag,:);orders=unique(U.Order);err=zeros(size(orders));width=err;
 for i=1:numel(orders),v=U(U.Order==orders(i),:);err(i)=max(v.RelativeTargetError);width(i)=max(v.RelativeBoundWidth);end
 semilogy(ax,orders,err,'-o','Color',orange,'LineWidth',1.2,'MarkerSize',4,'MarkerFaceColor','w');
 semilogy(ax,orders,width,'--s','Color',blue,'LineWidth',1.2,'MarkerSize',4,'MarkerFaceColor','w');
 set(ax,'YScale','log');xlabel(ax,'Truncation order');ylabel(ax,'Relative discrepancy');
 xlim(ax,[-.2,6.2]);ylim(ax,[1e-10,.1]);yticks(ax,10.^(-9:2:-1));xticks(ax,0:2:6);grid(ax,'on');ax.GridAlpha=.12;ax.YMinorGrid='off';
 text(ax,-.12,1.01,['(' char('a'+k-1) ')'],'Units','normalized','FontWeight','bold','FontSize',11,'VerticalAlignment','bottom','Clipping','off');
 legend(ax,{'Observed error','Enclosure width'},'Location','northeast','Box','off','FontSize',9,'FontName','Times New Roman','AutoUpdate','off');
end
methods=["condensed_direct","augmented_direct","port_exact","port_neumann_bounded"];labels={'Condensed','Augmented','Port exact','Bounded series'};
med=zeros(4,3);lo=zeros(4,1);hi=lo;
for m=1:4
 U=C(C.Method==methods(m),:);batch=zeros(5,3);
 for r=1:5,V=U(U.Repeat==r,:);batch(r,:)=[sum(V.SolveSeconds),sum(V.RecoverySeconds),sum(V.FatigueSeconds)]/height(V)*1000;end
 med(m,:)=median(batch,1);lo(m)=min(batch(:,1));hi(m)=max(batch(:,1));
end
ax=nexttile(layout);hold(ax,'on');b=bar(ax,1:4,med(:,1),.6,'FaceColor',orange,'EdgeColor','none');
errorbar(ax,1:4,med(:,1),med(:,1)-lo,hi-med(:,1),'.','Color',[.15,.15,.15],'LineWidth',.85,'CapSize',6);
set(ax,'XTick',1:4,'XTickLabel',labels,'XTickLabelRotation',20);ylabel(ax,'Solve and bound setup (ms)');
grid(ax,'on');ax.XGrid='off';ax.GridAlpha=.12;text(ax,-.12,1.01,'(c)','Units','normalized','FontWeight','bold','FontSize',11,'VerticalAlignment','bottom','Clipping','off');
ax=nexttile(layout);b=bar(ax,1:4,med,'stacked','BarWidth',.6);b(1).FaceColor=orange;b(2).FaceColor=gray;b(3).FaceColor=blue;for j=1:3,b(j).EdgeColor='none';end
set(ax,'XTick',1:4,'XTickLabel',labels,'XTickLabelRotation',20);ylabel(ax,'Complete query (ms)');
grid(ax,'on');ax.XGrid='off';ax.GridAlpha=.12;text(ax,-.12,1.01,'(d)','Units','normalized','FontWeight','bold','FontSize',11,'VerticalAlignment','bottom','Clipping','off');
legend(ax,{'Solve and bound setup','Stress recovery','Fatigue evaluation'},'Location','northeast','Box','off','FontSize',8,'FontName','Times New Roman','AutoUpdate','off');
ylim(ax,[0,max(sum(med,2))*1.55]);
set(findall(f,'Type','axes'),'TickDir','out','Box','off');drawnow;
% Preserve the full vector canvas around outward labels in tight exports.
annotation(f,'rectangle',[0,0,1,1],'Color','w','LineWidth',.01,'FaceColor','none');
% Keep panel positions fixed when manual label spacing replaces automatic spacing.
axlist=findall(f,'Type','axes');apos=cell(numel(axlist),1);
for j=1:numel(axlist),axlist(j).Units='normalized';apos{j}=axlist(j).Position;end
for j=1:numel(axlist),set(axlist(j),'Parent',f,'Position',apos{j});end
delete(layout);drawnow;
for j=1:numel(axlist)
 ax=axlist(j);
 if strcmp(ax.YLabel.String,'Relative discrepancy')
  legend(ax,{'Observed error','Enclosure width'},'Location','northeast','Box','off','FontSize',9,'FontName','Times New Roman','AutoUpdate','off');
 elseif strcmp(ax.YLabel.String,'Complete query (ms)')
  legend(ax,{'Solve and bound setup','Stress recovery','Fatigue evaluation'},'Location','northeast','Box','off','FontSize',8,'FontName','Times New Roman','AutoUpdate','off');
 end
end
tighten_axis_label_gaps(f);
savefig(f,fullfile(figureRoot,'Tower_solver_benchmark.fig'));
exportgraphics(f,fullfile(figureRoot,'Tower_solver_benchmark.pdf'),'ContentType','vector','BackgroundColor','white');
print(f,fullfile(figureRoot,'Tower_solver_benchmark.svg'),'-dsvg','-painters');
print(f,fullfile(figureRoot,'Tower_solver_benchmark.emf'),'-dmeta','-painters');
close(f);
end

function tighten_axis_label_gaps(f)
% Reduce label-to-tick whitespace without moving ticks or plotted data.
for ax=findall(f,'Type','axes')'
 ax.XLim=ax.XLim;ax.YLim=ax.YLim;ax.XTick=ax.XTick;ax.YTick=ax.YTick;
 if ~isempty(ax.XLabel.String)
  ax.XLabel.Units='points';p=ax.XLabel.Position;p(2)=p(2)+1.5;ax.XLabel.Position=p;
 end
 if ~isempty(ax.YLabel.String)
  ax.YLabel.Units='points';p=ax.YLabel.Position;p(1)=p(1)+1.5;ax.YLabel.Position=p;
 end
end
drawnow;
end
