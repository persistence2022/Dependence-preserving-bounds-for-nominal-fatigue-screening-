function plot_spatial_study(resultRoot,inputRoot,outputRoot)
% Editable quantitative panels and lossless vector exports.
if ~isfolder(outputRoot),mkdir(outputRoot);end
S=readtable(fullfile(resultRoot,'surfaces.csv'),'TextType','string');E=readtable(fullfile(resultRoot,'enclosures.csv'),'TextType','string');
M=readtable(fullfile(resultRoot,'member_targets.csv'),'TextType','string');
P=jsondecode(fileread(fullfile(resultRoot,'port_groups.json')));
nodes=readmatrix(fullfile(inputRoot,'nodes.csv'));mem=readtable(fullfile(inputRoot,'members.csv'));
blue=[0,114,178]/255;orange=[213,94,0]/255;green=[0,158,115]/255;ink=[.12,.16,.20];gray=[.68,.71,.73];
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',10,'defaultTextFontSize',10);
f=figure('Visible','off','Color','w','Units','inches','Position',[1,1,7.4,5.3],'Renderer','painters');
tl=tiledlayout(f,2,3,'Padding','compact','TileSpacing','compact');
ax=nexttile(tl);hold(ax,'on');
xy=[nodes(:,2)+.35*nodes(:,3),nodes(:,4)];xy(:,1)=xy(:,1)/max(abs(xy(:,1)));xy(:,2)=xy(:,2)/max(xy(:,2));
for part=1:2
 for e=1:height(mem),ij=[mem.NodeI(e),mem.NodeJ(e)];plot(ax,xy(ij,1)*.34+part-1,xy(ij,2),'Color',gray,'LineWidth',.45);end
 pg=P.height_group;if part==2,pg=P.east_west_group;end
 for g=1:2
  ix=P.ports(pg==g,3);col=blue;if g==2,col=orange;end
  scatter(ax,xy(ix,1)*.34+part-1,xy(ix,2),10,col,'filled');
 end
end
text(ax,0,-.08,'32 / 24','HorizontalAlignment','center');text(ax,1,-.08,'28 / 28','HorizontalAlignment','center');
plot(ax,NaN,NaN,'o','Color',blue,'MarkerFaceColor',blue,'DisplayName','Zone 1');plot(ax,NaN,NaN,'o','Color',orange,'MarkerFaceColor',orange,'DisplayName','Zone 2');
xlim(ax,[-.5,1.5]);ylim(ax,[-.12,1.05]);axis(ax,'off');panel(ax,'a');
cbpos=[];
for pat=1:2
 ax=nexttile(tl);hold(ax,'on');pattern="height";if pat==2,pattern="east_west";end
 T=S(S.Pattern==pattern&S.Kernel=="range_only"&S.Load==1,:);eta=unique(T.Eta1);Z=reshape(T.J,21,21)';
 % Each mesh cell is a vector polygon. Vertices are evaluation coordinates.
 map=[linspace(.93,blue(1),128)',linspace(.97,blue(2),128)',linspace(.99,blue(3),128)'];
 ee=[-1,((log10(eta(1:end-1))+log10(eta(2:end)))/2)',1];
 for iy=1:21,for ix=1:21
  ci=max(1,min(128,1+round(127*(Z(iy,ix)-.5935)/(.6006-.5935))));
  patch(ax,ee([ix,ix+1,ix+1,ix]),ee([iy,iy,iy+1,iy+1]),map(ci,:),'EdgeColor','none');
 end,end
 plot(ax,[-1,1],[-1,1],'--','Color',ink,'LineWidth',1.1);
 colormap(ax,map);clim(ax,[.5935,.6006]);
 xlim(ax,[-1,1]);ylim(ax,[-1,1]);xticks(ax,[-1,0,1]);yticks(ax,[-1,0,1]);xticklabels(ax,{'0.1','1','10'});yticklabels(ax,{'0.1','1','10'});
 xlabel(ax,'Zone 1 stiffness ratio');ylabel(ax,'Zone 2 stiffness ratio');panel(ax,char('a'+pat));
 if pat==2,cb=colorbar(ax);cb.Ticks=[.594,.597,.600];cb.FontName='Times New Roman';cb.FontSize=9;end
end
ax=nexttile(tl);axd=ax;hold(ax,'on');T=S(S.Pattern=="east_west"&S.Kernel=="range_only"&S.Load==1,:);
A=T(abs(T.Eta1-T.Eta2)<1e-10,:);B=T(abs(T.Eta1-.1)<1e-10,:);
plot(ax,A.Eta2,A.J,'-','Color',blue,'LineWidth',1.5,'DisplayName','Both zones');
plot(ax,B.Eta2,B.J,'-','Color',orange,'LineWidth',1.5,'DisplayName','Zone 2 only');
set(ax,'XScale','log');xlim(ax,[.1,10]);xticks(ax,[.1,1,10]);xlabel(ax,'Stiffness ratio');ylabel(ax,'Nominal fatigue target');
legend(ax,'Location','southwest','Box','off','FontSize',9,'FontName','Times New Roman','AutoUpdate','off');panel(ax,'d');
ax=nexttile(tl);axe=ax;hold(ax,'on');
for pat=1:2
 pattern="height";col=blue;mark='o';lab='Height';if pat==2,pattern="east_west";col=orange;mark='s';lab='East–west';end
 T=E(E.Pattern==pattern&E.Kernel=="range_only"&E.Load==1,:);
 plot(ax,T.Cells,max(T.MinGap,T.MaxGap),['-' mark],'Color',col,'LineWidth',1.4,'MarkerSize',4,'MarkerFaceColor','w','DisplayName',lab);
end
set(ax,'XScale','log','YScale','log');xlabel(ax,'Parameter cells');ylabel(ax,'Maximum endpoint gap');legend(ax,'Location','southwest','Box','off','FontSize',9,'FontName','Times New Roman','AutoUpdate','off');panel(ax,'e');
ax=nexttile(tl);hold(ax,'on');A=M(M.Pattern=="east_west"&M.Eta1==.1&M.Eta2==.1,:);B=M(M.Pattern=="east_west"&M.Eta1==.1&M.Eta2==10,:);
change=B.J-A.J;eligible=find(A.J>.02*max(A.J));neg=eligible(change(eligible)<0);pos=eligible(change(eligible)>0);
[~,ord]=sort(change(neg),'ascend');neg=neg(ord(1:min(4,numel(ord))));[~,ord]=sort(change(pos),'descend');pos=pos(ord(1:min(4,numel(ord))));
idx=[neg;pos];[~,order]=sort(change(idx));idx=idx(order);
for j=1:numel(idx),col=blue;if change(idx(j))>0,col=orange;end;plot(ax,[0,change(idx(j))],[j,j],'-','Color',col,'LineWidth',2);scatter(ax,change(idx(j)),j,22,col,'filled');end
yticks(ax,1:numel(idx));yticklabels(ax,string(A.Member(idx)));xline(ax,0,'-','Color',gray,'LineWidth',.7);xlabel(ax,'Change in member target');ylabel(ax,'Member number');ylim(ax,[.5,numel(idx)+.5]);
ax.XAxis.Exponent=0;xticks(ax,[-.006,0,.003]);xtickformat(ax,'%.3f');xlim(ax,[1.1*min(change(idx)),1.1*max(change(idx))]);panel(ax,'f');
for ax=findall(f,'Type','axes')',set(ax,'Box','off','TickDir','out','LineWidth',.8,'XColor',ink,'YColor',ink,'FontName','Times New Roman','FontSize',10);end
drawnow;
% Replace MATLAB's raster colour-bar strip by individually editable polygons.
cbpos=cb.Position;axlist=findall(f,'Type','axes');apos=cell(numel(axlist),1);for j=1:numel(axlist),apos{j}=axlist(j).Position;end
delete(cb);for j=1:numel(axlist),set(axlist(j),'Parent',f,'Position',apos{j});end;delete(tl);
lgdD=legend(axd,'show','Location','southwest','Box','off','FontSize',9,'FontName','Times New Roman','AutoUpdate','off');
lgdE=legend(axe,'show','Location','southwest','Box','off','FontSize',9,'FontName','Times New Roman','AutoUpdate','off');
set([lgdD,lgdE],'ItemTokenSize',[18,12]);
cax=axes(f,'Position',cbpos,'Color','none');hold(cax,'on');
vv=linspace(.5935,.6006,129);for j=1:128,patch(cax,[0,1,1,0],vv([j,j,j+1,j+1]),map(j,:),'EdgeColor','none');end
set(cax,'XLim',[0,1],'YLim',[.5935,.6006],'XTick',[],'YTick',[.594,.597,.600],'YAxisLocation','right','FontName','Times New Roman','FontSize',9,'Box','on','LineWidth',.8);
ytickformat(cax,'%.3f');
% Keep outward panel labels and axis titles inside the figure canvas.
% Insets change only the layout. Font sizes and quantitative values are fixed.
for ax=findall(f,'Type','axes')'
 ax.Units='normalized';pp=ax.Position;
 ax.Position=[.045+.90*pp(1),.045+.90*pp(2),.90*pp(3),.90*pp(4)];
end
drawnow;
% The decreasing blue curve leaves a clear lower-left legend region.
axd.Units='points';lgdD.Units='points';ap=axd.Position;lp=lgdD.Position;
lgdD.Position=[ap(1)+3,ap(2)+2,lp(3),lp(4)];
axd.Units='normalized';lgdD.Units='normalized';
set(f,'PaperUnits','inches','PaperPosition',[0,0,7.4,5.3],'PaperSize',[7.4,5.3]);
% A white vector frame preserves the page canvas in tight vector exports.
annotation(f,'rectangle',[0,0,1,1],'Color','w','LineWidth',.01,'FaceColor','none');
tighten_axis_label_gaps(f);
savefig(f,fullfile(outputRoot,'Spatial_Stiffness.fig'));
exportgraphics(f,fullfile(outputRoot,'Spatial_Stiffness.pdf'),'ContentType','vector','BackgroundColor','white');
print(f,fullfile(outputRoot,'Spatial_Stiffness.svg'),'-dsvg','-painters');
print(f,fullfile(outputRoot,'Spatial_Stiffness.emf'),'-dmeta','-painters');
print(f,fullfile(outputRoot,'Spatial_Stiffness.png'),'-dpng','-r200');
close(f);
end
function panel(ax,label)
text(ax,-.45,.98,['(' label ')'],'Units','normalized','FontSize',12,'FontWeight','bold','FontName','Times New Roman','VerticalAlignment','bottom','Clipping','off');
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
