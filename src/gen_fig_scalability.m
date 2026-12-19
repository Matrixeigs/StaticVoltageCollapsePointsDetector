%% gen_fig_scalability.m  — publication quality, uses extended_scalability.mat
%  Fig. 3: Scalability single-variable (n) up to 3374 buses
cpf_root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(cpf_root, 'src'));
load(fullfile(cpf_root, 'data', 'extended_scalability.mat'));
nb=results.n_bus; t_cpf=results.t_cpf; t_dir=results.t_dir; t_warm=results.t_warm_start;
nc=results.n_cpf_steps; nn=results.n_newton; sp=t_cpf./t_dir;
% exclude non-converged
ok=results.converged==1;
nb=nb(ok); t_cpf=t_cpf(ok); t_dir=t_dir(ok);
nc=nc(ok); nn=nn(ok); sp=sp(ok); t_warm=t_warm(ok);
xlabels=arrayfun(@(n)sprintf('n=%d',n),nb,'uni',false);
LW=1.8; MS=7; FS=10; FN='Times New Roman';
C_cpf=[0 0.35 0.70]; C_dir=[0.80 0.15 0.10];
fig=figure('Units','centimeters','Position',[2 2 17 8],'Color','white');
%% Panel (a): solve time log-log
ax1=subplot(1,2,1);
loglog(ax1,nb,t_cpf,'o-','Color',C_cpf,'LineWidth',LW,'MarkerSize',MS,...
    'MarkerFaceColor',C_cpf,'DisplayName','MATPOWER CPF');
hold(ax1,'on');
loglog(ax1,nb,t_dir,'s-','Color',C_dir,'LineWidth',LW,'MarkerSize',MS,...
    'MarkerFaceColor',C_dir,'DisplayName','Direct Nash-CPF (incl. warm start)');
pC=polyfit(log(nb),log(t_cpf),1); pD=polyfit(log(nb),log(t_dir),1);
nf=linspace(min(nb)*0.85,max(nb)*1.2,200);
loglog(ax1,nf,exp(polyval(pC,log(nf))),'--','Color',C_cpf,'LineWidth',0.8,'HandleVisibility','off');
loglog(ax1,nf,exp(polyval(pD,log(nf))),'--','Color',C_dir,'LineWidth',0.8,'HandleVisibility','off');
ymin = min([t_cpf(:); t_dir(:)]) * 0.7;
ymax = max(t_cpf(:)) * 9.0;
ylim(ax1, [ymin, ymax]);
text(ax1,nb(end)*1.05,t_cpf(end)*1.5,sprintf('$t\\propto n^{%.1f}$',pC(1)),...
    'Interpreter','latex','FontSize',8,'Color','black','FontName',FN);
text(ax1,nb(end)*1.05,t_dir(end)*0.5,sprintf('$t\\propto n^{%.1f}$',pD(1)),...
    'Interpreter','latex','FontSize',8,'Color','black','FontName',FN);
for i=1:length(nb)
    ylbl = min(t_cpf(i)*1.6, ymax/1.7);
    text(ax1,nb(i),ylbl,sprintf('%.0f$\\times$',sp(i)),...
      'Interpreter','latex','FontSize',7,'Color','black','HorizontalAlignment','center','FontName',FN);
end
for i=1:length(nb)
    text(ax1,nb(i),max(t_dir(i)*0.62,ymin*1.25),sprintf('ws %.2fs',t_warm(i)),...
      'FontSize',5.8,'Color',C_dir,'HorizontalAlignment','center','FontName',FN);
end
xlabel(ax1,'Number of buses $n$','Interpreter','latex','FontSize',FS,'FontName',FN,'Color','black');
ylabel(ax1,'Solve time (s)','Interpreter','latex','FontSize',FS,'FontName',FN,'Color','black');
title(ax1,'(a)~Solve time vs.~system size','Interpreter','latex','FontSize',FS,'FontName',FN,'FontWeight','bold','Color','black');
leg1=legend(ax1,'show','Location','northwest','Interpreter','latex','FontSize',8.5,'FontName',FN,'Box','on');
leg1.BoxFace.ColorType='truecoloralpha'; leg1.BoxFace.ColorData=uint8([255 255 255 220].');
leg1.TextColor = 'black';
leg1.EdgeColor = 'black';
grid(ax1,'on'); academic_style(ax1);
%% Panel (b): iterations bar (log)
ax2=subplot(1,2,2);
ncase=length(nb);
bdata=[nc(:),nn(:)];
b=bar(ax2,1:ncase,bdata,0.72,'grouped');
b(1).FaceColor=C_cpf; b(1).EdgeColor='none';
b(2).FaceColor=C_dir; b(2).EdgeColor='none';
set(ax2,'XTick',1:ncase,'XTickLabel',xlabels,'XTickLabelRotation',40,...
    'YScale','log','FontSize',8);
for i=1:ncase
  text(ax2,i+b(2).XOffset,nn(i)*2.2,num2str(nn(i)),...
    'HorizontalAlignment','center','FontSize',7.5,'Color','black','FontName',FN);
end
xlabel(ax2,'System','FontSize',FS,'FontName',FN,'Color','black');
ylabel(ax2,'Number of iterations (log scale)','FontSize',FS,'FontName',FN,'Color','black');
title(ax2,'(b)~Iterations vs.~system size','Interpreter','latex','FontSize',FS,'FontName',FN,'FontWeight','bold','Color','black');
leg2=legend(ax2,{'CPF predictor-corrector','Newton iterations'},...
    'Location','northwest','FontSize',8.5,'FontName',FN,'Box','on');
leg2.BoxFace.ColorType='truecoloralpha'; leg2.BoxFace.ColorData=uint8([255 255 255 220].');
leg2.TextColor = 'black';
leg2.EdgeColor = 'black';
grid(ax2,'on'); ylim(ax2,[0.5,max(nc)*8]); academic_style(ax2);
exportgraphics(fig, fullfile(cpf_root, 'figures', 'fig_scalability.pdf'), 'ContentType', 'vector');
fprintf('Saved: fig_scalability.pdf  (%d cases, up to %d buses)\n',ncase,max(nb));
