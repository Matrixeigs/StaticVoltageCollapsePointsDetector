%% gen_fig_pv_curve.m  — publication quality
%  Fig. 1: P-V curve + Nash equilibrium + Newton trajectory (IEEE-30, bus 8)
%  Validates Contribution 1.
cpf_root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(cpf_root, 'src'));
if exist('mpoption', 'file') ~= 2 || exist('runcpf', 'file') ~= 2
    local_mp = fullfile(cpf_root, '..', 'matpower');
    if exist(local_mp, 'dir') == 7
        addpath(genpath(local_mp));
    end
end
assert(exist('mpoption', 'file') == 2 && exist('runcpf', 'file') == 2, ...
    'MATPOWER is not on the MATLAB path. Prefer run_all_validation(''MatpowerPath'', ...).');
mpopt_cpf = mpoption('cpf.stop_at','NOSE','cpf.step',0.015,...
    'cpf.adapt_step',1,'cpf.step_max',0.06,'out.all',0,'verbose',0);
mpopt_pf = mpoption('out.all',0,'verbose',0);
mpcb = loadcase('case30'); mpct = mpcb;
mpct.bus(:,3)=mpct.bus(:,3)*2; mpct.bus(:,4)=mpct.bus(:,4)*2;
mpct.gen(:,2)=mpct.gen(:,2)*2;
res_cpf = runcpf(mpcb,mpct,mpopt_cpf);
lam_cpf=res_cpf.cpf.lam; V_cpf=res_cpf.cpf.V;
[~,wb]=min(abs(V_cpf(:,end))); Vm_pv=abs(V_cpf(wb,:));
opts.tol=1e-8; opts.max_iter=30; opts.verbose=0; opts.lambda0=1.0; opts.store_iterates=true;
opts.warm_start_mode='nash_support'; opts.nash_kkt_tol=5e-3;
opts.nash_bracket_tol=5e-3; opts.nash_min_bisect=2; opts.nash_max_bisect=12;
opts.nash_early_stop=true;
[lam_star,V_star,info]=direct_nose_point(mpcb,mpct,mpopt_pf,opts);
lam_it=info.lam_iterates; Vm_it=info.Vm_iterates(wb,:);
LW=1.8; LWt=1.0; MS=7; FS=10; FN='Times New Roman';
C_cpf=[0 0.35 0.70]; C_dir=[0.80 0.15 0.10]; C_newt=[0.13 0.55 0.13];
fig=figure('Units','centimeters','Position',[2 2 13 9.5],'Color','white');
ax=axes(fig);
plot(ax,lam_cpf,Vm_pv,'-','Color',C_cpf,'LineWidth',LW,'DisplayName','P-V curve (MATPOWER CPF)');
hold(ax,'on');
plot(ax,lam_it,Vm_it,'--','Color',C_newt,'LineWidth',LWt,'HandleVisibility','off');
plot(ax,lam_it,Vm_it,'o','Color',C_newt,'MarkerFaceColor',C_newt,'MarkerSize',MS,'LineWidth',0.5,...
    'DisplayName',sprintf('Newton iterates (%d steps)',length(lam_it)));
for i=1:length(lam_it)
  text(ax,lam_it(i)+0.06,Vm_it(i)+0.004,sprintf('$k\\!=\\!%d$',i),...
    'Interpreter','latex','FontSize',7.5,'Color','black','FontName',FN);
end
Vm_star=abs(V_star(wb));
plot(ax,lam_star,Vm_star,'p','Color',C_dir,'MarkerFaceColor',C_dir,'MarkerSize',14,'LineWidth',0.5,...
    'DisplayName',sprintf('Nash eq. $\\lambda^*=%.4f$',lam_star));
plot(ax,lam_cpf(end),Vm_pv(end),'d','Color',C_cpf,'MarkerFaceColor','none','MarkerSize',10,'LineWidth',1.5,...
    'DisplayName',sprintf('CPF nose $\\lambda^*=%.4f$',lam_cpf(end)));
xlabel(ax,'Loading parameter $\lambda$','Interpreter','latex','FontSize',FS,'FontName',FN,'Color','black');
ylabel(ax,sprintf('$|V_{%d}|$ (p.u.)',wb),'Interpreter','latex','FontSize',FS,'FontName',FN,'Color','black');
title(ax,'P-V Curve and Nash Equilibrium (IEEE 30-Bus System)','FontName',FN,'FontSize',FS,'FontWeight','bold','Color','black');
leg=legend(ax,'show','Location','southwest','Interpreter','latex','FontSize',8.5,'FontName',FN,'Box','on');
leg.BoxFace.ColorType='truecoloralpha'; leg.BoxFace.ColorData=uint8([255 255 255 220].');
leg.TextColor = 'black';
leg.EdgeColor = 'black';
grid(ax,'on'); academic_style(ax);
ax2=axes(fig,'Position',[0.57 0.54 0.32 0.31]);
plot(ax2,lam_cpf,Vm_pv,'-','Color',C_cpf,'LineWidth',LW); hold(ax2,'on');
plot(ax2,lam_it,Vm_it,'--o','Color',C_newt,'MarkerFaceColor',C_newt,'MarkerSize',5,'LineWidth',LWt);
plot(ax2,lam_star,Vm_star,'p','Color',C_dir,'MarkerFaceColor',C_dir,'MarkerSize',11);
plot(ax2,lam_cpf(end),Vm_pv(end),'d','Color',C_cpf,'MarkerFaceColor','none','MarkerSize',8,'LineWidth',1.5);
xlim(ax2,[lam_star-0.4,lam_star+0.15]); ylim(ax2,[Vm_star-0.08,Vm_star+0.06]);
xlabel(ax2,'$\lambda$','Interpreter','latex','FontSize',7.5,'Color','black');
ylabel(ax2,'$|V|$ (p.u.)','Interpreter','latex','FontSize',7.5,'Color','black');
title(ax2,'Nose-point region','FontSize',7.5,'FontName',FN,'Color','black');
grid(ax2,'on'); academic_style(ax2);
axes(ax);
rectangle(ax,'Position',[lam_star-0.4,Vm_star-0.08,0.55,0.14],...
    'EdgeColor',[0.4 0.4 0.4],'LineStyle','--','LineWidth',0.8);
exportgraphics(fig, fullfile(cpf_root, 'figures', 'fig_pv_curve.pdf'), 'ContentType', 'vector');
fprintf('Saved: fig_pv_curve.pdf  (bus %d, diff=%.2e)\n',wb,abs(lam_star-lam_cpf(end)));
