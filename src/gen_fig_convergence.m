%% gen_fig_convergence.m  — publication quality
%  Fig. 2: Quadratic convergence semi-log profile (single variable: Newton step k)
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
cases={'case30','case118','case300'};
labels={'IEEE-30 (30 buses)','IEEE-118 (118 buses)','IEEE-300 (300 buses)'};
marks={'o','s','^'};
C=[0 0.35 0.70; 0.80 0.15 0.10; 0.93 0.60 0.00];
opts.tol=1e-10; opts.max_iter=50; opts.verbose=0; opts.lambda0=1.0;
opts.warm_start_mode='nash_support'; opts.nash_kkt_tol=5e-3;
opts.nash_bracket_tol=5e-3; opts.nash_min_bisect=2; opts.nash_max_bisect=16;
opts.nash_early_stop=true;
mpopt=mpoption('out.all',0,'verbose',0);
LW=1.45; MS=4.6; FS=6.8; TFS=7.4; LFS=6.2; FN='Times New Roman';
fig=figure('Units','centimeters','Position',[2 2 9.4 7.2],'Color','white');
set(fig,'Toolbar','none');
ax=axes(fig); ax.Toolbar.Visible='off'; hold(ax,'on');
all_res={};
for ic=1:length(cases)
  mpcb=loadcase(cases{ic}); mpct=mpcb;
  mpct.bus(:,3)=mpct.bus(:,3)*2; mpct.bus(:,4)=mpct.bus(:,4)*2;
  mpct.gen(:,2)=mpct.gen(:,2)*2;
  [~,~,info]=direct_nose_point(mpcb,mpct,mpopt,opts);
  all_res{ic}=info.residual_history;
  k_vec=(0:length(info.residual_history)-1)';
  semilogy(ax,k_vec,info.residual_history,...
      [marks{ic},'-'],'Color',C(ic,:),'LineWidth',LW,'MarkerSize',MS,...
      'MarkerFaceColor',C(ic,:),'DisplayName',labels{ic});
end
r0=all_res{1}(1); r1=all_res{1}(2); Cq=r1/r0^2;
k_ref=0:5; ref_q=r0*(Cq*r0).^(2.^k_ref-1); ref_q(ref_q<1e-16)=NaN;
semilogy(ax,k_ref,ref_q,'k--','LineWidth',1.2,'DisplayName','Quadratic ref. ($\propto r_0^{2^\ell}$)');
xlabel(ax,'Newton iteration $\ell$','Interpreter','latex','FontSize',FS,'FontName',FN,'Color','black');
ylabel(ax,'$\|F_\gamma(y^\ell)\|_\infty$','Interpreter','latex','FontSize',FS,'FontName',FN,'Color','black');
title(ax,'Convergence Profile of Direct Nash-CPF Solver','FontName',FN,'FontSize',TFS,'FontWeight','bold','Color','black');
leg=legend(ax,'show','Location','southwest','Interpreter','latex','FontSize',LFS,'FontName',FN,'Box','on');
leg.BoxFace.ColorType='truecoloralpha'; leg.BoxFace.ColorData=uint8([255 255 255 220].');
leg.TextColor = 'black';
leg.EdgeColor = 'black';
yline(ax,opts.tol,':','$\varepsilon=10^{-10}$','Interpreter','latex','Color',[0.25 0.25 0.25],...
    'FontName',FN,'FontSize',LFS,'LabelHorizontalAlignment','left','HandleVisibility','off');
set(ax,'YScale','log','XTick',0:3); academic_style(ax, 0.28);
set(ax,'FontSize',FS,'Layer','top','XMinorGrid','off','YMinorGrid','on', ...
    'GridAlpha',0.55,'MinorGridAlpha',0.32,'GridLineStyle',':','MinorGridLineStyle',':');
grid(ax,'on');
xlim(ax,[-0.15, 3.15]); ylim(ax,[1e-15 1e-1]);
exportgraphics(fig, fullfile(cpf_root, 'figures', 'fig_convergence.pdf'), 'ContentType', 'vector');
fprintf('Saved: fig_convergence.pdf\n');
