%% gen_fig_lambda0.m  — publication quality
%  Fig. 4: Single-variable lambda0 sensitivity (20-point sweep)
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
cases={'case30','case118'}; labels={'IEEE-30','IEEE-118'};
C=[0 0.35 0.70; 0.80 0.15 0.10];
lambda0_sw=[0.05,0.10,0.20,0.30,0.50,0.70,1.0,1.3,1.5,1.7,2.0,...
            2.5,3.0,3.5,4.0,4.5,5.0,5.5,6.0,7.0];
opts_b.tol=1e-8; opts_b.max_iter=30; opts_b.verbose=0; opts_b.init_perturb=0;
opts_b.warm_start_mode='nash_support'; opts_b.nash_kkt_tol=5e-3;
opts_b.nash_bracket_tol=5e-3; opts_b.nash_min_bisect=2;
opts_b.nash_max_bisect=12; opts_b.nash_early_stop=true;
mpopt=mpoption('out.all',0,'verbose',0);
if exist('extended_scalability.mat','file') == 2
  S=load(fullfile(cpf_root, 'data', 'extended_scalability.mat'), 'results');
  lam_ref=containers.Map();
  for ir=1:numel(S.results.name)
    lam_ref(S.results.name{ir})=S.results.lam_cpf(ir);
  end
else
  mpopt_cpf=mpoption(mpopt,'cpf.stop_at','NOSE','cpf.step',0.02,...
      'cpf.adapt_step',1,'cpf.step_max',0.1);
  lam_ref=containers.Map();
  for ir=1:numel(cases)
    mb=loadcase(cases{ir}); mt=mb;
    mt.bus(:,3)=mt.bus(:,3)*2; mt.bus(:,4)=mt.bus(:,4)*2;
    mt.gen(:,2)=mt.gen(:,2)*2;
    rc=runcpf(mb,mt,mpopt_cpf);
    lam_ref(cases{ir})=rc.cpf.lam(end);
  end
end
LW=1.8; MS=7; FS=10; FN='Times New Roman';
RES={};
for ic=1:length(cases)
  mpcb=loadcase(cases{ic}); mpct=mpcb;
  mpct.bus(:,3)=mpct.bus(:,3)*2; mpct.bus(:,4)=mpct.bus(:,4)*2;
  mpct.gen(:,2)=mpct.gen(:,2)*2;
  nL=length(lambda0_sw);
  ni=zeros(1,nL); ok=false(1,nL); re=zeros(1,nL);
  for il=1:nL
    opts=opts_b; opts.lambda0=lambda0_sw(il);
    [ls,~,info]=direct_nose_point(mpcb,mpct,mpopt,opts);
    ni(il)=info.n_iter; ok(il)=info.converged;
    re(il)=abs(ls-lam_ref(cases{ic}))/lam_ref(cases{ic})*100;
  end
  RES{ic}=struct('ni',ni,'ok',ok,'re',re);
end
fig=figure('Units','centimeters','Position',[2 2 16 7.5],'Color','white');
ax1=subplot(1,2,1); hold(ax1,'on');
fill(ax1,[0.05 4.0 4.0 0.05],[0 0 35 35],[0.92 0.97 0.92],'EdgeColor','none','FaceAlpha',0.5,'HandleVisibility','off');
for ic=1:length(cases)
  d=RES{ic}; idx=d.ok;
  plot(ax1,lambda0_sw(idx),d.ni(idx),['-',char(111+ic-1+ic)],...
      'Color',C(ic,:),'LineWidth',LW,'MarkerSize',MS,'MarkerFaceColor',C(ic,:),'DisplayName',labels{ic});
  if any(~idx)
    plot(ax1,lambda0_sw(~idx),d.ni(~idx),'x','Color',[0.7 0 0],'MarkerSize',11,'LineWidth',2,'HandleVisibility','off');
  end
end
yline(ax1,30,'k:','$K_{\max}$','LineWidth',0.9,'Interpreter','latex','FontSize',8,'HandleVisibility','off');
text(ax1,2.0,31.5,'convergence basin','FontSize',8,'Color','black','HorizontalAlignment','center','FontName',FN);
xlabel(ax1,'Initial loading parameter $\lambda_0$','Interpreter','latex','FontSize',FS,'FontName',FN,'Color','black');
ylabel(ax1,'Newton iterations','FontSize',FS,'FontName',FN,'Color','black');
title(ax1,'(a)~Convergence vs.~$\lambda_0$','Interpreter','latex','FontSize',FS,'FontName',FN,'FontWeight','bold','Color','black');
leg1=legend(ax1,'show','Location','northeast','FontSize',8.5,'FontName',FN,'Box','on');
leg1.BoxFace.ColorType='truecoloralpha'; leg1.BoxFace.ColorData=uint8([255 255 255 220].');
leg1.TextColor = 'black';
leg1.EdgeColor = 'black';
grid(ax1,'on'); ylim(ax1,[0 35]); xlim(ax1,[0 7.2]); academic_style(ax1);
ax2=subplot(1,2,2); hold(ax2,'on');
for ic=1:length(cases)
  d=RES{ic};
  semilogy(ax2,lambda0_sw,max(d.re,1e-12),'s-','Color',C(ic,:),...
      'LineWidth',LW,'MarkerSize',MS,'MarkerFaceColor',C(ic,:),'DisplayName',labels{ic});
end
yline(ax2,1e-6,'k:','$10^{-6}$\%','LineWidth',0.9,'Interpreter','latex','FontSize',8,'HandleVisibility','off');
xlabel(ax2,'Initial loading parameter $\lambda_0$','Interpreter','latex','FontSize',FS,'FontName',FN,'Color','black');
ylabel(ax2,'Relative error $|\Delta\lambda^*|/\lambda^*$ (\%)','Interpreter','latex','FontSize',FS,'FontName',FN,'Color','black');
title(ax2,'(b)~Accuracy vs.~$\lambda_0$','Interpreter','latex','FontSize',FS,'FontName',FN,'FontWeight','bold','Color','black');
leg2=legend(ax2,'show','Location','northeast','FontSize',8.5,'FontName',FN,'Box','on');
leg2.BoxFace.ColorType='truecoloralpha'; leg2.BoxFace.ColorData=uint8([255 255 255 220].');
leg2.TextColor = 'black';
leg2.EdgeColor = 'black';
grid(ax2,'on'); set(ax2,'YScale','log'); xlim(ax2,[0 7.2]); academic_style(ax2);
exportgraphics(fig, fullfile(cpf_root, 'figures', 'fig_lambda0.pdf'), 'ContentType', 'vector');
fprintf('Saved: fig_lambda0.pdf\n');
