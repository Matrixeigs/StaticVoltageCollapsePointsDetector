function bench_threads
original=maxNumCompThreads;
finish=onCleanup(@() maxNumCompThreads(original));
fprintf('default %d PCT %d installed %d\n',original,license('test','Distrib_Computing_Toolbox'),~isempty(ver('parallel')));
addpath('../../Q_validation_20261214/experiments','-end')
[b,t,p,r]=probe_case('case3012wp');
o=struct('lambda0',1,'max_iter',50,'tol',1e-8,'model','smooth','gamma',1e-3,'regulated_buses',r,'warm_start_mode','nash_support','nash_kkt_tol',.005,'nash_bracket_tol',.005,'nash_min_bisect',2,'nash_max_bisect',20,'nash_early_stop',true);
[ref,~,i]=direct_nose_point(b,t,p,o);assert(i.converged);
counts=unique([1 4 original],'stable');times=zeros(3,numel(counts));
for pass=1:3
 order=1:numel(counts);if pass==2,order=fliplr(order);end
 for k=order
  maxNumCompThreads(counts(k));
  c=cputime;start=tic;[l,~,i]=direct_nose_point(b,t,p,o);times(pass,k)=toc(start);
  fprintf('pass %d threads %d sec %.4f CPU %.3f lambda %.12f %s residual %.3g\n',pass,maxNumCompThreads,times(pass,k),cputime-c,l,i.critical_event.type,i.residual_history(end));
  if ~(i.converged && strcmp(i.critical_event.type,'SNB') && abs(l-ref)<1e-8),times(pass,k)=nan;end
 end
end
disp([counts;median(times,1)]);save('parallel_tests/timings3012.mat','times','counts');
end


