from pathlib import Path
p=Path('run_all_validation.m')
s=p.read_text(encoding='utf8')
s=s.replace("%     'OnlyOpfDm'", "%     'OpfDmWorkers'         - local processes for independent Q cases (default 1)\n%     'OnlyOpfDm'").replace('cfg.OnlyOpfDm = false;', 'cfg.OnlyOpfDm = false;\ncfg.OpfDmWorkers = 1;')
a=s.index("fprintf('\\n=== Q-limited (LIB + SNB)")
b=s.index('    cname = case_list{k};',a)
c=s.index('    checkpoint.rows',b)
d=s.index('out = struct();',c)
e=s.index('function [base, target] = unlimit_reference_q',d)
body=s[b:c].replace('    cname = case_list{k};\n','').replace('rows(k)','row')
s=s[:a]+s[a:b].split('for k =')[0]+"""validateattributes(cfg.OpfDmWorkers,{'numeric'},{'scalar','real','finite','positive','integer'});
workers=min(cfg.OpfDmWorkers,n_cases);
if workers>1
    pool=gcp('nocreate');
    if isempty(pool)
        pool=parpool('Processes',workers);
        closePool=onCleanup(@() delete(pool)); %#ok<NASGU>
    elseif ~isa(pool,'parallel.ProcessPool') || pool.NumWorkers~=workers
        error('Use a local process pool of the requested size or start a fresh MATLAB session.');
    end
    % Queue the larger cases first. Only the client writes the checkpoint.
    order=n_cases:-1:1;
    futures(1,n_cases)=parallel.FevalFuture;
    for j=1:n_cases
        k=order(j);
        futures(j)=parfeval(pool,@run_q_worker,1,case_list{k},cfg,mpopt_q,rows(k));
    end
    cancelPending=onCleanup(@() cancel(futures)); %#ok<NASGU>
end
for j=1:n_cases
    if workers>1
        [slot,result]=fetchNext(futures);
        k=order(slot);
        rows(k)=result;
        fprintf('[%d/%d] %s: %s, Direct %s, lambda %.10g\\n', ...
            j,n_cases,case_list{k},result.status,result.direct_bif_type,result.lambda_direct);
    else
        k=j;
        rows(k)=run_q_case(case_list{k},cfg,mpopt_q,rows(k));
    end
"""+s[c:d]+s[d:e].replace('out.rows      = rows;', 'out.rows      = rows;\nout.workers = workers;')+"""function row=run_q_worker(cname,cfg,mpopt_q,row)
% Avoid nested numerical threading and restore settings on a reused pool.
previous=maxNumCompThreads(1);
restoreThreads=onCleanup(@() maxNumCompThreads(previous)); %#ok<NASGU>
stream=rng;
restoreRng=onCleanup(@() rng(stream)); %#ok<NASGU>
rng(cfg.Seed,'twister');
row=run_q_case(cname,cfg,mpopt_q,row);
end

function row=run_q_case(cname,cfg,mpopt_q,row)
"""+body+"""end

"""+s[e:]
p.write_text(s,encoding='utf8')
