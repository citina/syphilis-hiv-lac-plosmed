function [pool_created, pool] = ensure_parallel_pool(num_jobs, num_workers, workingDir)
    % Start (or reuse) a local parallel pool with min(num_jobs, num_workers) workers for the calibration (default
    % num_workers: cores - 2). Under SLURM the pool stays 2 below the allocated cores (the MATLAB client and the
    % Python scoring need a core) and its job storage goes to /scratch1 when it exists. Returns pool_created = false
    % when running sequentially is better or pool creation fails.
    pool_created = false;
    pool = gcp('nocreate');

    slurm_cpus = str2double(getenv('SLURM_CPUS_PER_TASK'));
    if ~isnan(slurm_cpus)
        num_workers = min(num_workers, slurm_cpus - 2);
    end
    maxWorkers = min(num_jobs, max(1, num_workers));
    if maxWorkers <= 1
        return
    end
    if ~isempty(pool)
        fprintf('Reusing existing parallel pool with %d workers.\n', pool.NumWorkers);
        return
    end

    % Up to 3 attempts, each in a fresh job storage folder: a pool that fails to start on a busy node
    % (seen once on Discovery, 2026-10-31) would otherwise run the step sequentially, about 10 times slower.
    slurm_id = getenv('SLURM_JOB_ID');
    for attempt = 1:3
        try
            if ~isempty(slurm_id)
                job_folder = fullfile('/scratch1', getenv('USER'), slurm_id, sprintf('matlab_parpool_%d', attempt));
                if ~exist('/scratch1', 'dir')
                    job_folder = fullfile(workingDir, '.parpool_storage', slurm_id, sprintf('try%d', attempt));
                end
                fprintf('SLURM job %s detected. Creating local pool with %d workers.\n', slurm_id, maxWorkers);
            else
                job_folder = fullfile(workingDir, '.parpool_storage');
                fprintf('Creating local pool with %d workers.\n', maxWorkers);
            end
            if ~exist(job_folder, 'dir'); mkdir(job_folder); end

            c = parcluster('local');
            c.JobStorageLocation = job_folder;
            pool = parpool(c, maxWorkers, 'IdleTimeout', 60);
            pool_created = true;
            return
        catch ME
            fprintf('Parallel pool creation failed (attempt %d of 3):\n%s\n', attempt, ...
                    getReport(ME, 'extended', 'hyperlinks', 'off'));
            try
                delete(gcp('nocreate'));   % a pool that failed to start may already be shut down
            catch
            end
            pause(30 * attempt);
        end
    end
    warning('ensure_parallel_pool:parpool', 'Parallel pool creation failed 3 times; running sequentially.');
    pool = [];
end
