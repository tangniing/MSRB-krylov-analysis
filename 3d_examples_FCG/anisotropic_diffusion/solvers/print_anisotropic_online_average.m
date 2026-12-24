function print_anisotropic_online_average(average,log_id)
% Print every method from the saved averages, outside all solver timers.
if nargin<2, log_id=[]; end
emit('\nAverage online performance (all %d test parameters):\n',average.test_count(1));
emit('Total = required GMG setup + solve. A,b assembly is reported separately.\n');
for k=1:height(average)
    name=char(string(average.method(k)));
    if strcmp(name,'ROM-fixed'), name='ROM-fixed (MSRB-FCG)'; end
    if strcmp(name,'ROM-adaptive'), name='ROM-adaptive (AD-MSRB-FCG)'; end
    emit('  %s: mean iterations=%.3f, mean true residual=%.6e, failed=%d/%d\n', ...
        name,average.mean_iterations(k),average.mean_true_relative_residual(k), ...
        average.failed_count(k),average.test_count(k));
    emit('    Mean assembly=%.6fs; solve=%.6fs; GMG setup=%.6fs; total=%.6fs\n', ...
        average.assembly_seconds(k),average.solve_seconds(k),average.gmg_setup_seconds(k),average.total_seconds(k));
    if ismember('snapshot_seconds',average.Properties.VariableNames) && average.snapshot_seconds(k)>0
        emit('    Offline: snapshot solves=%.6fs + ROM training=%.6fs = %.6fs; startup (excluded from N_BE)=%.6fs\n', ...
            average.snapshot_seconds(k),average.rom_training_seconds(k),average.offline_seconds(k),average.startup_seconds(k));
    end
    emit('    Speedup/CG=%.4gx; speedup/GMG=%.4gx; N_BE/CG=%s; N_BE/GMG=%s\n', ...
        average.speedup_vs_cg(k),average.speedup_vs_gmg(k), ...
        count_text(average.N_BE_vs_cg(k)),count_text(average.N_BE_vs_gmg(k)));
end
emit('CG averages include actual times of nonconverged runs; -- denotes an unavailable N_BE.\n');

    function emit(varargin)
        message=sprintf(varargin{:});
        fprintf(1,'%s',message);
        if ~isempty(log_id), fprintf(log_id,'%s',message); end
    end
end

function text=count_text(value)
if isnan(value), text='--'; else, text=sprintf('%g',value); end
end
