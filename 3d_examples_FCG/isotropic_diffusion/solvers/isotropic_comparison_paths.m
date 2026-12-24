function configs = isotropic_comparison_paths(output_root,configs,stamp)
% Use the ordinary per-policy archive names, prefixed with compare-.
for k=1:numel(configs)
    c=configs{k};
    if strcmp(c.update_mode,'adaptive')
        format='auto-start%g-rel%g-growth%g';
        if strcmp(c.first_level_selection,'fixed-pod')
            format='origin-ini%g-rel%g-growth%g';
        end
        setting=sprintf(format,c.eps_svd_initial,c.tau_rel,c.tau_rel_growth);
    else
        setting=['pods' sprintf('-%g',c.pod_tolerances)];
    end
    name=sprintf('compare-%s-grid%dx%dx%d-Nw%d-memory%g-%s-%s', ...
        c.update_mode,c.nelems,c.total_aware_level,c.memory,setting,stamp);
    if isfield(c,'experiment_name')
        custom=char(c.experiment_name);
        assert(~isempty(regexp(custom,'^[A-Za-z0-9_-]+$','once')), ...
            'Use a simple folder name for experiment_name.');
        name=['compare-' c.update_mode '-' custom];
    end
    c.output_dir=fullfile(output_root,'offline-results',name);
    c.basis_dir=c.output_dir;
    c.output_parent=fullfile(output_root,'online-results',name);
    c.plot_dir=fullfile(output_root,'plot',name);
    configs{k}=c;
end
end
