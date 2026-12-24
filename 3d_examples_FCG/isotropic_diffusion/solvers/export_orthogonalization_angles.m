function filename=export_orthogonalization_angles(angles,summary,parameters,output)
% Export third-ROM-step diagnostics without rerunning any numerical solves.
filename=fullfile(output,'angle_gain.tex');
if isempty(angles), return; end
sample=angles.sample(1);
assert(all(angles.sample==sample & angles.m==2));
assert(parameters(sample,1)==sample);
lines={'% Requires booktabs. Diagnostics reuse the shared online experiment.', ...
    '\begin{table}[ht]','\centering', ...
    sprintf(['\\caption{Orthogonalization angle $\\cos\\theta_2^{(t)}$ and one-step energy-error ' ...
    'contraction $\\rho_2^{(t)}:=\\|e_3\\|_{A_\\mu}/\\|e_2\\|_{A_\\mu}$ ' ...
    'at step $m=2$ (third update, $N_w=3$) for test parameter ' ...
    '$(\\mu_1,\\mu_2)=(%.8f,%.8f)$ (sample %d). ' ...
    'The diagnostics are taken from the same shared-setup sensitivity experiment.}'], ...
    parameters(sample,2),parameters(sample,3),sample), ...
    '\label{tab:iso_angle_gain}','\small','\begin{tabular}{ccccccc}','\toprule', ...
    '$\boldsymbol{\tau}_{\mathrm{rel}}$ & $t$ & $\bar\epsilon_2$ & $\cos\theta_2^{(t)}$ & $\cos\theta_2^{(t)}/\bar\epsilon_2$ & $\rho_2^{(t)}$ & $1-\rho_2^{(t)}/\bar\epsilon_2$ \\', ...
    '\midrule'};
for k=1:height(angles)
    a=angles(k,:); r=summary(summary.run==a.run,:);
    assert(height(r)==1 && r.Nw==3 && r.t==a.t);
    target_text=char(string(r.targets));
    targets=sscanf(strrep(strrep(target_text,'[',''),']',''),'%f')';
    assert(numel(targets)==3);
    labels=arrayfun(@scientific_tex,targets,'UniformOutput',false);
    lines{end+1}=sprintf('$(%s)$ & %d & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ \\\\', ...
        strjoin(labels,','),a.t,scientific_tex(a.epsilon),scientific_tex(a.cos_theta), ...
        scientific_tex(a.cos_over_epsilon),scientific_tex(a.rho),scientific_tex(a.relative_gain)); %#ok<AGROW>
end
lines=[lines,{'\bottomrule','\end{tabular}','\end{table}'}];
fid=fopen(filename,'w'); assert(fid>=0);
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',lines{:});
end

function text=scientific_tex(value)
if value==0, text='0'; return; end
exponent=floor(log10(abs(value))); mantissa=value/10^exponent;
if abs(mantissa-1)<1e-12, text=sprintf('10^{%d}',exponent);
else, text=sprintf('%.5f\\times10^{%d}',mantissa,exponent); end
end
