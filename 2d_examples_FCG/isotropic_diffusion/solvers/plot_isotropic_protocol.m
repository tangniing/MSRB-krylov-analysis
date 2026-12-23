function plot_isotropic_protocol(result,output)
if ~isfolder(output), mkdir(output); end
% Paired residual histories and reference-based energy bounds for sample 1.
sample=1; names={['ROM-' result.config.update_mode],'GMG-FCG','CG'};

fig=figure('Visible','off','Color','w','Position',[100 100 1100 430]);
cleanup=onCleanup(@() close(fig));
tiledlayout(fig,1,2); ax=nexttile; hold(ax,'on');
for method=1:3
    h=result.runs{sample,method}.residual_history;
    semilogy(ax,0:numel(h)-1,max(h,realmin),'DisplayName',names{method});
end
set(ax,'YScale','log'); grid(ax,'on'); xlabel(ax,'Iteration');
ylabel(ax,'Relative residual ||r_m||_2 / ||b||_2'); legend(ax,'Location','best');

ax=nexttile; hold(ax,'on');
rom=result.runs{sample,1}; h=rom.Ainv_residual_history;
semilogy(ax,0:numel(h)-1,max(h,realmin),'-o','DisplayName','Measured A-energy error');
steps=[]; one=[]; product=[]; cumulative=1;
for step=1:numel(rom.fcg_diagnostics)
    q=rom.fcg_diagnostics{step};
    if isempty(q), break; end % Theorem's pure-ROM sequence ends at fallback.
    epsilon=sqrt(max(q.epsilon_squared,0)); cumulative=cumulative*epsilon;
    steps(end+1)=step; one(end+1)=epsilon*h(step); product(end+1)=cumulative;
end
semilogy(ax,steps,max(one,realmin),'--s','DisplayName','One-step energy bound');
semilogy(ax,steps,max(product,realmin),':d','DisplayName','Product energy bound');
set(ax,'YScale','log'); grid(ax,'on'); xlabel(ax,'Iteration');
ylabel(ax,'||u^*-u_m||_A / ||u^*||_A'); legend(ax,'Location','best');

exportgraphics(fig,fullfile(output,'residual_energy_protocol.png'),'Resolution',200);
exportgraphics(fig,fullfile(output,'residual_energy_protocol.pdf'),'ContentType','vector');
end
