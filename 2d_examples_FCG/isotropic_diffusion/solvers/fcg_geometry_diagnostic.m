function out = fcg_geometry_diagnostic(A,e,w,d,Ad,alpha,D,AD,step,previous)
% Reference-solution diagnostics for a pure Galerkin ROM step only.
% This observes the implemented step; it never replaces its line search.
Ae=A*e; Aw=A*w;
energy=real(e'*Ae); wenergy=real(w'*Aw);
remaining=e-w; after=e-alpha*d;
epsilon2=real(remaining'*(A*remaining))/energy;
after_energy=real(after'*(A*after));
rho2=after_energy/energy;
c=0; history_defect=0; error_history_defect=0;
if ~isempty(D)
    G=real(D'*AD); G=(G+G')/2;
    scale=sqrt(diag(G)); H=G./(scale*scale');
    history_defect=norm(H-eye(size(H)),'fro');
    error_history_defect=norm((AD'*e)./scale)/sqrt(energy);
    [L,flag]=chol(G,'lower');
    if flag==0, c=norm(L\(D'*Aw))^2/wenergy;
    else, c=NaN; end
end
predicted=(epsilon2-c)/(1-c);
alpha_identity=1/(1-c);
out=struct('epsilon_squared',epsilon2,'cos2_theta',c, ...
    'theta_degrees',acosd(sqrt(min(max(c,0),1))), ...
    'alpha_actual',alpha,'alpha_identity',alpha_identity, ...
    'rho_squared_actual',rho2,'rho_squared_identity',predicted, ...
    'identity_defect',rho2-predicted,'alpha_defect',alpha-alpha_identity, ...
    'geometry_violation',max([0,-c,c-epsilon2]), ...
    'galerkin_defect',abs(real(e'*Aw)-wenergy)/max(wenergy,realmin), ...
    'history_orthogonality_defect',history_defect, ...
    'error_history_orthogonality_defect',error_history_defect, ...
    'direction_energy',real(d'*Ad),'error_energy_before',energy, ...
    'error_energy_after',after_energy,'initial_energy',NaN, ...
    'cumulative_identity_squared',NaN,'cumulative_actual_squared',NaN, ...
    'cumulative_identity_defect',NaN);
if step==1
    out.initial_energy=energy;
    out.cumulative_identity_squared=predicted;
elseif ~isempty(previous)
    out.initial_energy=previous.initial_energy;
    out.cumulative_identity_squared=previous.cumulative_identity_squared*predicted;
end
out.cumulative_actual_squared=after_energy/out.initial_energy;
out.cumulative_identity_defect=out.cumulative_actual_squared-out.cumulative_identity_squared;
end
