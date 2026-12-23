function test_online_geometry_and_initial_guess
% Reuse geometry across parameters without reusing parameter-dependent data.
root=fileparts(fileparts(mfilename('fullpath')));
previous_path=path; cleanup=onCleanup(@() path(previous_path));
addpath(fullfile(root,'solvers'),fullfile(root,'spatial_discretization'), ...
    fullfile(root,'materials'));
nelems=[10 10 10];
[affine,mesh]=assemble_affine_components(nelems);
geometry=build_isotropic_gmg_geometry(nelems);
assert(~isempty(geometry.P),'Exercise at least one prolongation.');
previous_coarse=[];
for mu=[2.1 2.9]
    A=evaluate_affine_matrix(affine,mu);
    b=evaluate_affine_rhs(affine,mu,2.4);
    cached=setup_isotropic_gmg(A,nelems,geometry);
    uncached=setup_isotropic_gmg(A,nelems);
    assert(isequal(cached,uncached),'Cached geometry changed the hierarchy.');
    assert(isequal(cached.P,geometry.P));
    assert(norm(cached.A{2}-geometry.P{1}'*A*geometry.P{1},'fro')<1e-10);
    if ~isempty(previous_coarse)
        assert(norm(cached.A{end}-previous_coarse,'fro')>1, ...
            'Parameter-dependent matrices must be rebuilt.');
    end
    previous_coarse=cached.A{end};
    exact=A\b;
    guesses={[],zeros(size(b)),0.2*exact,exact};
    zero_cg=[]; zero_gmg=[];
    for j=1:numel(guesses)
        x0=guesses{j};
        [x,r,flag,energy]=cg_solve(A,b,1e-10,300,x0,[],exact);
        assert(flag==0 && norm(b-A*x)/norm(b)<2e-10);
        [y,gr,gflag,genergy]=gmg_fcg_solve(A,b,1e-10,300,1,cached,x0,exact);
        assert(gflag==0 && norm(b-A*y)/norm(b)<2e-10);
        if isempty(x0), expected=1; else, expected=norm(b-A*x0)/norm(b); end
        assert(abs(r(1)-expected)<1e-14 && abs(gr(1)-expected)<1e-14);
        if j==1
            zero_cg={x,r,energy}; zero_gmg={y,gr,genergy};
        elseif j==2
            assert(isequal(zero_cg,{x,r,energy}) && isequal(zero_gmg,{y,gr,genergy}));
        elseif j==4
            assert(numel(r)==1 && numel(gr)==1,'Exact initial guess must return immediately.');
        end
    end
    [x,r,flag]=cg_solve(A,b,1e-10,300); % Omitted x0 also means zero.
    assert(flag==0 && isequal(x,zero_cg{1}) && isequal(r,zero_cg{2}));
end
caught=false;
try
    setup_isotropic_gmg(A,[12 10 10],geometry);
catch exception
    caught=strcmp(exception.identifier,'poi:GMGGeometryMismatch');
end
assert(caught,'A geometry for a different mesh must be rejected.');
% Small grids already below the coarse threshold need no prolongations.
small_grid=[4 4 4]; small_geometry=build_isotropic_gmg_geometry(small_grid);
assert(isempty(small_geometry.P));
assert(isequal(setup_isotropic_gmg(speye(prod(small_grid-1)),small_grid,small_geometry), ...
    setup_isotropic_gmg(speye(prod(small_grid-1)),small_grid)));
fprintf('PASS: shared GMG geometry, fresh parameter operators, wrong-grid rejection, zero/nonzero/exact initial guesses.\n');
end
