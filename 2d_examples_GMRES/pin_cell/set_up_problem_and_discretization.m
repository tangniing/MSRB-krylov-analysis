% Standalone settings are shared with the paired workflows via rom/setup_pin_cell_fgmres.m.
fgmres_setup_timer = tic;
% Angular grid unrecognized, choices are 6, 14, 26, 38, 50, 74, 86, 110, 146, 170, 194, 
% 230, 266, 302, 350, 434, 590, 770, 974, 1202, 1454, 1730, 2030, 2354, 2702, 3074, 
% 3470, 3890, 4334, 4802, 5294, 5810
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Step 1: set up DG space
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
addpath("spatial_discretization")
addpath("getLebedevSphere")
addpath("materials")
addpath("ifem_solver")
addpath("rom")
addpath("solvers")
addpath("fgmres")

fgmres_defaults = setup_pin_cell_fgmres();

global poly_order
global N_quad
global Nx
global Ny
global local_dof
global spatial_dof
global x_center
global y_center
global dx 
global dy
global quad_x
global quad_w
global ind_space
global ind_poly
global Nv
global vx
global vy
global vel_weight

global Ntheta
global Nz

global rho_record
global local_rhs
global DxMC
global DxML
global DxPC
global DxPR
global DyMC
global DyMB
global DyPC
global DyPT
global SigmaTotal
global SigmaScattering
global diffusion_operator

global DxPlus
global DxMinus
global DyPlus
global DyMinus
global SigmaScatteringUnit1
global SigmaScattering2
global SigmaAbsorptionUnit

global lbc_vec
global rbc_vec
global bbc_vec
global tbc_vec

global apply_zero_initial_guess
global sigma_s
global sigma_a

max_iter = fgmres_defaults.max_iter;
rho_difference_tol = 1e-11;
apply_dsa = true;

poly_order = 1;
N_quad = 4;

sigma_s_left = 0.05;
sigma_s_right = 0.5;
sigma_a_left = 0.05;
sigma_a_right = 0.5;

Nx = 80;
Ny = 80;

Ntheta = 30;
Nz = 6;
Nv = Ntheta*Nz;

%Nv = 230;%14;

local_dof = (poly_order+1)^2;
spatial_dof = Nx*Ny*local_dof;

ind_space = get_spatial_index_map(Nx,Ny,poly_order);
ind_poly = get_poly_index_map(poly_order);

%global eps
%eps = 1e-4
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Step 2: set up mesh
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% computational domain
x_left  = -1.0;
x_right =  1.0;
y_bot   = -1.0;
y_top   =  1.0;

% edge 
x_edge = linspace(x_left,x_right,Nx+1);
y_edge = linspace(y_bot,y_top,Ny+1);

% cener
x_center = 0.5*(x_edge(1:end-1)+x_edge(2:end));
y_center = 0.5*(y_edge(1:end-1)+y_edge(2:end));

% set up dx, dy
dx = zeros(Nx,1);
for i = 1:Nx
    dx(i) = x_edge(i+1)-x_edge(i);
end

dy = zeros(Ny,1);
for j = 1:Ny
    dy(j) = y_edge(j+1)-y_edge(j);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Step 3: SN discretization for the angular space with Lebedev points
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
theta = linspace(pi/Ntheta,2*pi-pi/Ntheta,Ntheta);
wtheta = 2*pi/Ntheta;
[vz,wz] = legpts(Nz);

ind = 1;
vel_weight = zeros(1,Nv);
vx = zeros(Nv,1);
vy = zeros(Nv,1);
for vi = 1:Ntheta
    for vj = 1:Nz
        vx(ind) = sqrt(1-(vz(vj))^2)*cos(theta(vi));
        vy(ind) = sqrt(1-(vz(vj))^2)*sin(theta(vi));
        vel_weight(ind) = wz(vj)*wtheta;
        ind = ind+1;
    end
end
vel_weight = vel_weight/4/pi;

%{
lebedev_tmp = getLebedevSphere(50);
vx = lebedev_tmp.x;
vy = lebedev_tmp.y;
vz = lebedev_tmp.z;
vel_weight = lebedev_tmp.w/4/pi;
%}
%close all;
figure(10086)
scatter(vx,vy,'Linewidth',1.5);

%fplot(@(t) sin(t), @(t) cos(t));
axis equal
axis tight
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Step 4: SN discretization for the angular space with Lebedev points
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% allocate memory for vectors
rho = zeros(spatial_dof,1); 
rho_record = zeros(spatial_dof,1); 
f = zeros(Nv*spatial_dof,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Step 4: DG spatial discretization on the reference elment
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Mass matrix 
mass_1d = ReferenceMass1D(poly_order);
mass_2d = ReferenceMass2D(poly_order);

% Graident
gradient_1d = ReferenceGradient1D(poly_order);

% Flux
[flux_right_edge_plus,...
 flux_right_edge_minus,...
 flux_left_edge_plus,...
 flux_left_edge_minus]=ReferenceFlux1D(poly_order);

% Dx,Dy
[DxMC,DxML] = ReferenceDxMinus2D(flux_right_edge_minus,...
                                 flux_left_edge_minus,...
                                 gradient_1d,...
                                 mass_1d);

[DxPC,DxPR] = ReferenceDxPlus2D(flux_right_edge_plus,...
                                flux_left_edge_plus,...
                                gradient_1d,...
                                mass_1d);

[DyMC,DyMB] = ReferenceDyMinus2D(flux_right_edge_minus,...
                                 flux_left_edge_minus,...
                                 gradient_1d,...
                                 mass_1d);

[DyPC,DyPT] = ReferenceDyPlus2D(flux_right_edge_plus,...
                                flux_left_edge_plus,...
                                gradient_1d,...
                                mass_1d);

% Edge value of the Legendre polynomial
leg_left_edge  = zeros(poly_order+1,1);
leg_right_edge = zeros(poly_order+1,1); 
for k = 0:poly_order
    leg_left_edge(k+1)  = legendre_poly(k,-1.0); 
    leg_right_edge(k+1) = legendre_poly(k,1.0);
end

% Quadrature rule on the 1D reference element
[quad_x,quad_w] = legpts(N_quad);
global leg_value
leg_value = zeros(poly_order+1,N_quad);
for k = 0:poly_order
    for quad = 1:N_quad
        leg_value(k+1,quad) = legendre_poly(k,quad_x(quad));
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Step 5: Assemble matrix for spatial discretizations
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% time
tic;
DxMinus = ConstructDxMinus(DxMC,DxML);
toc;
tic;
DxPlus  = ConstructDxPlus(DxPC,DxPR); 
toc;
tic;
DyMinus = ConstructDyMinus(DyMC,DyMB);
toc;
tic;
DyPlus  = ConstructDyPlus(DyPC,DyPT);
toc;

tic;
SigmaScatteringUnit1 = ConstructCrossSectionMatrix(@sigma_s1);
toc;

tic;
SigmaScattering2 = ConstructCrossSectionMatrix(@sigma_s2);
toc;

tic;
SigmaAbsorptionUnit = ConstructCrossSectionMatrix(@sigma_a1);
toc;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Step 5: Allocate memory for the source 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
source_vec = zeros(spatial_dof,1);
source_vec = DG_integrate(source_vec,@source_function);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Step 6: construct vector for bc
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
lbc_vec = zeros(Ny*local_dof,1); % left
rbc_vec = zeros(Ny*local_dof,1); % right
tbc_vec = zeros(Nx*local_dof,1); % top
bbc_vec = zeros(Nx*local_dof,1); % boundary

lbc_vec = impose_xbc_vec(lbc_vec,@left_bc_function,leg_left_edge,Ny,y_center,dy);
rbc_vec = impose_xbc_vec(rbc_vec,@right_bc_function,leg_right_edge,Ny,y_center,dy);
bbc_vec = impose_ybc_vec(bbc_vec,@bottom_bc_function,leg_left_edge,Nx,x_center,dx);
tbc_vec = impose_ybc_vec(tbc_vec,@top_bc_function,leg_right_edge,Nx,x_center,dx);

fgmres_defaults.setup_seconds = toc(fgmres_setup_timer);
clear fgmres_setup_timer
