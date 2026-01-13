clear 
close all


% % User Inputs
param.nx			        =	100;		% Defines grid points in x 
param.ny			        =	50;		% Defines grid points in y 
param.Lx			        =	0.05;		% (m) Domain Width
param.Ly			        =	0.025;	  	% (m) Domain Height
param.dt			        =	0.125;		% (s) Timestep
param.tmax			        =	30;		% (s) End time. With pseudotransient, this is the maximum number of iterations.
param.pseudoTransientTol    =   1e-10;         % Tolerence if doing steady solution via pseudo-transient. Set to zero for unsteady.

param.Th			        =	100;		    % (C) Temperature on Hot Wall
param.Tc			        =	20;			% (C) Temperature on Cold Wall
param.gravity		        =	9.81;		% (m/s^2) Gravity
param.beta			        =	7.0E-4;  	% (1/K) Fluid Prperty, thermal expansion Coeff 
param.visc			        =	31.0E-6;	% (m^2/s) Fluid Prperty, kinematic viscosity
param.alpha 		        = 	7.6E-8; 	% (m^2/s) Fluid Prperty, thermal diffusivity 

Ra = param.gravity * param.beta * (param.Th - param.Tc) * param.Lx^3 / param.visc / param.alpha 


Tmonitor 	                = [0.01, param.Ly];	% monitor point
param.animationTimeInterval = 5;                     % Timestep interval for animation


% Solver controls
param.Mom_adv_scheme        = 'SOU'; % Advection scheme for momentum equations
param.Temp_adv_scheme       = 'SOU'; % Advection scheme for energy equation
% Available advection schemes:
% FOU  : First order upwind
% CDS  : Second order central (deferred correction)
% SOU  : Second order upwind (deferred correction)


param.Mom_time_scheme       = '3BT'; % Time scheme for momentum equation
param.Temp_time_scheme      = '3BT'; % Time scheme for energy equation
% Available time schems:
% FBT  : First order backwards in time
% 3BT  : Second order 3 level backwards in time
% CN   : Crank-Nicholson, second order (Energy equation only, with CDS only)
% FFT  : First order forwards in time (Energy equation only, with CDS only)

param.Inner_Mom_tol         = 1e-5;   % Residual tolerence on inner iterations for momentum solver
param.Inner_Mom_maxIter     = 500;    % Maximum number of inner iterations for momentum solver

param.Inner_Pres_tol        = 1e-5;  % Residual tolerence on inner iterations for pressure solver
param.Inner_Pres_maxIter    = 500;   % Maximum number of inner iterations for pressure solver

param.Inner_Temp_tol        = 1e-5; % Residual tolerence on inner iterations for temperature solver
param.Inner_Temp_maxIter    = 100;   % Maximum number of inner iterations for temperature solver

param.Outer_Pres_tol        = 1e-4;  % Residual tolerence on outer iterations for pressure
param.Outer_Mom_tol         = 1e-4;  % Residual tolerence on outer iterations for momentum
param.Outer_Temp_tol        = 1e-4;  % Residual tolerence on outer iterations for temperature
param.Outer_maxIter         = 2500;      % Maximum number of outer (SIMPLE) iterations

param.Pres_relax            = 0.2;    % Relaxation on pressure
param.Mom_relax             = 0.5;    % Relaxation on momentum
param.Temp_relax            = 1;     % Relaxation on temperature
 


% Call the solver function
[T, u, v, p, XX, YY] = SIMPLE_cavity( param );

% Get final solution at monitor point
dx = param.Lx / param.nx;
dy = param.Ly / param.ny;
Tmonitor = interp2( XX', YY', T', Tmonitor(1), Tmonitor(2) )
% fileID = fopen('Dataout.txt','w');
% fprintf(fileID,'%16.12e %16.12e %16.12e %16.12e e\n', [Tmonitor; dx ; dy; param.dt;]);
% fclose(fileID); 
  
  

