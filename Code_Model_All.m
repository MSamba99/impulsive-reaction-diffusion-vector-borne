%% Spreading speed of an impulsive reaction--diffusion system modelling vector-borne epidemics in a seasonal environment
%
%  This script reproduces the numerical results of the paper:
%    M. Sabbatino et al., "Spreading speed of an impulsive reaction--diffusion system modelling vector-borne epidemics in a seasonal environment".
%
%  It simulates:
%    1. the non-spatial SIS-SI and SIR-SI models (continuous and seasonal);
%    2. the spatial seasonal model, i.e. a reaction-diffusion system during the active season of length T, followed by an impulsive survival map at the beginning of each year;
%    3. the autonomous model without seasonality, for comparison and computes the theoretical spreading speed
%           c*=inf_{mu>0} ln( rho(B_mu) )/mu,   B_mu=P*expm((A + mu^2 D) T), comparing it with the numerically observed propagation speed.
%
%  Usage: 
%    choose Scenario_mod (1=sigmoid initial data, Figures of the main text; 2=Gaussian initial data, Supplementary Material) and run the script. 
%    Figures and a parameter log are saved in the folder SimFolder.
%
%  Authors: Michela Sabbatino
%  Date: November 2026


%% ------------------------------------------------Memory check------------------------------------------------

clear; clc; close all; clearvars;

if ispc
    [~, systemview]=memory;
    if systemview.PhysicalMemory.Available<2e9
        warning('Available RAM is below 2 GB.');
    end
end

fs=14; % font size for axes labels and tick labels
fs_leg=12; % font size for legend
lw_thin=0.6; % line width for intermediate iterations
lw_conv=1.5; % line width for converged trajectory
lw_one=1; 
ms=8; % marker size


%% ---------------------------------------------- Parameters description ---------------------------------------------
%  Time is measured in months, space in km (see Table 1 of the paper).
%  beta1  : transmission rate from infected vectors to susceptible hosts [month^-1]
%  beta2  : transmission rate from infected hosts to susceptible vectors [month^-1]
%  gamma1 : SIS-SI: removal rate of infected hosts [month^-1]
%           SIR-SI: recovery rate of infected hosts (recovery + death mu1) [month^-1]
%  mu1    : SIR-SI only: host birth/natural mortality rate [month^-1]
%  gamma2 : mortality (=recruitment) rate of vectors [month^-1]
%  p1, p2 : winter survival probability of infected hosts/vectors            
%  q      : SIR-SI only: winter survival probability of hosts                  
%  D1, D2 : diffusion coefficients of hosts/vectors [km^2 month^-1]
%  T_max  : length of the active season T [months]
%  I0, Y0 : maximum initial fraction of infected hosts/vectors              
%  S0     : SIR-SI only: initial fraction of susceptible hosts         


%% ------------------------------------------------Parameters------------------------------------------------------------------------
beta1=1.4; gamma1=1.2; mu1=0.3; p1=0.2; q=0.3; I0=0.03; S0=(1-I0); D1=10;
beta2=1.8; gamma2=0.6;          p2=0.3;        Y0=0.05;            D2=0.1;
T_max=4;

tol=norm([p1, p2], Inf)*1e-3; % convergence tolerance for the seasonal map F      
maxIter=100; % maximum iterations for fixed-point computation
T_continuous=15; % total simulation time
tol_season=1e-4;


%% ------------------------------------------------Simulation scenario------------------------------------------------------------------------
% Two scenarios are available:
% - 1 (A): sigmoid initial conditions, I_0(x)=I0/(1+exp((x-L/6)/0.5)) -> main text
% - 2 (B): Gaussian initial conditions centred at L/2 -> Supplementary Material

Scenario_mod=2;
switch Scenario_mod
    case 1; N_bar=50; L=1000; Nx=2100; % scenario A: sigmoid initial conditions
    case 2; N_bar=50; L=1700; Nx=2000; % scenario B: Gaussian initial conditions
end

dx=L/(Nx-1); % uniform spatial step size
x_mesh=linspace(0, L, Nx); % spatial grid

% Stability condition (CFL), To ensure numerical stability, we must satisfy the condition dt <=(dx^2)/(2max(D1, D2))
D_max=max(D1, D2); dt_stable=(dx^2)/(2*D_max); 
dt=dt_stable*0.5; % Time step size

Nt=ceil(T_max/dt); % number of time steps per season
dt=T_max/Nt; % adjusted time step (exact subdivision)
t_mesh=linspace(0, T_max, Nt); % time grid for each season

threshold_I=0.01; threshold_Y=0.01; % wave front detection threshold

switch Scenario_mod
    case 1; n_mod_black_line_I=10; n_mod_black_line_Y=10; n_mod_T=10; n_mod_dynamics_fixed=10; % scenario A  
    case 2; n_mod_black_line_I=10; n_mod_black_line_Y=10; n_mod_T=10; n_mod_dynamics_fixed=10; % scenario B
end


% ------------------------------------------------Initial conditions at season n=1------------------------------------------------
switch Scenario_mod
    case 1
        I_prev_0=I0./(1+exp((x_mesh-L/6)/0.5)); Y_prev_0=Y0./(1+exp((x_mesh-L/6)/0.5)); % scenario A SIS-SI
        I_prev_0_SIR=I0./(1+exp((x_mesh-L/6)/0.5)); S_prev_0_SIR=ones(size(I_prev_0_SIR))-I_prev_0_SIR; Y_prev_0_SIR=Y0./(1+exp((x_mesh-L/6)/0.5)); % scenario A SIR-SI
    case 2
        sigma=8; 
        I_prev_0=I0*exp(-((x_mesh-L/2).^2)/(2*sigma^2)); Y_prev_0=Y0*exp(-((x_mesh-L/2).^2)/(2*sigma^2)); % scenario B SIS-SI
        I_prev_0_SIR=I0*exp(-((x_mesh-L/2).^2)/(2*sigma^2)); S_prev_0_SIR=ones(size(I_prev_0_SIR))-I_prev_0_SIR; Y_prev_0_SIR=Y0*exp(-((x_mesh-L/2).^2)/(2*sigma^2)); % scenario B SIR-SI
end


%% ------------------------------------------------Output folder------------------------------------------------
switch Scenario_mod
    case 1; SimFolder='Scenario_A_Final';   
    case 2; SimFolder='Scenario_B_Final';
end

if ~exist(SimFolder, 'dir')
    mkdir(SimFolder);
end


%% ------------------------------------------------Parameter log------------------------------------------------
% All simulation parameters are saved to a text file for reproducibility.
Tab_File=fullfile(SimFolder, 'Tab_Result.txt'); diary(Tab_File);
fprintf('-----------------------------------------------------------------------------------\n');
Variable={'beta1'; 'gamma1'; 'p1'; 'I0'; 'D1'; 'beta2'; 'gamma2'; 'mu1'; 'p2'; 'Y0'; 'D2'; 'T_max'; 'maxIter'; 'T_continuous'; 'N_bar'; 'L'; 'Nx'; 'threshold_I'; 'threshold_Y'; 'n_mod_T'; 'n_mod_dynamics_fixed'; 'q'; 'S0'};
Value=[beta1; gamma1; p1; I0; D1; beta2; gamma2; mu1; p2; Y0; D2; T_max; maxIter; T_continuous; N_bar;  L; Nx; threshold_I; threshold_Y; n_mod_T; n_mod_dynamics_fixed; q; S0];   
ParamTable=table(Variable, Value);
disp(ParamTable);
fprintf('-----------------------------------------------------------------------------------\n');


%% ------------------------------------------------Conditions and stability analysis of the seasonal map F-----------------------------------------------
% F(I,Y)=P*exp(A*T)  (linearized at the disease-free equilibrium E_0)
% where
% A=[[-gamma1, beta1]; [beta2, -gamma2]]  
% P=diag(p1, p2)

P=diag([p1, p2]);
A=[-gamma1, beta1; beta2, -gamma2];
F_prime=P*expm(A*T_max); 

fprintf('--- Stability Analysis ---\n');
trace_F=trace(F_prime); fprintf('Trace F''(0, 0)=%.4f \n', trace_F); % trace of the matrix F'(0, 0) 
determinant_F=det(F_prime); fprintf('Determinant F''(0, 0)=%.4f \n', determinant_F); % determinant of the matrix F'(0, 0)
fprintf('Spectral radius rho(F''(0, 0))=%.4f \n', max(abs(eig(F_prime)))); % spectral radius calculation

% Analytical threshold condition for rho(F'(0,0))>1
Delta=4*beta1*beta2+(gamma2-gamma1)^2;
lambda1=-(gamma1+gamma2)/2+sqrt(Delta)/2; 
lambda2=-(gamma1+gamma2)/2-sqrt(Delta)/2;
Condition_rho=(p1-p2)*(gamma2-gamma1)*(exp(lambda1*T_max) - exp(lambda2*T_max)) + sqrt(Delta)*(p1+p2)*(exp(lambda1*T_max)+exp(lambda2*T_max)) - 2*sqrt(Delta)*p1*p2*exp(-(gamma1+gamma2)*T_max) - 2*sqrt(Delta);
if Condition_rho>eps
    fprintf('Analytical condition=%.4f --> rho(F''(0,0))>1: invasion occurs.\n', Condition_rho);
else
    fprintf('Analytical condition=%.4f --> rho(F''(0,0))<=1: disease-free equilibrium is stable.\n', Condition_rho);
end
fprintf('-----------------------------------------------------------------------------------\n');


%% ----------------------------------------------------------------Continuous model SIS-SI---------------------------------------------------
% The non-spatial SIS-SI system is integrated over [0, T_continuous] to verify convergence to the endemic equilibrium and validate parameters.
% ODE system:
%  dI/dt=beta1*(1-I)*Y - gamma1*I   (infected host)
%  dY/dt=beta2*(1-Y)*I - gamma2*Y   (infected vector)

% Solve the ODE system using ode45
[t_cont, sol_cont]=ode45(@(t, x) system_ode_SIS_SI(t, x, beta1, beta2, gamma1, gamma2), [0 T_continuous], [I0, Y0]);

% Endemic equilibrium 
I_hat=(beta1*beta2-gamma1*gamma2)/(beta2*(beta1+gamma1));
Y_hat=(beta1*beta2-gamma1*gamma2)/(beta1*(beta2+gamma2));

% Basic reproduction number (R_0) for the continuous system R0=beta1*beta2/(gamma1*gamma2)
R_0=sqrt(beta1*beta2/(gamma1*gamma2)); fprintf('Basic reproduction number R_0=%.4f\n', R_0);

% Stable Equilibrium 
I_eq_stable=0; Y_eq_stable=0;
if (R_0>1) 
    I_eq_stable=I_hat; 
    Y_eq_stable=Y_hat; 
end
fprintf('Stable equilibrium for continuous model: I=%.4f, Y=%.4f\n', I_eq_stable, Y_eq_stable);


% ----------------------------------------------------------------Figure: Continuous Model Dynamics SIS-SI----------------------------------------------------------------
y_max_SIS=max([max(sol_cont(:,1)), max(sol_cont(:,2)), I_eq_stable, Y_eq_stable])*1.15;

fig_continuous=figure('Name', 'Continuous Model Dynamics', 'Visible', 'off', 'Units', 'centimeters'); 
ax1=subplot(1,2,1); hold on; % host population plot
plot(t_cont, sol_cont(:, 1), 'b', 'LineWidth', lw_conv, 'DisplayName', 'Trajectory $I$');
yline(I_eq_stable, '--b', 'LineWidth', lw_one, 'DisplayName', '$\hat{I}$'); 
    title('Infected Host', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 
    xlabel('$t$ (months)', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$I$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, T_continuous, 0, y_max_SIS]); axis square; 
    set(ax1, 'FontSize', fs, 'TickLabelInterpreter', 'latex'); box on;
    legend('Interpreter', 'latex', 'FontSize', fs_leg, 'Location', 'southeast'); 
    
ax2=subplot(1,2,2); hold on; % vector population plot
plot(t_cont, sol_cont(:, 2), 'r', 'LineWidth', lw_conv, 'DisplayName', 'Trajectory $Y$');
yline(Y_eq_stable, '--r', 'LineWidth', lw_one, 'DisplayName', '$\hat{Y}$'); 
    title('Infected Vector', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 
    xlabel('$t$ (months)', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$Y$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, T_continuous, 0, y_max_SIS]); axis square; box on;
    set(ax2, 'FontSize', fs, 'TickLabelInterpreter', 'latex');
    legend('Interpreter', 'latex', 'FontSize', fs_leg, 'Location', 'southeast'); 
    
switch Scenario_mod
    case 1; file_Continuous_Model_Dynamics=fullfile(SimFolder, 'Continuous_Model_Dynamics_A.png'); exportgraphics(fig_continuous, file_Continuous_Model_Dynamics, 'Resolution', 200); drawnow; fprintf('Continuous_Model_Dynamics saved: %s\n\n', file_Continuous_Model_Dynamics); fprintf('-----------------------------------------------------------------------------------\n');
    case 2; file_Continuous_Model_Dynamics=fullfile(SimFolder, 'Continuous_Model_Dynamics_B.png'); exportgraphics(fig_continuous, file_Continuous_Model_Dynamics, 'Resolution', 200); drawnow; fprintf('Continuous_Model_Dynamics saved: %s\n\n', file_Continuous_Model_Dynamics); fprintf('-----------------------------------------------------------------------------------\n');
end


%% ----------------------------------------------------------------Continuous model SIR-SI---------------------------------------------------
% The non-spatial SIR-SI system is integrated over [0, T_continuous] to verify convergence to the endemic equilibrium and validate parameters.
% dS/dt=- beta1*S*Y + mu1*(1-S) (Host)
% dI/dt=beta1*S*Y - gamma1*I (Host)
% dY/dt=beta2*(1-Y)*I - gamma2*Y (Vector)

% Solve the ODE system using ode45
[t_cont_SIR, sol_cont_SIR]=ode45(@(t, x) system_ode_SIR_SI(t, x, beta1, beta2, gamma1, gamma2, mu1), [0 T_continuous], [S0, I0, Y0]);

% Endemic equilibrium 
I_star_SIR=(mu1/beta2)*(beta1*beta2-gamma1*gamma2)/(gamma1*(beta1+mu1));
S_star_SIR=1-(gamma1/mu1)*I_star_SIR;
Y_star_SIR=(beta2*I_star_SIR)/(beta2*I_star_SIR+gamma2);
R_star_SIR=1-S_star_SIR-I_star_SIR;

% Basic reproduction number (R_0) for the continuous system
R_0_SIR=sqrt(beta1*beta2/(gamma1*gamma2)); fprintf('Basic reproduction number SIR model R_0=%.4f\n', R_0_SIR);

% Stable Equilibrium 
S_eq_stable_SIR=1; I_eq_stable_SIR=0; R_eq_stable_SIR=0; Y_eq_stable_SIR=0;
if (R_0_SIR>1) 
    S_eq_stable_SIR=S_star_SIR; I_eq_stable_SIR=I_star_SIR; R_eq_stable_SIR=R_star_SIR; Y_eq_stable_SIR=Y_star_SIR; end
    fprintf('Stable equilibrium for continuous SIR model: S=%.4f, I=%.4f, R=%.4f, Y=%.4f\n', S_eq_stable_SIR, I_eq_stable_SIR, R_eq_stable_SIR, Y_eq_stable_SIR);


% ----------------------------------------------------------------Figure: Continuous Model Dynamics----------------------------------------------------------------
y_max_SIR=max([max(sol_cont_SIR(:,2)), max(sol_cont_SIR(:,3)), I_eq_stable_SIR, Y_eq_stable_SIR])*1.15;

fig_continuous_SIR=figure('Name', 'Continuous Model Dynamics SIR', 'Visible', 'off', 'Units', 'centimeters'); 
ax1=subplot(1,2,1); hold on; % host population plot
plot(t_cont_SIR, sol_cont_SIR(:, 2), 'b', 'LineWidth', lw_conv, 'DisplayName', 'Trajectory $I$');
yline(I_eq_stable_SIR, '--b', 'LineWidth', lw_one, 'DisplayName', '$\hat{I}*$ (Endemic Equilibrium)'); 
    title('Infected Host', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold');
    xlabel('$t$ (months)', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$I$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, T_continuous, 0, y_max_SIR]); axis square; box on;
    set(ax1, 'FontSize', fs, 'TickLabelInterpreter', 'latex'); 
    legend('Interpreter', 'latex', 'FontSize', fs_leg, 'Location', 'southeast');
    
ax2=subplot(1,2,2); hold on; % vector population plot
plot(t_cont_SIR, sol_cont_SIR(:, 3), 'r', 'LineWidth', lw_conv, 'DisplayName', 'Continuous Trajectory Y');
yline(Y_eq_stable_SIR, '--r', 'LineWidth', lw_one, 'DisplayName', '$\hat{Y}$ (Endemic Equilibrium)'); 
    title('Infected Vector', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 
    xlabel('$t$ (months)', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$Y$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, T_continuous, 0, y_max_SIR]); axis square; box on;
    set(ax2, 'FontSize', fs, 'TickLabelInterpreter', 'latex');
    legend('Interpreter', 'latex', 'FontSize', fs_leg, 'Location', 'southeast'); 

switch Scenario_mod
    case 1; file_Continuous_Model_Dynamics_SIR=fullfile(SimFolder, 'Continuous_Model_Dynamics_SIR_A.png'); exportgraphics(fig_continuous_SIR, file_Continuous_Model_Dynamics_SIR, 'Resolution', 200); drawnow; fprintf('Continuous_Model_Dynamics SIR saved: %s\n\n', file_Continuous_Model_Dynamics_SIR); fprintf('-----------------------------------------------------------------------------------\n');
    case 2; file_Continuous_Model_Dynamics_SIR=fullfile(SimFolder, 'Continuous_Model_Dynamics_SIR_B.png'); exportgraphics(fig_continuous_SIR, file_Continuous_Model_Dynamics_SIR, 'Resolution', 200); drawnow; fprintf('Continuous_Model_Dynamics SIR saved: %s\n\n', file_Continuous_Model_Dynamics_SIR); fprintf('-----------------------------------------------------------------------------------\n');
end



%% ------------------------------------------------Seasonal non-spatial model SIS-SI-----------------------------------------------
% Numerical integration of the non-spatial Reaction-Diffusion Model with impulsive survival initial condition
% dI/dt=beta1*(1-I)*Y - gamma1*I (Host)
% dY/dt=beta2*(1-Y)*I - gamma2*Y (Vector)
% I_n(0)=p1*I_{n-1}(T)
% Y_n(0)=p2*Y_{n-1}(T)

X_old=[I0, Y0];

fig_Fixed_Point=figure('Name', 'Seasonal Fixed Point Iteration', 'Visible', 'off', 'Units', 'centimeters'); %, 'Position', [0 0 18 8]);
ax1=subplot(1,2,1); hold on; % host population plot setup
plot(T_max, I_eq_stable, '*k', 'MarkerSize', ms, 'DisplayName', '$\hat{I}$ (Endemic Equilibrium)');
    xlabel('$t$ (months)',  'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$I$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, T_max, 0, y_max_SIS]); axis square; box on;
    set(ax1, 'FontSize', fs, 'TickLabelInterpreter', 'latex');
    title('Infected Host', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold');
    legend('Interpreter', 'latex', 'FontSize', fs_leg, 'Location', 'northeast'); 

ax2=subplot(1,2,2); hold on; % vector population plot setup
plot(T_max, Y_eq_stable, '*k', 'MarkerSize', 6, 'DisplayName', '$\hat{Y}$ (Endemic Equilibrium)');
    xlabel('$t$ (months)',  'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$Y$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, T_max, 0, y_max_SIS]); axis square; box on;
    set(ax2, 'FontSize', fs, 'TickLabelInterpreter', 'latex');
    title('Infected Vector', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 
    legend('Interpreter', 'latex', 'FontSize', fs_leg, 'Location', 'northeast'); 

N=0;
for iter=1:maxIter

    % Integrate the ODE system over one active season [0, T_max]
    [t_fixp, sol_fixp]=ode45(@(t, x) system_ode_SIS_SI(t, x, beta1, beta2, gamma1, gamma2), [0 T_max], X_old);
    X_T=sol_fixp(end, :)'; % state at the end of the season T 
    X_new=[p1 p2]'.*X_T; % apply seasonal pulse 
    
    % Check for convergence to the fixed point (periodic solution)
    if norm(X_new-X_old, inf)<tol
        N=iter-1;

        % Plot the converged periodic trajectory with a thicker line
        subplot(1,2,1); plot(t_fixp, sol_fixp(:, 1), 'b', 'LineWidth', lw_conv, 'HandleVisibility', 'off');
        subplot(1,2,2); plot(t_fixp, sol_fixp(:, 2), 'r', 'LineWidth', lw_conv, 'HandleVisibility', 'off');
        break;
        
    end
        
    % Plot intermediate iterations to visualize the convergence process
    subplot(1,2,1); hold on; plot(t_fixp, sol_fixp(:, 1), 'b', 'LineWidth', lw_thin, 'HandleVisibility', 'off');
    subplot(1,2,2); hold on; plot(t_fixp, sol_fixp(:, 2), 'r', 'LineWidth', lw_thin, 'HandleVisibility', 'off');

    X_old=X_new; % update for the next season
end

% Calculate the fixed point values at the beginning of the season (t=0)
I_fp=X_new(1); % I fixed point
Y_fp=X_new(2); % Y fixed point
fprintf('The approximated fixed point is: I_F=%.4f, Y_F=%.4f\n', I_fp, Y_fp); fprintf('Convergence reached in %d iterations.\n', N);


% ------------------------------------------------Figure: Seasonal Fixed Point Iteration------------------------------------------------
% % y_max_I=max(I_fp, I_eq_stable)*1.3;   % cut whitespace above
% % y_max_Y=max(Y_fp, Y_eq_stable)*1.3;

subplot(1,2,1); hold on;
plot(0, I_fp, '*', 'MarkerSize', ms, 'LineWidth', 2, 'Color', [0.85, 0.33, 0], 'DisplayName', 'Seasonal Fixed Point $I_F$');

subplot(1,2,2); hold on;
plot(0, Y_fp, '*', 'MarkerSize', ms, 'LineWidth', 2, 'Color', [0, 0.55, 0.75], 'DisplayName', 'Seasonal Fixed Point $Y_F$'); 

switch Scenario_mod
    case 1; file_Seasonal_Fixed_Point_Iteration=fullfile(SimFolder, 'Seasonal_Fixed_Point_Iteration_A.png'); exportgraphics(fig_Fixed_Point, file_Seasonal_Fixed_Point_Iteration, 'Resolution', 300); fprintf('Seasonal Fixed Point Iteration saved: %s\n\n', file_Seasonal_Fixed_Point_Iteration); fprintf('-----------------------------------------------------------------------------------\n');
    case 2; file_Seasonal_Fixed_Point_Iteration=fullfile(SimFolder, 'Seasonal_Fixed_Point_Iteration_B.png'); exportgraphics(fig_Fixed_Point, file_Seasonal_Fixed_Point_Iteration, 'Resolution', 300); fprintf('Seasonal Fixed Point Iteration saved: %s\n\n', file_Seasonal_Fixed_Point_Iteration); fprintf('-----------------------------------------------------------------------------------\n');
end

%% ------------------------------------------------Seasonal model SIR-SI-----------------------------------------------
% Numerical integration of the non-spatial Reaction-Diffusion Model with impulsive survival initial condition
% dS/dt=- beta1*S*Y + mu1*(1-S) (Host)
% dI/dt=beta1*S*Y - gamma1*I (Host)
% dY/dt=beta2*(1-Y)*I - gamma2*Y (Vector)
% S_n(0)=q*S_{n-1}(T) + 1-q
% I_n(0)=p1*I_{n-1}(T)
% Y_n(0)=p2*Y_{n-1}(T)

X_old_SIR=[S0, I0, Y0];

fig_Fixed_Point_SIR=figure('Name', 'Seasonal Fixed Point Iteration SIR', 'Visible', 'off', 'Units', 'centimeters'); 
ax1=subplot(1,2,1); hold on; % host population plot setup
plot(T_max, I_eq_stable_SIR, '*k', 'MarkerSize', ms, 'DisplayName', '$\hat{I}$ (Endemic Equilibrium)');
    xlabel('$t$ (months)',  'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$I$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, T_max, 0, y_max_SIR]); axis square; box on;
    set(ax1, 'FontSize', fs, 'TickLabelInterpreter', 'latex'); 
    title('Infected Host', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 
    legend('Interpreter', 'latex', 'FontSize', fs_leg, 'Location', 'northeast'); 

ax2=subplot(1,2,2); hold on; % vector population plot setup
plot(T_max, Y_eq_stable_SIR, '*k', 'MarkerSize', 6, 'DisplayName', '$\hat{Y}$ (Endemic Equilibrium)');
    xlabel('$t$ (months)',  'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$Y$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, T_max, 0, y_max_SIR]); axis square; box on;
    set(ax2, 'FontSize', fs, 'TickLabelInterpreter', 'latex'); 
    title('Infected Vector', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 
    legend('Interpreter', 'latex', 'FontSize', fs_leg, 'Location', 'northeast'); 

N_SIR=0;
for iter=1:maxIter

    % Solve the dynamics for the current season duration [0, T_max]
    [t_fixp_SIR, sol_fixp_SIR]=ode45(@(t, x) system_ode_SIR_SI(t, x, beta1, beta2, gamma1, gamma2, mu1), [0 T_max], X_old_SIR);
    X_T_SIR=sol_fixp_SIR(end, :)'; % State at the end of the season T 

    %X_new=[1-q*(1-X_T(1))+(q-p1)*X_T(2); p1*X_T(2); p2*X_T(3)];
    X_new_SIR=[q*X_T_SIR(1)+1-q; p1*X_T_SIR(2); p2*X_T_SIR(3)]; % apply seasonal pulse 

    % Check for convergence to the fixed point (periodic solution)
    if norm(X_new_SIR-X_old_SIR, inf)<tol
        N_SIR=iter-1;

        % Plot the final converged periodic trajectory with a thicker line
        subplot(1,2,1); plot(t_fixp_SIR, sol_fixp_SIR(:, 2), 'b', 'LineWidth', lw_conv, 'HandleVisibility', 'off');
        subplot(1,2,2); plot(t_fixp_SIR, sol_fixp_SIR(:, 3), 'r', 'LineWidth', lw_conv, 'HandleVisibility', 'off');
        break;
    end

    % Plot intermediate iterations to visualize the convergence process
    if mod(iter, 2)==0 
        subplot(1,2,1); hold on; plot(t_fixp_SIR, sol_fixp_SIR(:, 2), 'b', 'LineWidth', lw_thin, 'HandleVisibility', 'off');
        subplot(1,2,2); hold on; plot(t_fixp_SIR, sol_fixp_SIR(:, 3), 'r', 'LineWidth', lw_thin, 'HandleVisibility', 'off');
        %pause(1);
    end
    X_old_SIR=X_new_SIR; % Update for the next season
end

% Calculate the fixed point values at the beginning of the season (t=0)
I_fp_SIR=X_new_SIR(2); % I fixed point 
Y_fp_SIR=X_new_SIR(3); % Y fixed point 
fprintf('The approximated fixed point (SIR) is: I_F=%.4f, Y_F=%.4f\n', I_fp_SIR, Y_fp_SIR);   
fprintf('Convergence reached in %d iterations (SIR).\n', N_SIR);

% Comparison: continuous equilibrium vs. seasonal fixed point
subplot(1,2,1); hold on;
plot(0, I_fp_SIR, '*', 'MarkerSize', ms, 'LineWidth', 2, 'Color', [0.85, 0.33, 0], 'DisplayName', 'Seasonal Fixed Point $I_F$');

subplot(1,2,2); hold on;
plot(0, Y_fp_SIR, '*', 'MarkerSize', ms, 'LineWidth', 2, 'Color', [0, 0.55, 0.75], 'DisplayName', 'Seasonal Fixed Point $Y_F$'); 

switch Scenario_mod
    case 1; file_Seasonal_Fixed_Point_Iteration_SIR=fullfile(SimFolder, 'Seasonal_Fixed_Point_Iteration_SIR_A.png'); exportgraphics(fig_Fixed_Point_SIR, file_Seasonal_Fixed_Point_Iteration_SIR, 'Resolution', 300); fprintf('Seasonal Fixed Point Iteration saved SIR: %s\n\n', file_Seasonal_Fixed_Point_Iteration_SIR); fprintf('-----------------------------------------------------------------------------------\n');
    case 2; file_Seasonal_Fixed_Point_Iteration_SIR=fullfile(SimFolder, 'Seasonal_Fixed_Point_Iteration_SIR_B.png'); exportgraphics(fig_Fixed_Point_SIR, file_Seasonal_Fixed_Point_Iteration_SIR, 'Resolution', 300); fprintf('Seasonal Fixed Point Iteration saved SIR: %s\n\n', file_Seasonal_Fixed_Point_Iteration_SIR); fprintf('-----------------------------------------------------------------------------------\n');
end

%% ------------------------------------------------Spatial seasonal diffusion model-----------------------------------------------
%  Seasonal SIS-SI model with jump conditions
%   I_t=D1*I_xx + beta1*(1 - I)*Y - gamma1*I (Host)
%   Y_t=D2*Y_xx + beta2*(1 - Y)*I - gamma2*Y (Vector)
%   I_{n+1}(0)=p1*I_n(T)
%   Y_{n+1}(0)=p2*Y_n(T)

%  Seasonal SIR-SI model with jump conditions
%   S_t=D1*S_xx - beta1*S*Y + mu1*(1-S) (Host)
%   I_t=D1*I_xx + beta1*S*Y - gamma1*I (Host)
%   Y_t=D2*Y_xx + beta2*(1-Y)*I - gamma2*Y (Vector)
%   S_{n+1}(0,x)=q*S_n(T,x) + 1 - q
%   I_{n+1}(0)=p1*I_n(T)
%   Y_{n+1}(0)=p2*Y_n(T)

fig_Spatial_T_comp_SIS_Aut=figure('Name', 'Seasonal Spatial Evolution at time t=0 (Comparison SIS-Autonomous)', 'Visible', 'off'); hold on; 
    ax1=subplot(1, 2, 1);
    xlabel('$x$', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$I$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, L, 0, 0.6]); axis square; box on;
    set(ax1, 'FontSize', fs, 'TickLabelInterpreter', 'latex'); 
    title('Infected Host', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 

    ax2=subplot(1, 2, 2); 
    xlabel('$x$', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$Y$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, L, 0, 0.6]); axis square; box on;
    set(ax2, 'FontSize', fs, 'TickLabelInterpreter', 'latex');
    title('Infected Vector', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 


fig_Spatial_T_comp_SIS_SIR=figure('Name', 'Seasonal Spatial Evolution at time t=0 (Comparison SIS-SIR)', 'Visible', 'off');  
    % sgtitle('Seasonal Spatial Profiles at t=0', 'FontWeight', 'bold');
    ax1=subplot(1, 2, 1); 
    xlabel('$x$', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$I$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, L, 0, 0.15]); axis square; box on;
    set(ax1, 'FontSize', fs, 'TickLabelInterpreter', 'latex'); 
    title('Infected Host', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold');

    ax2=subplot(1, 2, 2); 
    xlabel('$x$', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$Y$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, L, 0, 0.15]); axis square; box on;
    set(ax2, 'FontSize', fs, 'TickLabelInterpreter', 'latex');
    title('Infected Vector', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 
    
% Memory allocation and state initialization        
I_old_aut=I_prev_0(:); Y_old_aut=Y_prev_0(:);
I_old_model_SIS=I_prev_0(:); Y_old_model_SIS=Y_prev_0(:);
S_old_model_SIR=S_prev_0_SIR(:); I_old_model_SIR=I_prev_0(:); Y_old_model_SIR=Y_prev_0(:);

x_speed_I_aut=zeros(1, N_bar); x_speed_Y_aut=zeros(1, N_bar);
x_speed_I_model_SIS=zeros(1, N_bar); x_speed_Y_model_SIS=zeros(1, N_bar);
x_speed_I_model_SIR=zeros(1, N_bar); x_speed_Y_model_SIR=zeros(1, N_bar);

I_full_history_aut=zeros(N_bar*Nt, Nx); Y_full_history_aut=zeros(N_bar*Nt, Nx);
I_full_history_model_SIS=zeros(N_bar*Nt, Nx); Y_full_history_model_SIS=zeros(N_bar*Nt, Nx);
S_full_history_model_SIR=zeros(N_bar*Nt, Nx); I_full_history_model_SIR=zeros(N_bar*Nt, Nx); Y_full_history_model_SIR=zeros(N_bar*Nt, Nx);

% Main comparative loop
for season=1:N_bar
    % Apply seasonal impulse ONLY to the impulsive model
    if season>1 
        I_old_model_SIS=p1*I_old_model_SIS; Y_old_model_SIS=p2*Y_old_model_SIS;
        S_old_model_SIR=q*S_old_model_SIR+1-q; I_old_model_SIR=p1*I_old_model_SIR; Y_old_model_SIR=p2*Y_old_model_SIR;
    end
    fprintf('\nSimulating Season %d\n', season);
    
    % Plot profiles at t=0 for selected seasons
    if mod(season, n_mod_dynamics_fixed)==0 || season==1
        set(0, 'CurrentFigure', fig_Spatial_T_comp_SIS_Aut);
        subplot(1, 2, 1); hold on;
        plot(x_mesh, I_old_model_SIS, 'Color', 'b', 'LineWidth', lw_one, 'HandleVisibility', 'off');
        yline(I_fp, '--', 'Color', [0.85, 0.33, 0], 'LineWidth', 2.5*lw_one, 'HandleVisibility', 'off');  
        plot(x_mesh, I_old_aut, '--', 'Color', [0.5, 0.5, 0.5], 'LineWidth', lw_one, 'HandleVisibility', 'off');  

        subplot(1, 2, 2); hold on;
        plot(x_mesh, Y_old_model_SIS, 'Color', 'r', 'LineWidth', lw_one, 'HandleVisibility', 'off');
        yline(Y_fp, '--', 'Color', [0, 0.55, 0.75], 'LineWidth', 2.5*lw_one, 'HandleVisibility', 'off');
        plot(x_mesh, Y_old_aut, '--', 'Color', [0.5, 0.5, 0.5], 'LineWidth', lw_one, 'HandleVisibility', 'off');

        set(0, 'CurrentFigure', fig_Spatial_T_comp_SIS_SIR);
        subplot(1, 2, 1); hold on;
        plot(x_mesh, I_old_model_SIR, 'Color', 'b', 'LineWidth', lw_one, 'HandleVisibility', 'off');
        yline(I_fp_SIR, '--', 'Color', [0.85, 0.33, 0], 'LineWidth', 2.5*lw_one, 'HandleVisibility', 'off');
        plot(x_mesh, I_old_model_SIS, '--', 'Color', [0.5, 0.5, 0.5], 'LineWidth', lw_one, 'HandleVisibility', 'off');  

        subplot(1, 2, 2); hold on;
        plot(x_mesh, Y_old_model_SIR, 'Color', 'r', 'LineWidth', lw_one, 'HandleVisibility', 'off');
        yline(Y_fp_SIR, '--', 'Color', [0, 0.55, 0.75], 'LineWidth', 2.5*lw_one, 'HandleVisibility', 'off');
        plot(x_mesh, Y_old_model_SIS, '--', 'Color', [0.5, 0.5, 0.5], 'LineWidth', lw_one, 'HandleVisibility', 'off');
    end

    I_new_aut=zeros(size(I_old_aut)); Y_new_aut=zeros(size(Y_old_aut));
    I_season_aut=zeros(Nt, Nx); Y_season_aut=zeros(Nt, Nx);

    I_new_model_SIS=zeros(size(I_old_model_SIS)); Y_new_model_SIS=zeros(size(Y_old_model_SIS));
    I_season_model_SIS=zeros(Nt, Nx); Y_season_model_SIS=zeros(Nt, Nx);
    
    S_new_model_SIR=zeros(size(S_old_model_SIR)); I_new_model_SIR=zeros(size(I_old_model_SIR)); Y_new_model_SIR=zeros(size(Y_old_model_SIR));
    S_season_model_SIR=zeros(Nt, Nx); I_season_model_SIR=zeros(Nt, Nx); Y_season_model_SIR=zeros(Nt, Nx);

    store_idx=0;
    % Time stepping loop
    for k=1:Nt % Time Stepping Loop
        [I_new_aut, Y_new_aut]=system_PDE(beta1, beta2, gamma1, gamma2, D1, D2, I_old_aut, Y_old_aut, dx, dt); 
        [I_new_model_SIS, Y_new_model_SIS]=system_PDE(beta1, beta2, gamma1, gamma2, D1, D2, I_old_model_SIS, Y_old_model_SIS, dx, dt);
        [S_new_model_SIR, I_new_model_SIR, Y_new_model_SIR]=system_PDE_SIR(beta1, beta2, gamma1, gamma2, mu1, D1, D2, S_old_model_SIR, I_old_model_SIR, Y_old_model_SIR, dx, dt);
        
        I_old_aut=I_new_aut; Y_old_aut=Y_new_aut;
        I_old_model_SIS=I_new_model_SIS; Y_old_model_SIS=Y_new_model_SIS;
        S_old_model_SIR=S_new_model_SIR; I_old_model_SIR=I_new_model_SIR; Y_old_model_SIR=Y_new_model_SIR;

        I_season_aut(k, :)=I_new_aut';
        Y_season_aut(k, :)=Y_new_aut';
    
        I_season_model_SIS(k, :)=I_new_model_SIS';
        Y_season_model_SIS(k, :)=Y_new_model_SIS';
    
        S_season_model_SIR(k, :)=S_new_model_SIR';
        I_season_model_SIR(k, :)=I_new_model_SIR';
        Y_season_model_SIR(k, :)=Y_new_model_SIR';
    end

    % Store entire season history
    idx_start=(season-1)*Nt+1; idx_end=season*Nt;
    I_full_history_aut(idx_start:idx_end, :)=I_season_aut; Y_full_history_aut(idx_start:idx_end, :)=Y_season_aut;
    I_full_history_model_SIS(idx_start:idx_end, :)=I_season_model_SIS; Y_full_history_model_SIS(idx_start:idx_end, :)=Y_season_model_SIS;
    S_full_history_model_SIR(idx_start:idx_end, :)=S_season_model_SIR; I_full_history_model_SIR(idx_start:idx_end, :)=I_season_model_SIR; Y_full_history_model_SIR(idx_start:idx_end, :)=Y_season_model_SIR;

    x_speed_I_aut(season)=track_front(I_new_aut, x_mesh, threshold_I);
    x_speed_Y_aut(season)=track_front(Y_new_aut, x_mesh, threshold_Y);
    x_speed_I_model_SIS(season)=track_front(I_new_model_SIS, x_mesh, threshold_I);
    x_speed_Y_model_SIS(season)=track_front(Y_new_model_SIS, x_mesh, threshold_Y);
    x_speed_I_model_SIR(season)=track_front(I_new_model_SIR, x_mesh, threshold_I);
    x_speed_Y_model_SIR(season)=track_front(Y_new_model_SIR, x_mesh, threshold_Y);
end

switch Scenario_mod
    case 1; file_Seasonal_Spatial_Evolution_T_comp_SIS=fullfile(SimFolder, 'Seasonal_Spatial_Evolution_T_comp_SIS_A.png'); exportgraphics(fig_Spatial_T_comp_SIS_Aut, file_Seasonal_Spatial_Evolution_T_comp_SIS, 'Resolution', 300); drawnow; fprintf('Seasonal Spatial Evolution at time t=0 SIS saved: %s\n', file_Seasonal_Spatial_Evolution_T_comp_SIS);
    case 2; file_Seasonal_Spatial_Evolution_T_comp_SIS=fullfile(SimFolder, 'Seasonal_Spatial_Evolution_T_comp_SIS_B.png'); exportgraphics(fig_Spatial_T_comp_SIS_Aut, file_Seasonal_Spatial_Evolution_T_comp_SIS, 'Resolution', 300); drawnow; fprintf('Seasonal Spatial Evolution at time t=0 SIS saved: %s\n', file_Seasonal_Spatial_Evolution_T_comp_SIS);
end

switch Scenario_mod
    case 1; file_Seasonal_Spatial_Evolution_T_comp_SIR=fullfile(SimFolder, 'Seasonal_Spatial_Evolution_T_comp_SIR_A.png'); exportgraphics(fig_Spatial_T_comp_SIS_SIR, file_Seasonal_Spatial_Evolution_T_comp_SIR, 'Resolution', 300); drawnow; fprintf('Seasonal Spatial Evolution at time t=0 SIR saved: %s\n', file_Seasonal_Spatial_Evolution_T_comp_SIR);
    case 2; file_Seasonal_Spatial_Evolution_T_comp_SIR=fullfile(SimFolder, 'Seasonal_Spatial_Evolution_T_comp_SIR_B.png'); exportgraphics(fig_Spatial_T_comp_SIS_SIR, file_Seasonal_Spatial_Evolution_T_comp_SIR, 'Resolution', 300); drawnow; fprintf('Seasonal Spatial Evolution at time t=0 SIR saved: %s\n', file_Seasonal_Spatial_Evolution_T_comp_SIR);
end

%% ------------------------------------------------Figures-----------------------------------------------
% Define limits for plotting based on fixed points
lim_y_I=I_fp+0.05; lim_y_Y=Y_fp+0.05;
lim_y=max(lim_y_I, lim_y_Y);

lim_y_I_SIR=I_fp_SIR+0.05; lim_y_Y_SIR=Y_fp_SIR+0.05;
lim_y_SIR=max(lim_y_I_SIR, lim_y_Y_SIR);

% Spatial distribution of initial conditions I_0(x) and Y_0(x)
y_max_IC=max(max(I_prev_0), max(Y_prev_0)) * 1.15;

fig_initial_condition=figure('Name', 'Initial Conditions-Spatial Distribution', 'Visible', 'off', 'Units', 'centimeters');

ax1=subplot(1, 2, 1); hold on; % Time-spatial evolution for host
plot(x_mesh, I_prev_0, 'b', 'LineWidth', lw_conv, 'HandleVisibility', 'off');
    xlabel('$x$', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$I_0(x)$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, L, 0, 0.1]); axis square; box on;
    set(ax1, 'FontSize', fs, 'TickLabelInterpreter', 'latex'); 
    title('Initial Infected Host', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 

ax2=subplot(1, 2, 2); hold on; % Time-spatial evolution for vector
plot(x_mesh, Y_prev_0, 'r', 'LineWidth', lw_conv);
    xlabel('$x$', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$Y_0(x)$', 'Interpreter', 'latex', 'FontSize', fs);
    axis([0, L, 0, 0.1]); axis square; box on;
    set(ax2, 'FontSize', fs, 'TickLabelInterpreter', 'latex'); 
    title('Initial Infected Vector', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold');

switch Scenario_mod
    case 1; file_Initial_Conditions=fullfile(SimFolder, 'Initial_Conditions_A.png'); exportgraphics(fig_initial_condition, file_Initial_Conditions, 'Resolution', 300); fprintf('file_Initial Conditions saved: %s\n', file_Initial_Conditions);
    case 2; file_Initial_Conditions=fullfile(SimFolder, 'Initial_Conditions_B.png'); exportgraphics(fig_initial_condition, file_Initial_Conditions, 'Resolution', 300); fprintf('file_Initial Conditions saved: %s\n', file_Initial_Conditions);
end


%% Seasonal Time-Spatial Evolution
t_full=linspace(0, N_bar, N_bar*Nt);
skip_t=5; skip_x=2;

% Plot time-spatial evolution for host
fig_tx_I=figure('Name', 'Seasonal Time-Spatial Evolution for Infected Host', 'Visible', 'off', 'Units', 'centimeters'); hold on;
    xlabel('Time (years)', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$x$', 'Interpreter', 'latex', 'FontSize', fs);
    box on; colormap(jet); colorbar; axis square;
    set(ax1, 'FontSize', fs, 'TickLabelInterpreter', 'latex'); 
    title('Infected Host I(t, x)', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 

set(0, 'CurrentFigure', fig_tx_I); 
imagesc(t_full(1:skip_t:end), x_mesh(1:skip_x:end), I_full_history_model_SIS(1:skip_t:end, 1:skip_x:end)');
    axis([0, N_bar, 0, L]); clim([0 lim_y]); axis xy; 
    hold on;
    % for s=n_mod_black_line_I:n_mod_black_line_I:N_bar
    %     line([s, s], [0, L], [10, 10], 'Color', 'k', 'LineWidth', lw_conv);
    % end
    hold off;

switch Scenario_mod
    case 1; file_Seasonal_Time_Spatial_Evolution_Host=fullfile(SimFolder, 'Seasonal_Time_Spatial_Evolution_Host_A.png'); exportgraphics(fig_tx_I, file_Seasonal_Time_Spatial_Evolution_Host, 'Resolution', 150); drawnow; fprintf('Seasonal Time-Spatial Evolution for Host Population saved: %s\n', file_Seasonal_Time_Spatial_Evolution_Host);
    case 2; file_Seasonal_Time_Spatial_Evolution_Host=fullfile(SimFolder, 'Seasonal_Time_Spatial_Evolution_Host_B.png'); exportgraphics(fig_tx_I, file_Seasonal_Time_Spatial_Evolution_Host, 'Resolution', 150); drawnow; fprintf('Seasonal Time-Spatial Evolution for Host Population saved: %s\n', file_Seasonal_Time_Spatial_Evolution_Host);
end

% Plot time-spatial evolution for vector
fig_tx_Y=figure('Name', 'Seasonal Time-Spatial Evolution for Infected Vector', 'Visible', 'off', 'Units', 'centimeters'); hold on;
    xlabel('Time (years)', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$x$', 'Interpreter', 'latex', 'FontSize', fs);
    box on; colormap(jet); colorbar; axis square;
    set(ax2, 'FontSize', fs, 'TickLabelInterpreter', 'latex'); 
    title('Infected Vector Y(t, x)', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 

set(0, 'CurrentFigure', fig_tx_Y); 
imagesc(t_full(1:skip_t:end), x_mesh(1:skip_x:end), Y_full_history_model_SIS(1:skip_t:end, 1:skip_x:end)');
    axis([0, N_bar, 0, L]); clim([0 lim_y]); hold on; axis xy;
    % % for s=n_mod_black_line_Y:n_mod_black_line_Y:N_bar
    % %     line([s, s], [0, L], [10, 10], 'Color', 'k', 'LineWidth', lw_conv);
    % % end
    hold off;

switch Scenario_mod
    case 1; file_Seasonal_Time_Spatial_Evolution_Vector=fullfile(SimFolder, 'Seasonal_Time_Spatial_Evolution_Vector_A.png'); exportgraphics(fig_tx_Y, file_Seasonal_Time_Spatial_Evolution_Vector, 'Resolution', 300); drawnow; fprintf('Seasonal Time-Spatial Evolution for Vector Population saved: %s\n', file_Seasonal_Time_Spatial_Evolution_Vector);
    case 2; file_Seasonal_Time_Spatial_Evolution_Vector=fullfile(SimFolder, 'Seasonal_Time_Spatial_Evolution_Vector_B.png'); exportgraphics(fig_tx_Y, file_Seasonal_Time_Spatial_Evolution_Vector, 'Resolution', 300); drawnow; fprintf('Seasonal Time-Spatial Evolution for Vector Population saved: %s\n', file_Seasonal_Time_Spatial_Evolution_Vector);
end

% Plot time-spatial evolution for host SIR
fig_tx_I_SIR=figure('Name', 'Seasonal Time-Spatial Evolution for Infected Host SIR', 'Visible', 'off', 'Units', 'centimeters'); hold on;
    xlabel('Time (years)', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$x$', 'Interpreter', 'latex', 'FontSize', fs);
    box on; colormap(jet); colorbar; axis square;
    set(ax1, 'FontSize', fs, 'TickLabelInterpreter', 'latex'); 
    title('Infected Host I(t, x)', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 

set(0, 'CurrentFigure', fig_tx_I_SIR); 
imagesc(t_full(1:skip_t:end), x_mesh(1:skip_x:end), I_full_history_model_SIR(1:skip_t:end, 1:skip_x:end)');
    axis([0, N_bar, 0, L]); clim([0 lim_y_SIR]); axis xy; 
    hold on;
    % % for s=n_mod_black_line_I:n_mod_black_line_I:N_bar
    % %     line([s, s], [0, L], [10, 10], 'Color', 'k', 'LineWidth', lw_conv);
    % % end
    hold off;

switch Scenario_mod
    case 1; file_Seasonal_Time_Spatial_Evolution_Host_SIR=fullfile(SimFolder, 'Seasonal_Time_Spatial_Evolution_Host_SIR_A.png'); exportgraphics(fig_tx_I_SIR, file_Seasonal_Time_Spatial_Evolution_Host_SIR, 'Resolution', 300); drawnow; fprintf('Seasonal Time-Spatial Evolution for Host Population SIR saved: %s\n', file_Seasonal_Time_Spatial_Evolution_Host_SIR);
    case 2; file_Seasonal_Time_Spatial_Evolution_Host_SIR=fullfile(SimFolder, 'Seasonal_Time_Spatial_Evolution_Host_SIR_B.png'); exportgraphics(fig_tx_I_SIR, file_Seasonal_Time_Spatial_Evolution_Host_SIR, 'Resolution', 300); drawnow; fprintf('Seasonal Time-Spatial Evolution for Host Population SIR saved: %s\n', file_Seasonal_Time_Spatial_Evolution_Host_SIR);
end

% Plot time-spatial evolution for vector SIR
fig_tx_Y_SIR=figure('Name', 'Seasonal Time-Spatial Evolution for Infected Vector SIR', 'Visible', 'off', 'Units', 'centimeters'); hold on;
    xlabel('Time (years)', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$x$', 'Interpreter', 'latex', 'FontSize', fs);
    box on; colormap(jet); colorbar; axis square;
    set(ax2, 'FontSize', fs, 'TickLabelInterpreter', 'latex'); 
    title('Infected Vector Y(t, x)', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 

set(0, 'CurrentFigure', fig_tx_Y_SIR); 
imagesc(t_full(1:skip_t:end), x_mesh(1:skip_x:end), Y_full_history_model_SIR(1:skip_t:end, 1:skip_x:end)');
    axis([0, N_bar, 0, L]); clim([0 lim_y_SIR]); hold on; axis xy;
    % % for s=n_mod_black_line_Y:n_mod_black_line_Y:N_bar
    % %     line([s, s], [0, L], [10, 10], 'Color', 'k', 'LineWidth', lw_conv);
    % % end
    hold off;

switch Scenario_mod
    case 1; file_Seasonal_Time_Spatial_Evolution_Vector_SIR=fullfile(SimFolder, 'Seasonal_Time_Spatial_Evolution_Vector_SIR_A.png'); exportgraphics(fig_tx_Y_SIR, file_Seasonal_Time_Spatial_Evolution_Vector_SIR, 'Resolution', 150); drawnow; fprintf('Seasonal Time-Spatial Evolution for Vector Population SIR saved: %s\n', file_Seasonal_Time_Spatial_Evolution_Vector_SIR);
    case 2; file_Seasonal_Time_Spatial_Evolution_Vector_SIR=fullfile(SimFolder, 'Seasonal_Time_Spatial_Evolution_Vector_SIR_B.png'); exportgraphics(fig_tx_Y_SIR, file_Seasonal_Time_Spatial_Evolution_Vector_SIR, 'Resolution', 150); drawnow; fprintf('Seasonal Time-Spatial Evolution for Vector Population SIR saved: %s\n', file_Seasonal_Time_Spatial_Evolution_Vector_SIR);
end

%% ------------------------------------------------Calculation of propagation speed c*-----------------------------------------------
mu_start=0.001; 
mu_end=2; 

% Define the objective function for wave speed c(mu)
c_mu=@(mu) min_function(mu, p1, p2, D1, D2, gamma1, gamma2, beta1, beta2, T_max);

options=optimset('Display', 'iter', 'TolX', 1e-8); 
[mu_min, c_star]=fminbnd(c_mu, mu_start, mu_end, options); % perform numerical minimization

N_mu_points=100;
mu_vals=linspace(mu_start, mu_end, N_mu_points); y_vals=zeros(size(mu_vals));
for i=1:N_mu_points
    y_vals(i)=c_mu(mu_vals(i));
end

if mu_min<mu_start+0.01 || mu_min>mu_end-0.01
    warning('Optimal mu_min=%.4f is close to the boundary! Consider expanding the interval [mu_start, mu_end].', mu_min);
end

% NOTE: no theoretical spreading speed is available for the SIR-SI model;
% this function only evaluates the SIS-SI formula, for comparison.
c_mu_SIR=@(mu) min_function_SIR(mu, p1, p2, D1, D2, gamma1, gamma2, beta1, beta2, mu1, q, T_max); 
[mu_min_SIR, c_star_SIR]=fminbnd(c_mu_SIR, mu_start, mu_end, options);
mu_vals_SIR=linspace(mu_start, mu_end, N_mu_points); y_vals_SIR=zeros(size(mu_vals_SIR));
for i=1:N_mu_points
    y_vals_SIR(i)=c_mu_SIR(mu_vals_SIR(i));
end

if mu_min_SIR<mu_start+0.01 || mu_min_SIR>mu_end-0.01
    warning('Optimal mu_min_SIR=%.4f is close to the boundary! Consider expanding [mu_start, mu_end].', mu_min_SIR);
end



%%  ------------------------------------------------Propagation speed (comparison)------------------------------------------------ 
% PROPAGATION SPEED COMPARISON (IMPULSIVE VS. AUTONOMOUS MODEL)
% Compute numerical propagation speeds per season
diff_speed_I_aut=diff(x_speed_I_aut)/T_max; diff_speed_Y_aut=diff(x_speed_Y_aut)/T_max; 
diff_speed_I_aut=diff_speed_I_aut(diff_speed_I_aut>0 & ~isnan(diff_speed_I_aut));
diff_speed_Y_aut=diff_speed_Y_aut(diff_speed_Y_aut>0 & ~isnan(diff_speed_Y_aut));

diff_speed_I_model_SIS=diff(x_speed_I_model_SIS)/T_max; diff_speed_Y_model_SIS=diff(x_speed_Y_model_SIS)/T_max; 
diff_speed_I_model_SIR=diff(x_speed_I_model_SIR)/T_max; diff_speed_Y_model_SIR=diff(x_speed_Y_model_SIR)/T_max; 

time_axis_aut=(1:length(diff_speed_I_aut)); 
time_axis_model_SIS=(1:length(diff_speed_I_model_SIS)); 
time_axis_model_SIR=(1:length(diff_speed_I_model_SIR)); 

fig_speed_season_comp=figure('Name', 'Speed Season comp', 'Visible', 'off', 'Units', 'centimeters'); hold on;

% SIS-SI
plot(time_axis_model_SIS, diff_speed_I_model_SIS, '-',  'Color', [0.49, 0.18, 0.56],  'LineWidth', lw_conv, 'DisplayName', 'Host $I$ (SIS-SI)');
plot(time_axis_model_SIS, diff_speed_Y_model_SIS, '--',  'Color', [0.93, 0.69, 0.13],'LineWidth', lw_conv, 'DisplayName', 'Vector $Y$ (SIS-SI)');

% SIR-SI
%plot(time_axis_model_SIR, diff_speed_I_model_SIR, '-', 'Color', [0, 0.20, 0.40],  'LineWidth', lw_conv, 'DisplayName', 'Host I (SIR-SI)');
%plot(time_axis_model_SIR, diff_speed_Y_model_SIR, '--', 'Color', [0.55, 0, 0],     'LineWidth', lw_conv, 'DisplayName', 'Vector Y (SIR-SI)');

% Autonomous
plot(time_axis_aut, diff_speed_I_aut, '-', 'Color', 'b', 'LineWidth', lw_conv, 'DisplayName', 'Host $I$ (Autonomous)');
plot(time_axis_aut, diff_speed_Y_aut, '--', 'Color', [0.85, 0.33, 0.10], 'LineWidth', lw_conv, 'DisplayName', 'Vector $Y$ (Autonomous)');

% Theoretical speeds
yline(c_star,     '--', 'Color', [0.47, 0.67, 0.19], 'LineWidth', lw_conv, 'DisplayName', 'c^*');
%yline(c_star_SIR, '--', 'Color', [0.30, 0.30, 0.30], 'LineWidth', lw_conv, 'DisplayName', 'c^* (SIR-SI, theoretical)');
    xlabel('Time (years)', 'Interpreter', 'latex', 'FontSize', fs);
    ylabel('$c^*$', 'Interpreter', 'latex', 'FontSize', fs);
    box on; colormap(jet); axis square; ylim([1.8, 4]);
    set(ax2, 'FontSize', fs, 'TickLabelInterpreter', 'latex'); 
    title('Estimated $c^*$ Seasonal Model', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'bold'); 
    legend('Interpreter', 'latex', 'FontSize', fs_leg, 'Location', 'southeast');

switch Scenario_mod
    case 1; file_Speed_Season_comp=fullfile(SimFolder, 'Speed_Season_comp_A.png'); exportgraphics(fig_speed_season_comp, file_Speed_Season_comp, 'Resolution', 200); fprintf('Speed Season saved: %s\n', file_Speed_Season_comp);
    case 2; file_Speed_Season_comp=fullfile(SimFolder, 'Speed_Season_comp_B.png'); exportgraphics(fig_speed_season_comp, file_Speed_Season_comp, 'Resolution', 200); fprintf('Speed Season saved: %s\n', file_Speed_Season_comp);
end

%% ------------------------------------------------Comparative result table------------------------------------------------
% Errors for Autonomous Model
abs_err_I_aut=abs(c_star-diff_speed_I_aut(end));
abs_err_Y_aut=abs(c_star-diff_speed_Y_aut(end));
rel_err_I_aut=(abs_err_I_aut/c_star)*100;
rel_err_Y_aut=(abs_err_Y_aut/c_star)*100;

% Errors for Impulsive Model
abs_err_I_model_SIS=abs(c_star-diff_speed_I_model_SIS(end));
abs_err_Y_model_SIS=abs(c_star-diff_speed_Y_model_SIS(end));
rel_err_I_model_SIS=(abs_err_I_model_SIS/c_star)*100;
rel_err_Y_model_SIS=(abs_err_Y_model_SIS/c_star)*100;

% Errors for Impulsive Model SIR
abs_err_I_model_SIR=abs(c_star_SIR-diff_speed_I_model_SIR(end));
abs_err_Y_model_SIR=abs(c_star_SIR-diff_speed_Y_model_SIR(end));
rel_err_I_model_SIR=(abs_err_I_model_SIR/c_star_SIR)*100;
rel_err_Y_model_SIR=(abs_err_Y_model_SIR/c_star_SIR)*100;


% Print Comparative Summary Table to Console
fprintf('\n========================================================================================================================================\n');
fprintf('                                                      WAVE SPEED COMPARISON SUMMARY                                                       \n');
fprintf('==========================================================================================================================================\n');
fprintf('Total Simulated Seasons (N_bar): %d\n', N_bar);
fprintf('------------------------------------------------------------------------------------------------------------------------------------------\n');
fprintf('%-30s | %-15s | %-15s | %-15s | %-15s| %-15s | %-15s\n', 'Metric / Model', 'Host (I) Imp', 'Vector (Y) Imp', 'Host (I) Aut', 'Vector (Y) Aut', 'Host (I) SIR', 'Vector (Y) SIR');
fprintf('------------------------------------------------------------------------------------------------------------------------------------------\n');
fprintf('%-30s | %-15.4f | %-15.4f | %-15.4f | %-15.4f| %-15.4f | %-15.4f\n', 'Analytical c*', c_star, c_star, c_star, c_star, c_star_SIR, c_star_SIR);
fprintf('%-30s | %-15.4f | %-15.4f | %-15.4f | %-15.4f| %-15.4f | %-15.4f\n', 'Numerical c* (Final Season)', diff_speed_I_model_SIS(end), diff_speed_Y_model_SIS(end), diff_speed_I_aut(end), diff_speed_Y_aut(end), diff_speed_I_model_SIR(end), diff_speed_Y_model_SIR(end));
fprintf('------------------------------------------------------------------------------------------------------------------------------------------\n');
fprintf('%-30s | %-15.4e | %-15.4e | %-15.4e | %-15.4e| %-15.4e | %-15.4e\n', 'Absolute Error |c* - c_num|', abs_err_I_model_SIS, abs_err_Y_model_SIS, abs_err_I_aut, abs_err_Y_aut, abs_err_I_model_SIR, abs_err_Y_model_SIR);
fprintf('%-30s | %-14.2f%% | %-14.2f%% | %-14.2f%% | %-14.2f | %-14.2f%% | %-14.2f %%\n', 'Relative Error (%)', rel_err_I_model_SIS, rel_err_Y_model_SIS, rel_err_I_aut, rel_err_Y_aut, rel_err_I_model_SIR, rel_err_Y_model_SIR);
fprintf('------------------------------------------------------------------------------------------------------------------------------------------\n');

diary off;

%% ------------------------------------------------Functions-----------------------------------------------
fprintf('-----------------------------------------------------------------------------------\n');
function dxdt=system_ode_SIS_SI(t, x, beta1, beta2, gamma1, gamma2)
    % system_ode_SIS_SI Evaluates the autonomous ODE system for Host-Vector dynamics.
    % dxdt=[dI/dt; dY/dt]

    I=x(1);
    Y=x(2);

    dI=beta1*(1-I)*Y-gamma1*I;
    dY=beta2*(1-Y)*I-gamma2*Y;

    dxdt=[dI; dY];
end

function dxdt=system_ode_SIR_SI(t, x, beta1, beta2, gamma1, gamma2, mu1)
    % system_ode_SIR_SI Evaluates the autonomous ODE system for Host-Vector dynamics.
    % dxdt=[dS/dt; dI/dt; dY/dt]

    S=x(1);
    I=x(2);
    Y=x(3);
    
    dS=-beta1*S*Y+mu1*(1-S);
    dI=beta1*S*Y-gamma1*I;
    dY=beta2*(1-Y)*I-gamma2*Y;

    dxdt=[dS; dI; dY];
end

function x_front=track_front(u, x_mesh, threshold)
    % TRACK_FRONT Locates the wave front position using linear interpolation.

    idx=find(u>threshold, 1, 'last');
    if ~isempty(idx) && idx<length(x_mesh)
        u1=u(idx); u2=u(idx+1);
        x1=x_mesh(idx); x2=x_mesh(idx+1);
        if abs(u2-u1)>eps
            x_front=x1+(threshold-u1)*(x2-x1)/(u2-u1);
        else
            x_front=x1;
        end
    else
        x_front=NaN;
        fprintf('Threshold not reached.\n');
    end
end


function [I_new, Y_new]=system_PDE(beta1, beta2, gamma1, gamma2, D1, D2, I_old, Y_old, dx, dt)
    % system_PDE: One explicit Euler step of the SIS-SI reaction-diffusion system.
    % Central differences in space, forward Euler in time, homogeneous
    % Neumann (zero-flux) boundary conditions. Stable if dt <=dx^2/(2*max(D1,D2)).
    
    I_new=zeros(size(I_old));
    Y_new=zeros(size(Y_old));

    % 1. Spatial Derivatives (Central Differences for the Laplacian) (Internal Dynamics)
    term_xxI=(I_old(3:end)-2*I_old(2:end-1)+I_old(1:end-2))/dx^2; % Approximates I_xx using (I(i+1)-2I(i)+I(i-1))/dx^2
    term_xxY=(Y_old(3:end)-2*Y_old(2:end-1)+Y_old(1:end-2))/dx^2; % Approximates Y_xx using (Y(i+1)-2Y(i)+Y(i-1))/dx^2

    % 2. Reaction Terms (Internal Dynamics)
    f1_I=beta1*(1-I_old(2:end-1)).*Y_old(2:end-1)-gamma1*I_old(2:end-1); % beta1*(1-I)*Y-gamma1*I
    f2_Y=beta2*(1-Y_old(2:end-1)).*I_old(2:end-1)-gamma2*Y_old(2:end-1); % beta2*(1-Y)*I-gamma2*Y

    % 3. Numerical Integration (Forward Euler Scheme) (Internal Dynamics) u_new=u_old+dt*f(u_old)
    I_new(2:end-1)=I_old(2:end-1)+dt*(D1*term_xxI+f1_I); % I_new=I_old+dt*f1_I
    Y_new(2:end-1)=Y_old(2:end-1)+dt*(D2*term_xxY+f2_Y); % Y_new=Y_old+dt*f2_Y

    % 4. Boundary Conditions (Zero-Flux/Neumann)
    I_new(1)=I_new(2); I_new(end)=I_new(end-1);
    Y_new(1)=Y_new(2); Y_new(end)=Y_new(end-1);

    % 5. Clip values to [0,1] 
    I_new=max(0, min(1, I_new));
    Y_new=max(0, min(1, Y_new)); 

end

function [S_new, I_new, Y_new]=system_PDE_SIR(beta1, beta2, gamma1, gamma2, mu1, D1, D2, S_old, I_old, Y_old, dx, dt)
    % system_PDE_SIR: one explicit Euler step of the SIR-SI reaction-diffusion system.
    % Central differences in space, forward Euler in time, homogeneous
    % Neumann (zero-flux) boundary conditions. Stable if dt <=dx^2/(2*max(D1,D2)).
    
    S_new=zeros(size(S_old));
    I_new=zeros(size(I_old));
    Y_new=zeros(size(Y_old));

    % 1. Spatial Derivatives (Central Differences for the Laplacian) (Internal Dynamics)
    term_xxS=(S_old(3:end)-2*S_old(2:end-1)+S_old(1:end-2))/dx^2; % Approximates S_xx using (S(i+1)-2S(i)+S(i-1))/dx^2
    term_xxI=(I_old(3:end)-2*I_old(2:end-1)+I_old(1:end-2))/dx^2; % Approximates I_xx using (I(i+1)-2I(i)+I(i-1))/dx^2
    term_xxY=(Y_old(3:end)-2*Y_old(2:end-1)+Y_old(1:end-2))/dx^2; % Approximates Y_xx using (Y(i+1)-2Y(i)+Y(i-1))/dx^2
    
    % 2. Reaction Terms 
    f1_S=-beta1*S_old(2:end-1).*Y_old(2:end-1)+mu1*(1-S_old(2:end-1)); % -beta1*S*Y+mu1*(1-S)
    f1_I=beta1*S_old(2:end-1).*Y_old(2:end-1)-(gamma1)*I_old(2:end-1); % beta1*S*Y-(gamma1)*I
    f2_Y=beta2*(1-Y_old(2:end-1)).*I_old(2:end-1)-gamma2*Y_old(2:end-1); % beta2*(1-Y)*I-gamma2*Y
    
    % 3. Numerical Integration (Forward Euler Scheme u_new=u_old+dt*f(u_old)
    S_new(2:end-1)=S_old(2:end-1)+dt*(D1*term_xxS+f1_S); % S_new=S_old+dt*(D1*term_xxS+f1_S)
    I_new(2:end-1)=I_old(2:end-1)+dt*(D1*term_xxI+f1_I); % I_new=I_old+dt*(D1*term_xxI+f1_I)
    Y_new(2:end-1)=Y_old(2:end-1)+dt*(D2*term_xxY+f2_Y); % Y_new=Y_old+dt*(D2*term_xxY+f1_Y)
    
    % 4. Boundary Conditions (Zero-Flux/Neumann)
    S_new(1)=S_new(2); S_new(end)=S_new(end-1);
    I_new(1)=I_new(2); I_new(end)=I_new(end-1);
    Y_new(1)=Y_new(2); Y_new(end)=Y_new(end-1);
    
    % 5. Stability Constraint (Bounding between 0 and 1)
    S_new=max(0, min(1, S_new));
    I_new=max(0, min(1, I_new));
    Y_new=max(0, min(1, Y_new)); 
end

function c_mu=min_function(mu, p1, p2, D1, D2, gamma1, gamma2, beta1, beta2, T)
    % min_function  Function minimised to obtain the spreading speed.
    % c_mu=ln(rho(B_mu))/(mu*T), with B_mu=P*expm((A + mu^2*D)*T),
    % where A is the linearisation at the disease-free state and P=diag(p1,p2).
    % The spreading speed per month is bar c*=min_{mu>0} c_mu.

    % Impulse survival matrix
    P=diag([p1, p2]);

    % Linearized dynamics matrix
    M=[D1*mu^2-gamma1, beta1; beta2, D2*mu^2-gamma2];

    % Matrix exponential over the active season duration T
    ExpMT=expm(M*T);          
    B_mu=P*ExpMT;

    % Compute spectral radius rho(B_mu)
    lambda=eig(B_mu);
    rho_max=max(abs(lambda)); % fprintf('rho at mu=%.4f: %.4f\n', mu, rho_test);

    % Evaluate wave speed c(mu)
    c_mu=log(rho_max)/(mu*T);
end


function c_mu=min_function_SIR(mu, p1, p2, D1, D2, gamma1, gamma2, beta1, beta2, mu1, q, T)
    P=diag([p1, p2]);
    M=[D1*mu^2-gamma1, beta1; beta2, D2*mu^2-gamma2];

    Matrix_esp=M*T;
    ExpMT=expm(Matrix_esp);          
    B_mu=P*ExpMT;
    lambda=eig(B_mu);

    rho_test=max(abs(lambda)); % fprintf('rho at mu=%.4f: %.4f\n', mu, rho_test);

    log_lambda=log(max(abs(lambda))); 
    c_mu=log_lambda/(mu*T);
end
