%{
Plots two 11x9 heatmaps displaying peak infections, and total deaths for epidemics using a
range of values of xi (or I_0 the initial proportion of infections in the population) 
and rho (the proportion of reckless individuals in the population). 

There is no switching between behavioral groups. 

    -xi_vals contains values of xi/I_0 to sweep
    -rho_vals contains values of rho to sweep

Primary outputs created by running this file:
  - One bvp5c solve per \xi + \rho combination
  - Figures:
      * Inf_S : heatmap of peak infections under reference SIRSD_only dynamics
      * Inf_M      : heatmap of peak infections under MFG dynamics
      * Dead_S     : heatmap of peak of total dead under reference SIRSD_only dynamics
      * Dead_M     : heatmap of peak of total dead under MFG dynamics

Parameters:
    xi_vals : List of \xi values to sweep (initial infection proportion)
    xi      : Current sweep value for xi (global)
    rho_vals    : List of \rho values to sweep (proportion of reckless in population)
    rho         : Current sweep value for rho (global)

    T          : Planning horizon / simulation window
    gamma      : Immunity loss rate (R -> S); higher values create more quickly recurrent dynamics
    mu         : Recovery rate (I -> R); higher values shorten infection duration
    beta       : Probability of infection for susceptible upon contact with infected
    freqInfections : Toggle infection type (true = frequency dependent meeting hazard; false = density dependent)
    delta(I)   : Death rate for infected (I -> D); function handle (can be constant or state-dependent)

    ubar_D     : Death penalty level used in V_D(t); more negative increases fear of death
    future_death_discounting_rate : Discount rate applied to death penalty over time (typically 0)

    b_S,b_R,b_I : Utility curvature/location parameters; set interior contact maximizers cbar_z = b_z/2
    a_S,a_R,a_I : Baseline utility levels per group
    g           : Utility exponent used in u_z(c)=((b_z-c)c)^g - a_z
    cbar_S      : Baseline stubborn susceptible contact rate / utility maximizing contact rate for susceptible individuals
    cbar_I      : Constant utility maximizing contact rate for infected individuals
    cbar_R      : Constant utility maximizing contact rate for recovered (immune) individuals
    c_prescribed(t,x) : Baseline (non-strategic) contact policy used to generate reference trajectory and BVP initial guess

State ordering used throughout:
  Population states: [S_opt, S_stb, I_opt, I_stb, R_opt, R_stb, D]
  Value states:      [V_S, V_I, V_R]
  Full BVP state y:  [S_opt,S_stb,I_opt,I_stb,R_opt,R_stb,D,V_S,V_I,V_R]

%}
function xi_rho_grapher

global mu;          % recovery rate
global beta;        % infection rate (per encounter)
global cbar_I;      % Infecteds' utility maximizing contact rate
global cbar_R;      % Recovereds' utility maximizing contact rate
global cbar_S;      % Susceptibles' utility maximizing contact rate (when there are no Infecteds)
global ubar_I;      % Infecteds' maximized utility
global ubar_R;      % Recovereds' maximized utility
global ubar_S;      % Susceptibles' maximized utility
global T;           % Planning horizon

global ubar_D;      % Death penalty
global future_death_discounting_rate;  % shoud be non-positive; typically zero for our time horizon
global delta;       % Death rate for Infecteds.

global u_S;
global c_prescribed;
global ref_SIR_traj_interp;

% utility function parameters
global b_S;
global b_R;
global b_I;
global a_S;
global a_R;
global a_I;
global g;

global xi;          % fraction of initially Infecteds
global rho;         % initial fraction of non-optimizing Susceptibles
global gamma;     % Rate of loss of resistance
global freqInfections;   % Are we using the freqInfections dependent contact rate?

xi = 0.005;  % corresponds to Fig. 3 in Cho's paper
rho = 0;

gamma = 1 / 90;

freqInfections = true;

b_S = 10;
b_R = b_S;
b_I = 6;
a_S = 0;
a_R = a_S;
a_I = 4;

g = 0.25;

cbar_R = b_R / 2;
cbar_S = cbar_R;
cbar_I = b_I / 2;

u_I = @(c) ((b_I - c).*c).^g - a_I;
u_R = @(c) ((b_R - c).*c).^g - a_R;
u_S = u_R;

ubar_I = u_I(cbar_I);
ubar_R = u_R(cbar_R);
ubar_S = ubar_R;

beta = 0.03;
if freqInfections
    beta = 0.15;
end

mu = 0.1;

% define death rate as a function of current infections
delta_1 = 1e-3;
delta_2 = 2e-3;
delta_left_cutoff = 0.15;
delta_right_cutoff = 0.25;
% Cubic polynomial with floor, ceiling
t = @(I) max(0, min(1, (I - delta_left_cutoff) / (delta_right_cutoff - delta_left_cutoff)));
delta = @(I) delta_1 + (delta_2 - delta_1) * (t(I)^2 * (3 - 2*t(I)));

T = 100;

future_death_discounting_rate = 0;
ubar_D = -1e2;  % death penalty

c_prescribed = @(t,y) cbar_R;


xi_vals = [0.0005,0.001,0.005,0.01, 0.05, 0.1, 0.2, 0.4, 0.5];

rho_vals = 0:0.1:1;

%xi_vals = xi_vals(8:9);
%rho_vals = rho_vals(10:11);

nXi = length(xi_vals);
nRho    = length(rho_vals);

peakI_reckless = NaN(nRho, nXi);
peakI_opt      = NaN(nRho, nXi);

D_final_reckless = NaN(nRho, nXi);
D_final_opt      = NaN(nRho, nXi);

x0 = [(1 - rho) * (1 - xi), ...
      rho * (1 - xi), ...
      xi * (1 - rho), ...
      xi * rho, ...
      0, 0, 0];

% time horizon of interest for the peak
t_peak_max = 50;
k = 0;

for j = 1:nRho
    rho = rho_vals(j);

    for i = 1:nXi
        xi = xi_vals(i);

        x0 = [(1 - rho) * (1 - xi), ...
          rho * (1 - xi), ...
          xi * (1 - rho), ...
          xi * rho, ...
          0, 0, 0];

        disp(k)
        k = k +1;

        ubar_I = u_I(cbar_I);
        ubar_R = u_R(cbar_R);
        ubar_S = ubar_R;

        [t_ref, x_ref] = ode45(@SIRSD_only, [0, T], x0);

        I_ref = x_ref(:,3) + x_ref(:,4);
        idx50 = t_ref <= t_peak_max;
        peakI_reckless(j, i) = max(I_ref(idx50));
        D_final_reckless(j, i) = x_ref(end, 7);

        ref_SIR_traj_interp = @(tq) interp1(t_ref, x_ref, tq, 'pchip');

        try
            z0 = [0 0 0];  % no terminal cost
            [t_V_ref, z_ref] = ode45(@V_only, [T, 0], z0);

            ref_V_traj_interp = @(tq) interp1(t_V_ref, z_ref, tq, 'pchip');

            bvp_sol_guess = @(tq) [ ref_SIR_traj_interp(tq), ref_V_traj_interp(tq) ];

            tt = linspace(0, T, 100);
            solinit = bvpinit(tt, bvp_sol_guess);
            opts = bvpset('RelTol',1e-6,'AbsTol',1e-6,'NMax',2500);

            sol = bvp5c(@SIRSD_MFG, @boundary_cond, solinit, opts);

            t_opt  = sol.x';
            I_opt_path = (sol.y(3,:) + sol.y(4,:))';

            idx50_opt = t_opt <= t_peak_max;
            peakI_opt(j, i) = max(I_opt_path(idx50_opt));
            D_final_opt(j, i) = sol.y(7, end);

        catch
            % if BVP fails to converge, leave NaN
            peakI_opt(j, i) = NaN;
            D_final_opt(j, i) = NaN; 
            fprintf('BVP failed for g = %.5f, mu = %.5f\n', xi_vals(i), rho_vals(j));
        end
    end
end

fraction_labels = xi_vals;

%mu_labels = arrayfun(@(m) sprintf('1/%d', round(1/m)), rho_vals, 'UniformOutput', false);
mu_labels = rho_vals;


cmap = viridis(256);   

allVals = peakI_opt(:);
allVals = allVals(~isnan(allVals));
clim_shared = [min(allVals), max(allVals)];

figure;
set(gcf,'Position',[100 100 500 342.67]);

t = tiledlayout(1,1,'TileSpacing','compact','Padding','compact');

ax2 = nexttile(1);
imagesc(1:nXi, 1:nRho, peakI_opt);
set(ax2,'YDir','normal');
colormap(cmap);
caxis(ax2, clim_shared);
xticks(1:nXi); xticklabels(fraction_labels);
yticks(1:nRho);    yticklabels(mu_labels);
xlabel('$I_0$', 'Interpreter', 'latex');
ylabel('$\rho_r$', 'Interpreter', 'latex');
title('Peak Infection, O+R only (no switching)');

cb = colorbar(ax2, 'southoutside');
cb.Label.FontSize = 12;
cb.Orientation  = 'horizontal';


axes_list = ax2;

for ax = axes_list
    ax.TickLabelInterpreter = 'latex';

    xl = string(ax.XTickLabel);
    ix = find(xl == "0.005");
    if ~isempty(ix)
        xl(ix) = "$\mathbf{0.005}$";
    end
    ax.XTickLabel = xl;

    yl = string(ax.YTickLabel);
    iy = find(yl == "0.5");
    if ~isempty(iy)
        yl(iy) = "$\mathbf{0.5}$";
    end
    ax.YTickLabel = yl;
end

allD = D_final_opt(:);
allD = allD(~isnan(allD));
clim_D = [min(allD), max(allD)];

figure;
set(gcf,'Position',[150 150 500 342.67]);

tD = tiledlayout(1,1,'TileSpacing','compact','Padding','compact');

axD2 = nexttile(1);
imagesc(1:nXi, 1:nRho, D_final_opt);
set(axD2,'YDir','normal');
colormap(cmap);
caxis(axD2, clim_D);
xticks(1:nXi); xticklabels(fraction_labels);
yticks(1:nRho);    yticklabels(mu_labels);
xlabel('$I_0$', 'Interpreter', 'latex');
ylabel('$\rho_r$', 'Interpreter', 'latex');
title('Final dead D(T), O+R only (no switching)');

cbD = colorbar(axD2, 'southoutside');
cbD.Label.FontSize = 12;

axes_list = axD2;
for ax = axes_list
    ax.TickLabelInterpreter = 'latex';

    xl = string(ax.XTickLabel);
    ix = find(xl == "0.005");
    if ~isempty(ix), xl(ix) = "$\mathbf{0.005}$"; end
    ax.XTickLabel = xl;

    yl = string(ax.YTickLabel);
    iy = find(yl == "0.5");
    if ~isempty(iy), yl(iy) = "$\mathbf{0.5}$"; end
    ax.YTickLabel = yl;
end

end


% terminal "reward" (cost) of ending up dead at the time t
function val = V_D(t)
global ubar_D;      % Death penalty
global future_death_discounting_rate;
global T;

val = ubar_D * exp(future_death_discounting_rate*(t - T));
end


function val = V_R(t)
global ubar_R;      % Recovereds' maximized utility
global T;

val = ubar_R * (T - t);
end


function best_c_S = c_star(t, y)

global mu;
global beta;
global cbar_R;
global cbar_I;
global cbar_S;
global u_S;

global freqInfections;

S_opt = y(1);
S_stb = y(2);
I = y(3) + y(4);
R = y(5) + y(6);
D = y(7); %#ok<NASGU>
V_S = y(8);
V_I = y(9);

if freqInfections
    % When ALL Susceptible Optimizers use c, the per-contact infection
    % probability is p(c) = beta * cbar_I * I / (S_opt * c + K).
    K = cbar_S * S_stb + cbar_I * I + cbar_R * R;

    % A single Optimizer cannot influence p, so the Nash condition is
    % u_S'(c) = p(c) * (V_S - V_I), NOT d/dc of c * p(c) * (V_S - V_I).
    % infection_term is the antiderivative of p(c), so maximizing
    % the function below recovers exactly that condition.
    if S_opt > 0 && K > 0
        infection_term = @(c) beta * cbar_I * I / S_opt * log1p(S_opt * c / K);
    else
        % S_opt = 0 (no other Susceptible Optimizers): p does not depend on c
        infection_term = @(c) c * beta * cbar_I * I / (S_opt * c + K);
    end

    func = @(c) -(u_S(c) - infection_term(c) * (V_S - V_I));
else
    coeff = beta * cbar_I * (V_S - V_I) * I;
    func = @(c) -(u_S(c) - coeff*c);
end
% can actually compute it analytically, but this should be good enough for now
best_c_S = fminbnd(func, 0, cbar_S);
end


function dxdt = SIRSD_only(t, x)

global mu;
global beta;
global cbar_I;
global cbar_S;
global cbar_R;
global c_prescribed;
global delta;
global gamma;
global freqInfections;

S_opt = x(1);
S_stb = x(2);
I_opt = x(3);
I_stb = x(4);
R_opt = x(5);
R_stb = x(6);
D     = x(7); %#ok<NASGU>

I = I_opt + I_stb;
R = R_opt + R_stb;

c_star_current = c_prescribed(t,x);

if freqInfections
    pRandomMeetInfects = beta * (cbar_I * I / ...
        (c_star_current * S_opt + cbar_S * S_stb + cbar_I * I + cbar_R * R)); 
else
    pRandomMeetInfects = beta * cbar_I * I;
end

dS_opt = - pRandomMeetInfects * c_star_current * S_opt + gamma * R_opt;
dS_stb = - pRandomMeetInfects * cbar_S * S_stb + gamma * R_stb;

dI_opt = pRandomMeetInfects * c_star_current * S_opt - mu * I_opt - delta(I) * I_opt;
dI_stb = pRandomMeetInfects * cbar_S * S_stb - mu * I_stb - delta(I) * I_stb; 

dR_opt = mu * I_opt - gamma * R_opt;
dR_stb = mu * I_stb - gamma * R_stb;

dD = delta(I) * I;

dxdt = [dS_opt, dS_stb, dI_opt, dI_stb, dR_opt, dR_stb, dD]';

end


% z = [V_S, V_I, V_R]
% can be used only after we computed a reference trajectory!
function dzdt = V_only(t, z)

global mu;
global beta;
global delta;
global gamma;
global cbar_S;
global cbar_I;
global cbar_R;
global ubar_I;
global ubar_R;
global ref_SIR_traj_interp;
global u_S;
global freqInfections;

y = [ref_SIR_traj_interp(t), z']';
c_star_current = c_star(t,y);

S_opt = y(1);
S_stb = y(2);
I_opt = y(3);
I_stb = y(4);
R_opt = y(5);
R_stb = y(6);
D     = y(7); %#ok<NASGU>

I = I_opt + I_stb;
R = R_opt + R_stb;

V_S = z(1);
V_I = z(2);
V_R = z(3);

if freqInfections
    pRandomMeetInfects = beta * cbar_I * I / ...
        (c_star_current * S_opt + cbar_S * S_stb + cbar_I * I + cbar_R * R);
else
    pRandomMeetInfects = beta * cbar_I * I;
end

dV_S = - (u_S(c_star_current) - pRandomMeetInfects * c_star_current * (V_S - V_I));
dV_I = - (ubar_I + mu * (V_R - V_I) + delta(I) * (V_D(t) - V_I));
dV_R = - (ubar_R + gamma * (V_S - V_R));

dzdt = [dV_S, dV_I, dV_R]';
end


function dydt = SIRSD_MFG(t, y)

global mu;
global beta;
global delta;
global gamma;
global cbar_R;
global cbar_I;
global cbar_S;
global ubar_I;
global ubar_R;
global u_S;
global freqInfections;

S_opt = y(1);
S_stb = y(2);
I_opt = y(3);
I_stb = y(4);
R_opt = y(5);
R_stb = y(6);
D     = y(7);
V_S   = y(8);
V_I   = y(9);
V_R   = y(10);

I = I_opt + I_stb;
R = R_opt + R_stb;

c_star_current = c_star(t,y);

if freqInfections
    pRandomMeetInfects = beta * cbar_I * I / ...
        (c_star_current * S_opt + cbar_S * S_stb + cbar_I * I + cbar_R * R);
else
    pRandomMeetInfects = beta * cbar_I * I;
end

dS_opt = - pRandomMeetInfects * c_star_current * S_opt + gamma * R_opt;
dS_stb = - pRandomMeetInfects * cbar_S * S_stb + gamma * R_stb;

dI_opt = pRandomMeetInfects * c_star_current * S_opt  -  mu * I_opt - delta(I) * I_opt;
dI_stb = pRandomMeetInfects * cbar_S * S_stb - mu * I_stb - delta(I) * I_stb;

dV_S = -(u_S(c_star_current) - pRandomMeetInfects * c_star_current * (V_S - V_I));

dR_opt = mu * I_opt - gamma * R_opt;
dR_stb = mu * I_stb - gamma * R_stb;
dD    = delta(I) * I;

dV_I = -(ubar_I + mu * (V_R - V_I) + delta(I) * (V_D(t) - V_I));
dV_R = -(ubar_R + gamma * (V_S - V_R));

dydt = [dS_opt, dS_stb, dI_opt, dI_stb, dR_opt, dR_stb, dD, dV_S, dV_I, dV_R]';

end


function res = boundary_cond(y_0,y_T)
global xi;
global rho;

res = [ 
    y_0(1) - (1 - rho) * (1 - xi)       % start with almost all in S
    y_0(2) - rho * (1 - xi)             % proportion rho in stubborn group
    y_0(3) - xi * (1 - rho)             % the rest in I split by rho
    y_0(4) - xi * rho                   
    y_0(5)                  % nobody in R among optimizers
    y_0(6)                  % nobody in R among stubborns
    y_0(7)                  % nobody in D
    y_T(8)                  % and no terminal penalty for S
    y_T(9)                  % and no terminal penalty for I
    y_T(10)                 % and no terminal penalty for R
    ];
end
