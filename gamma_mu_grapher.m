%{

/*=====================================================================================
 * Copyright (C) 2026 Finnegan T. Buckley and Alexander Vladimirsky
 *
 * This program is free software: you can redistribute it and/or modify it under the terms
 * of the GNU General Public License as published by the Free Software Foundation, either
 * version 3 of the License, or (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 * See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with this program.
 * If not, see http://www.gnu.org/licenses/.
 *===================================================================================*/

Plots two 9x9 heatmaps displaying peak infections, and total deaths for epidemics using a
range of values of gamma (the rate of loss of immunity) and mu (the rate of
recovery). 

Population is only optimizers with no switching between behavioral groups. 

    -gamma_vals contains values of gamma to sweep
    -mu_vals contains values of mu to sweep

(1/90 and 1/10 are the default values for gamma and mu respectively, and are
bolded acordingly)

Primary outputs created by running this file:
  - plots figure 7 in the manuscript
  - One bvp5c solve per \gamma + \mu combination
  - Figures:
      * Inf_S : heatmap of peak infections under reference SIRSD_only dynamics
      * Inf_M      : heatmap of peak infections under MFG dynamics
      * Dead_S     : heatmap of peak of total dead under reference SIRSD_only dynamics
      * Dead_M     : heatmap of peak of total dead under MFG dynamics

Parameters:
    gamma_vals : List of \gamma values to sweep (immunity loss rate R -> S)
    gamma      : Current sweep value for gamma (global)
    mu_vals    : List of \mu values to sweep (recovery rate I -> R)
    mu         : Current sweep value for mu (global)

    T          : Planning horizon / simulation window
    xi         : Initial infected fraction
    rho        : Initial stubborn share in S (and used to split initial I)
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
function gamma_mu_grapher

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
global gamma;       % Rate of loss of resistance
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

g= 0.25;

cbar_R = b_R / 2;
cbar_S = cbar_R;
cbar_I = b_I / 2;

u_I = @(c) ((b_I - c).*c).^g- a_I;
u_R = @(c) ((b_R - c).*c).^g- a_R;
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

% in reckless-only simulations, we prescribe a constant contact rate
c_prescribed = @(t,y) cbar_R;


gamma_vals = [0, 1/210, 1/180, 1/120, 1/90, 1/60, 1/30, 1/20, 1/10];
mu_vals    = [1/150, 1/120, 1/90, 1/30, 1/20, 1/15, 1/10, 1/5, 1/2];

%gamma_vals = gamma_vals(1:2);
%mu_vals = mu_vals(1:2);

nGamma = length(gamma_vals);
nMu    = length(mu_vals);

peakI_reckless = NaN(nMu, nGamma);
peakI_opt      = NaN(nMu, nGamma);

D_final_reckless = NaN(nMu, nGamma);
D_final_opt      = NaN(nMu, nGamma);

% initial conditions [S_opt, S_stb, I_opt, I_stb, R_opt, R_stb, D]
x0 = [(1 - rho) * (1 - xi), ...
      rho * (1 - xi), ...
      xi * (1 - rho), ...
      xi * rho, ...
      0, 0, 0];

% time horizon of interest for the peak
t_peak_max = 50;
k = 0;

for j = 1:nMu
    mu = mu_vals(j);

    for i = 1:nGamma
        gamma = gamma_vals(i);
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
            if i == 1
                z0 = [0 0 0];  % no terminal cost
                [t_V_ref, z_ref] = ode45(@V_only, [T, 0], z0);
    
                ref_V_traj_interp = @(tq) interp1(t_V_ref, z_ref, tq, 'pchip');
    
                bvp_sol_guess = @(tq) [ ref_SIR_traj_interp(tq), ref_V_traj_interp(tq) ];
    
                tt = linspace(0, T, 100);
                solinit = bvpinit(tt, bvp_sol_guess);
                %opts = bvpset('RelTol',1e-6,'AbsTol',1e-6,'NMax',2500);
                opts = bvpset('RelTol',1e-6,'AbsTol',1e-6,'NMax',5000);
            end
            

            sol = bvp5c(@SIRSD_MFG, @boundary_cond, solinit, opts);

            t_opt  = sol.x';
            I_opt_path = (sol.y(3,:) + sol.y(4,:))';

            idx50_opt = t_opt <= t_peak_max;
            peakI_opt(j, i) = max(I_opt_path(idx50_opt));
            D_final_opt(j, i) = sol.y(7, end);

        catch
            % if BVP fails to converge, leave NaN
            peakI_opt(j, i) = NaN;
            D_final_opt(j, i) = NaN;   % NEW
            fprintf('BVP failed for g= %.5f, mu = %.5f\n', gamma_vals(i), mu_vals(j));
        end

        bvp_sol_guess = @(t) interp1(sol.x', sol.y', t, 'pchip');
    
        solinit = bvpinit(sol.x,bvp_sol_guess);
    end
end

% --- Build labels for axes ---
fraction_labels = arrayfun(@(d) sprintf('1/%d', round(1/d)), gamma_vals(2:end), 'UniformOutput', false);
fraction_labels = flip(fraction_labels);
fraction_labels{end+1} = '0';
fraction_labels = flip(fraction_labels);  % now '0', '1/210', '1/180', ...

mu_labels = arrayfun(@(m) sprintf('1/%d', round(1/m)), mu_vals, 'UniformOutput', false);


cmap = viridis(256);      

allVals = [peakI_reckless(:); peakI_opt(:)];
allVals = allVals(~isnan(allVals));
clim_shared = [0, 1];       % [min(allVals), max(allVals)] 

figure;
set(gcf,'Position',[100 100 500 800]);

t = tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

ax1 = nexttile(1);
imagesc(1:nGamma, 1:nMu, peakI_reckless);
set(ax1,'YDir','normal');
colormap(cmap);
caxis(ax1, clim_shared);
xticks(1:nGamma); xticklabels(fraction_labels);
yticks(1:nMu);    yticklabels(mu_labels);
xlabel('\gamma');
ylabel('\mu');
title(sprintf('Peak infection, SIRSD (reckless only)', t_peak_max));

ax2 = nexttile(2);
imagesc(1:nGamma, 1:nMu, peakI_opt);
set(ax2,'YDir','normal');
caxis(ax2, clim_shared);
xticks(1:nGamma); xticklabels(fraction_labels);
yticks(1:nMu);    yticklabels(mu_labels);
xlabel('\gamma');
ylabel('\mu');
title(sprintf('Peak infection, MFG dynamics (optimizers only)', t_peak_max));

cb = colorbar(ax2, 'northoutside');
cb.Label.FontSize = 12;
cb.Orientation  = 'horizontal';


axes_list = [ax1, ax2];

for ax = axes_list
    ax.TickLabelInterpreter = 'latex';

    % X axis: gamma, bold 1/90
    xl = string(ax.XTickLabel);
    ix = find(xl == "1/90");
    if ~isempty(ix)
        xl(ix) = "$\mathbf{1/90}$";
    end
    ax.XTickLabel = xl;

    % Y axis: mu, bold 1/10
    yl = string(ax.YTickLabel);
    iy = find(yl == "1/10");
    if ~isempty(iy)
        yl(iy) = "$\mathbf{1/10}$";
    end
    ax.YTickLabel = yl;
end

allD = [D_final_reckless(:); D_final_opt(:)];
allD = allD(~isnan(allD));
clim_D = [0, 0.2];   

figure;
set(gcf,'Position',[150 150 500 800]);

tD = tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

axD1 = nexttile(1);
imagesc(1:nGamma, 1:nMu, D_final_reckless);
set(axD1,'YDir','normal');
colormap(cmap);
caxis(axD1, clim_D);
xticks(1:nGamma); xticklabels(fraction_labels);
yticks(1:nMu);    yticklabels(mu_labels);
xlabel('\gamma');
ylabel('\mu');
title('Final dead D(T), SIRSD (reckless only)');

axD2 = nexttile(2);
imagesc(1:nGamma, 1:nMu, D_final_opt);
set(axD2,'YDir','normal');
caxis(axD2, clim_D);
xticks(1:nGamma); xticklabels(fraction_labels);
yticks(1:nMu);    yticklabels(mu_labels);
xlabel('\gamma');
ylabel('\mu');
title('Final dead D(T), MFG dynamics (optimizers only)');

cbD = colorbar(axD2, 'northoutside');
cbD.Label.FontSize = 12;

axes_list = [axD1, axD2];
for ax = axes_list
    ax.TickLabelInterpreter = 'latex';

    % X: gamma, bold 1/90
    xl = string(ax.XTickLabel);
    ix = find(xl == "1/90");
    if ~isempty(ix), xl(ix) = "$\mathbf{1/90}$"; end
    ax.XTickLabel = xl;

    % Y: mu, bold 1/10
    yl = string(ax.YTickLabel);
    iy = find(yl == "1/10");
    if ~isempty(iy), yl(iy) = "$\mathbf{1/10}$"; end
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
D = y(7); 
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
D     = x(7); 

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
D     = y(7); 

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
