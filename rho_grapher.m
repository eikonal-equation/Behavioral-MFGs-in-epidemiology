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


Sweeps the share of reckless, \rho (i.e., the fraction of
non-optimizing/stubborn individuals). For each \rho in rho_vals: solves a
reference forward ODE (SIRSD_only), a backward value ODE (V_only), then a
coupled forward–backward TPBVP (bvp5c) for the MFG equilibrium, and plots
total infections and the optimizers' contact policy as functions of time.

Primary outputs created by running this file:
  - Plots figure 9 in the manuscript
  - One bvp5c solve per \rho
  - Figures:
      * inf  : total infections (among optimizers and reckless) under MFG equilibrium
      * cont : optimizer contact policy c^*(t) for S_opt under MFG

Parameters:
    rho_vals : List of \rho values to sweep (initial stubborn proportion)
    rho      : Current sweep value (global)

    T          : Planning horizon / simulation window
    xi         : Initial infected fraction (and used to split initial I by \rho)
    gamma      : Immunity loss rate (R -> S)
    mu         : Recovery rate (I -> R)
    beta       : Probability of infection for susceptible upon contact with infected
    freqInfections : Toggle infection type (true = frequency dependent; false = density dependent)
    delta(I)   : Death rate for infected (I -> D)

    ubar_D     : Death penalty level used in V_D(t); more negative increases fear of death
    future_death_discounting_rate : Discount rate applied to death penalty over time (typically 0)

    b_S,b_R,b_I : Utility curvature/location parameters; set interior contact maximizers cbar_z = b_z/2
    a_S,a_R,a_I : Baseline utility levels per group
    g           : Utility exponent
    cbar_S      : Baseline reckless susceptible contact rate / utility maximizing contact rate for susceptible individuals
    cbar_I      : Constant utility maximizing contact rate for infected individuals
    cbar_R      : Constant utility maximizing contact rate for recovered (immune) individuals
    c_prescribed(t,x) : Baseline (non-strategic) contact policy used to generate reference trajectory and BVP initial guess

State ordering used throughout:
  Population states: [S_opt, S_stb, I_opt, I_stb, R_opt, R_stb, D]
  Value states:      [V_S, V_I, V_R]
  Full BVP state y:  [S_opt,S_stb,I_opt,I_stb,R_opt,R_stb,D,V_S,V_I,V_R]
%}

function rho_grapher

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
xi = 0.005;  %corresponds to Fig. 3 in Cho's paper
%xi = 0.7;  %corresponds to Fig. 5(a) in Cho's paper

global rho;         % initial fraction of non-optimizing Susceptibles
rho = 0;

global gamma;     %Rate of loss of resistance
gamma = 1 / 90;

global freqInfections;   %Are we using the freqInfections dependent contact rate?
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

%define death rate as a function of current infections
delta = @(I) 1e-3;
delta = @(I) 0;


delta_1 = 1e-3;
delta_2 = 2e-3;
delta_left_cutoff = 0.15;
delta_right_cutoff = 0.25;
%Cubic polynomial with floor, cieling
t = @(I) max(0, min(1, (I - delta_left_cutoff) / (delta_right_cutoff - delta_left_cutoff)));
delta = @(I) delta_1 + (delta_2 - delta_1) * (t(I)^2 * (3 - 2*t(I)));


T=100;

future_death_discounting_rate = 0;
ubar_D = -1e2;  %death penalty
%ubar_D = 0;


c_prescribed = @(t,y) cbar_R;


rho_vals = 0:0.1:1;

cont = figure;
hold on;

set(gcf,'Position',[100 100 560 200]);


inf = figure;
hold on;

set(gcf,'Position',[100 100 560 200]);
cmap_full = viridis(256);
cmap = colormap(cmap_full(32: 20: 232, :));

for i = 1:length(rho_vals)
rho = rho_vals(i)

%[S_opt, S_stb, I_opt, I_stb, R_opt, R_stb, D]
x0=[(1 - rho) * (1-xi), rho * (1 - xi), xi * (1 - rho), xi * rho, 0, 0, 0];

% first, compute the epidemics trajectory 
% assuming nobody adjusts their usual contact rates
[t_ref,x_ref] = ode45(@SIRSD_only, [0,T], x0);

ref_SIR_traj_interp = @(t) interp1(t_ref, x_ref, t, 'pchip');

% compute the value function for S under the above default policy
z0 = [0 0 0];  % no terminal cost
[t_V_ref,z_ref] = ode45(@V_only, [T,0], z0);

ref_V_traj_interp = @(t) interp1(t_V_ref, z_ref, t, 'pchip');

% now formulate & solve the TPBVP for the MFG version, where S_opt people adjust
% their contact rates in a selfishly optimal way  
% (this is called "the MFE" solution in Cho's paper, but we avoid the forward-backward iterations)
bvp_sol_guess = @(t) [ ref_SIR_traj_interp(t), ref_V_traj_interp(t) ];

tt = linspace(0, T, 100);
solinit = bvpinit(tt,bvp_sol_guess);
opts = bvpset('RelTol',1e-8,'AbsTol', 1e-8, 'Stats','on', 'NMax', 2500);


sol = bvp5c(@SIRSD_MFG, @boundary_cond, solinit, opts);

opti_SIRSD_MFG_traj_interp = @(t) interp1(sol.x', sol.y', t, 'pchip');

% now compute the optimal (time-dependent) contact rate for S 
% corresponding to the above Nash equilibrium policy
y_MFG_optimal = opti_SIRSD_MFG_traj_interp(tt);

c_S_MFG_optimal = []; 
for j=1:length(tt)
    c = c_star(tt(j), y_MFG_optimal(j,:));
    c_S_MFG_optimal = [c_S_MFG_optimal, c];
end

figure(inf);
plot(sol.x, sol.y(3,:) + sol.y(4,:), 'LineWidth', 2, 'Color', cmap(i,:));

figure(cont);
plot(tt, c_S_MFG_optimal, 'LineWidth', 2, 'Color', cmap(i,:));
end

colormap(cmap);                     % use sliced discrete colormap
cb = colorbar('TicksMode', 'manual');

% Force colorbar to show discrete blocks
clim([0.5, length(rho_vals)+  0.5]);  % Centers each color block on an integer
cb.Ticks = 1:length(rho_vals);

% Label each tick as a fraction

fraction_labels = rho_vals;
cb.TickLabels = fraction_labels;
cb.Label.FontSize = 12;
cb.Label.String = '$\rho_r$';
cb.Label.Interpreter = 'latex';

% Label axes
xlabel('Time');
xlim([0 T]);
ylabel('Contact Rate');
ylim([0 5]);
title('MFG based contact rate (c*)');
set(findall(gcf,'Type','axes'), 'Box','on', 'Layer','top');


figure(inf);
colormap(cmap);                     % use sliced discrete colormap
cb = colorbar('TicksMode', 'manual');

% Force colorbar to show discrete blocks
clim([0.5, length(rho_vals)+  0.5]);  % Centers each color block on an integer
cb.Ticks = 1:length(rho_vals);

cb.TickLabels = fraction_labels;
cb.Label.FontSize = 12;
cb.Label.String = '$\rho_r$';
cb.Label.Interpreter = 'latex';


% Label axes
xlabel('Time');
xlim([0 T]);
ylabel('Infected Population');
ylim([0 1]);
title('MFG + SIRSD Dynamics');
set(findall(gcf,'Type','axes'), 'Box','on', 'Layer','top');

model_comparison = false;
% Finally, visualize all of this.
% With default parameters, this corresponds to Cho's Figure 3.
%close all;
figure;
subplot(2,1,1);
hold on;
plot(sol.x, sol.y(1,:),              '-',  'Color', [0 0.5 0], 'LineWidth', 2);  % S solid
hold on;
%plot(sol.x, sol.y(2,:), 'g-', 'LineWidth', 2);
plot(sol.x, sol.y(3,:) + sol.y(4,:), '--', 'Color', 'r',       'LineWidth', 2);  % I big dashes
plot(sol.x, sol.y(5,:) + sol.y(6,:), ':',  'Color', 'b',       'LineWidth', 2);  % R small dashes
if model_comparison
    plot(t_ref, x_ref(:,1),'g-', 'LineWidth', 1.5);
    hold on;
    plot(t_ref, x_ref(:,2),'y-', 'LineWidth', 1.5);
    plot(t_ref, x_ref(:,3) + x_ref(:,4),'r-', 'LineWidth', 1.5);
    plot(t_ref, x_ref(:,5) + x_ref(:,6),'b-', 'LineWidth', 1.5);
    plot(t_ref, x_ref(:,7),'k-', 'LineWidth', 1.5);
end
axis([-5, T+5, 0, 1.1]);
ylabel('Population');
xlabel('Time');
title('SIRSD Model');
legend('S', 'I', 'R');
legend('boxoff');

subplot(2,1,2);
plot(tt, c_S_MFG_optimal,       '-',  'Color', [0 0.5 0], 'LineWidth', 2);  % c_S^* solid
hold on;
plot(tt, cbar_I*ones(size(tt)), '--', 'Color', 'r',       'LineWidth', 2);  % cbar_I big dashes
plot(tt, cbar_R*ones(size(tt)), ':',  'Color', 'b',       'LineWidth', 2);  % cbar_R small dashes
axis([-5, T+5, 0, 1.1*cbar_R]);
ylabel('Contact Rate');
xlabel('Time');
title('MFG based contact rate (c^*)');
legend('S', 'I', 'R');
legend('boxoff');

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
D = x(7);

I = I_opt + I_stb;
R = R_opt + R_stb;

c_star_current = c_prescribed(t,x);

if freqInfections
    pRandomMeetInfects = beta * (cbar_I * I/ (c_star_current * S_opt + cbar_S * S_stb + cbar_I * I + cbar_R * R)); 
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


%z = [V_S, V_I]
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
D = y(7);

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
D = y(7);
V_S = y(8);
V_I = y(9);
V_R = y(10);

I = I_opt + I_stb;
R = R_opt + R_stb;

c_star_current = c_star(t,y);

if freqInfections
    pRandomMeetInfects = beta * cbar_I * I / (c_star_current * S_opt + cbar_S * S_stb + cbar_I * I + cbar_R * R);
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
dD = delta(I) * I;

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
