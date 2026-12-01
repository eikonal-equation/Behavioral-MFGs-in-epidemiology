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

Simulates epidemic dynamics in optimizers only and reckless only scenarios over a 100 day interval. 
No switching or followers.

Note: this script is capable of running different epidemic regimes but is
set up specifically for Figure 3 in the manuscript.

Primary outputs created by running this file:
  - sol: bvp5c solution struct (sol.x time grid, sol.y state trajectories)
  - opti_SIRSD_MFG_traj_interp(t): interpolant returning y(t)
  - c_S_MFG_optimal: vector of c_S^*(t) evaluated on tt
  - t_ref, x_ref: reference ODE trajectory; ref_SIR_traj_interp(t)
  - t_V_ref, z_ref: reference value trajectory; ref_V_traj_interp(t)
  - figure: populations (aggregated) and contact-rate policy

Parameters:
    T        : Planning horizon for ODE/BVP solves and policy optimization
    xi       : Initial infected fraction
    rho      : Initial proportion of reckless/stubborn among the population; split
    proportionally between infected and susceptible
    gamma    : Immunity loss rate (R -> S); higher values create more quickly recurrent dynamics
    mu       : Recovery rate (I -> R); higher values shorten infection duration
    beta     : Chance of infection per encounter with infected individual
    freqInfections : Toggle infection rate functional form (true = frequency-dependent normalization; false = density-dependent)
    delta(I) : Death rate for infected (I -> D); function handle (can be constant or state-dependent)
    ubar_D   : Death penalty level used in V_D(t); more negative increases fear of death
    future_death_discounting_rate : Discount rate applied to death penalty over time (typically 0)
    
    b_S,b_R,b_I : Utility curvature/location parameters; set interior contact maximizers cbar_z = b_z/2.
    a_S,a_R,a_I : Baseline utility of contact per group
    g           : Utility exponent
    cbar_S   : Baseline stubborn susceptible contact rate / utility maximizing contact rate for susceptible individuals
    cbar_I   : Constant utility maximizing contact rate for infected individuals
    cbar_R   : Constant utility maximizing contact rate for recovered (immune) individuals
    c_prescribed(t,x) : Baseline (non-strategic) contact rate used to generate reference trajectory and BVP initial guess
%}
function SIRSD_MFG_solver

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
global future_death_discounting_rate;  % should be non-positive; typically zero for our time horizon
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
% xi = 0.7;  %corresponds to Fig. 5(a) in Cho's paper

global rho_r;         % initial fraction of reckless Susceptibles
rho_r = 0;

global rho_f;         % initial fraction of follower Susceptiblesr
rho_f = 0;

global gamma;     %Rate of loss of resistance
gamma = 1 / 90;
%gamma = 0;

global eta; %coefficient on O -> R transitions
eta = 0.05;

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

if freqInfections
    beta = 0.15;
else
    beta = 0.03;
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

%change time horizon here
T=100;

future_death_discounting_rate = 0;
ubar_D = -1e2;  %death penalty


c_prescribed = @(t,y) cbar_R;


%[S_o, S_r, S_f, I_o, I_r, I_f, R_o, R_r, R_f, D]
x0=[(1 - rho_r - rho_f) * (1-xi), rho_r * (1 - xi), rho_f * (1 - xi), xi * (1 - rho_r - rho_f), xi * rho_r, xi * rho_f, 0, 0, 0, 0];

% first, compute the epidemics trajectory 
% assuming nobody adjusts their usual contact rates
[t_ref,x_ref] = ode45(@SIRSD_only, [0,T], x0);

ref_SIR_traj_interp = @(t) interp1(t_ref, x_ref, t, 'pchip');

% compute the value function for S under the above default policy
%[V_S_o, V_S_r, V_S_f, V_I_o, V_I_r, V_I_f, V_R_o, V_R_r, V_R_f]
z0 = [0 0 0 0 0 0 0 0 0];  % no terminal cost
[t_V_ref,z_ref] = ode45(@V_only, [T,0], z0);

ref_V_traj_interp = @(t) interp1(t_V_ref, z_ref, t, 'pchip');

% now formulate & solve the TPBVP for the MFG version, where S_opeople adjust
% their contact rates in a selfishly optimal way  
% (this is called "the MFE" solution in Cho's paper, but we avoid the forward-backward iterations)
bvp_sol_guess = @(t) [ ref_SIR_traj_interp(t), ref_V_traj_interp(t) ];

tt = linspace(0, T, 365);
solinit = bvpinit(tt,bvp_sol_guess);
opts = bvpset('RelTol',1e-8,'AbsTol', 1e-8, 'Stats','on');
sol = bvp5c(@SIRSD_MFG, @boundary_cond, solinit, opts);

opti_SIRSD_MFG_traj_interp = @(t) interp1(sol.x', sol.y', t, 'pchip');

% now compute the optimal (time-dependent) contact rate for S 
% corresponding to the above Nash equilibrium policy
y_MFG_optimal = opti_SIRSD_MFG_traj_interp(tt);
c_S_MFG_optimal = []; 
c_S_follower = [];
for j=1:length(tt)
    c = c_star(tt(j), y_MFG_optimal(j,:));
    c_S_MFG_optimal = [c_S_MFG_optimal, c];
    c_f = (c * y_MFG_optimal(j,1) + cbar_S * y_MFG_optimal(j,2)) / (y_MFG_optimal(j,1) + y_MFG_optimal(j,2));
    c_S_follower = [c_S_follower, c_f];
end


model_comparison = false;
% Finally, visualize all of this.
% With default parameters, this corresponds to Cho's Figure 3.
%close all;
reckless = figure;
subplot(2,1,1);
hold on;
plot(t_ref, x_ref(:,1) + x_ref(:,2) + x_ref(:,3), '-',  'Color', [0 0.5 0], 'LineWidth', 2);  % S solid
%plot(sol.x, sol.y(2,:), 'color', [0.9 0.9 0], 'LineWidth', 2);
%plot(sol.x, sol.y(2,:), 'color', [0 0.5 0], 'LineWidth', 2);
%plot(sol.x, sol.y(3,:), 'm-', 'LineWidth', 2);
plot(t_ref, x_ref(:,4) + x_ref(:,5) + x_ref(:,6), '--', 'Color', 'r', 'LineWidth', 2);        % I big dashes
plot(t_ref, x_ref(:,7) + x_ref(:,8) + x_ref(:,9), ':',  'Color', 'b', 'LineWidth', 2);        % R small dashes
%below antiquated
if model_comparison
    plot(t_ref, x_ref(:,1),'g--', 'LineWidth', 1.5);
    plot(t_ref, x_ref(:,2),'r--', 'LineWidth', 1.5);
    plot(t_ref, x_ref(:,3),'b--', 'LineWidth', 1.5);
    plot(t_ref, x_ref(:,4),'k--', 'LineWidth', 1.5);
end
axis([-5, T+5, 0, 1.1]);
ylabel('Population');
xlabel('Time');
title('SIRSD Dynamics')
%legend('S_o', 'S_r', 'I', 'R', 'D');
legend('S', 'I', 'R');
%legend('S_o', 'S_r', 'S_f', 'I', 'R', 'D');
legend('boxoff');

subplot(2,1,2);
plot(tt, cbar_S*ones(size(tt)), '-',  'Color', [0 0.5 0], 'LineWidth', 2);  % c_S = cbar_S solid
hold on;
plot(tt, cbar_I*ones(size(tt)), '--', 'Color', 'r', 'LineWidth', 2);        % cbar_I big dashes
plot(tt, cbar_R*ones(size(tt)), ':',  'Color', 'b', 'LineWidth', 2);        % cbar_R small dashes
axis([-5, T+5, 0, 1.1*cbar_R]);
ylabel('Contact Rate');
xlabel('Time');
title('Contact rate (reckless only)');
set(findall(gcf,'Type','axes'), 'Box','on', 'Layer','top');


figure;
subplot(2,1,1);
hold on;
plot(sol.x, sol.y(1,:),                           '-',  'Color', [0 0.5 0], 'LineWidth', 2);  % S solid
hold on;
%plot(sol.x, sol.y(2,:), 'color', [0.9 0.9 0], 'LineWidth', 2);
%plot(sol.x, sol.y(2,:), 'color', [0 0.5 0], 'LineWidth', 2);
%plot(sol.x, sol.y(3,:), 'm-', 'LineWidth', 2);
plot(sol.x, sol.y(4,:) + sol.y(5,:) + sol.y(6,:), '--', 'Color', 'r', 'LineWidth', 2);        % I big dashes
plot(sol.x, sol.y(7,:) + sol.y(8,:) + sol.y(9,:), ':',  'Color', 'b', 'LineWidth', 2);        % R small dashes
%below antiquated
if model_comparison
    plot(t_ref, x_ref(:,1),'g--', 'LineWidth', 1.5);
    plot(t_ref, x_ref(:,2),'r--', 'LineWidth', 1.5);
    plot(t_ref, x_ref(:,3),'b--', 'LineWidth', 1.5);
    plot(t_ref, x_ref(:,4),'k--', 'LineWidth', 1.5);
end
axis([-5, T+5, 0, 1.1]);
ylabel('Population');
xlabel('Time');
title('SIRSD + MFG Dynamics')
%legend('S_o', 'S_r', 'I', 'R', 'D');
legend('S', 'I', 'R');
%legend('S_o', 'S_r', 'S_f', 'I', 'R', 'D');
legend('boxoff');

subplot(2,1,2);
plot(tt, c_S_MFG_optimal,       '-',  'Color', [0 0.5 0], 'LineWidth', 2);  % c_S^* solid
hold on;
%plot(tt, c_S_follower, 'm-', 'LineWidth', 2);
plot(tt, cbar_I*ones(size(tt)), '--', 'Color', 'r', 'LineWidth', 2);        % cbar_I big dashes
plot(tt, cbar_R*ones(size(tt)), ':',  'Color', 'b', 'LineWidth', 2);        % cbar_R small dashes
axis([-5, T+5, 0, 1.1*cbar_R]);
ylabel('Contact Rate');
xlabel('Time');
title('MFG based contact rate (c*)');
set(findall(gcf,'Type','axes'), 'Box','on', 'Layer','top');


end

function u = u_I(c)
    global b_I;
    global g;
    global a_I;

    u = ((b_I - c).*c).^g - a_I;
end

function u = u_R(c)
    global b_R;
    global g;
    global a_R;

    u = ((b_R - c).*c).^g - a_R;
end

function u = u_S(c)
    global b_S;
    global g;
    global a_S;

    u = ((b_S - c).*c).^g - a_S;
end


%transition rates between behavioral groups
function z = lambda_matrix(uo, ur, I)
    global eta;
    z = zeros(3,3);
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
global ubar_S;
global freqInfections;

S_o= y(1);
S_r = y(2);
S_f = y(3);
I = y(4) + y(5) + y(6);
R = y(7) + y(8) + y(9);
D = y(10);
V_S_o = y(11);
V_S_r = y(12);
V_S_f = y(13);
V_I_o = y(14);

V_diff = V_S_o * ones(3, 1) - [V_S_o; V_S_r; V_S_f];

lambda1 = @(c) [1, 0, 0] * lambda_matrix(u_S(c), ubar_S, I);

if freqInfections
    %folower contact rate (function the same regardless of whether followers see themselves)
    c_f = @(c) (c * S_o + cbar_S * S_r) / (S_o + S_r);
    % TODO: modify for value function with followers
    % TODO: rewrite in terms of pMeetInfects
    
    % When ALL Susceptible Optimizers use c, the per-contact infection
    % probability is p(c) = beta * cbar_I * I / (a * c + K), since
    % c * S_o + cbar_S * S_r + c_f(c) * S_f + cbar_I * I + cbar_R * R = a * c + K.
    w = 1 + S_f / (S_o + S_r);
    a = w * S_o;
    K = w * cbar_S * S_r + cbar_I * I + cbar_R * R;

    % A single Optimizer cannot influence p, so the Nash condition is
    % u_S'(c) = p(c) * (V_S_o - V_I_o) + (switching terms), NOT d/dc of c * p(c).
    % infection_term is the antiderivative of p(c), so maximizing
    % the function below recovers exactly that condition.
    if a > 0 && K > 0
        infection_term = @(c) beta * cbar_I * I / a * log1p(a * c / K);
    else
        % a = 0 (no other Susceptible Optimizers): p does not depend on c
        infection_term = @(c) c * beta * cbar_I * I / (c * S_o + cbar_S * S_r + c_f(c) * S_f + cbar_I * I + cbar_R * R);
    end

    func = @(c) -(u_S(c) - infection_term(c) * (V_S_o - V_I_o) ...
        - dot(lambda1(c), V_diff));
else

    coeff = beta * cbar_I * (V_S_o- V_I_o) * I;
    func = @(c) -(u_S(c) - coeff*c - dot(lambda1(c), V_diff));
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
global ubar_S;
global c_prescribed;
global delta;
global gamma;
global freqInfections;


S_o = x(1);
S_r = x(2);
S_f = x(3);
I_o = x(4);
I_r = x(5);
I_f = x(6);
R_o = x(7);
R_r = x(8);
R_f = x(9);
D = x(10);

pop_mat = [S_o S_r S_f; I_o I_r I_f; R_o R_r R_f];


I = I_o + I_r + I_f;
R = R_o + R_r + R_f;

c_star_current = c_prescribed(t,x);
assert((S_o + S_r)>0);
c_f = (c_star_current * S_o + cbar_S * S_r) / (S_o + S_r);

if freqInfections
    pRandomMeetInfects = beta * (cbar_I * I/ (c_star_current * S_o + cbar_S * S_r + c_f * S_f + cbar_I * I + cbar_R * R)); 
else
    pRandomMeetInfects = beta * cbar_I * I;
end

lambda = lambda_matrix(u_S(c_star_current), ubar_S, I);

dS_o = - pRandomMeetInfects * c_star_current * S_o + gamma * R_o - sum(lambda(1,:))*S_o + dot(lambda(:,1),pop_mat(1,:));
dS_r = - pRandomMeetInfects * cbar_S * S_r + gamma * R_r - sum(lambda(2,:))*S_r + dot(lambda(:,2),pop_mat(1,:));
dS_f = - pRandomMeetInfects * c_f * S_f + gamma * R_f - sum(lambda(3,:))*S_f + dot(lambda(:,3),pop_mat(1,:));

dI_o = pRandomMeetInfects * c_star_current * S_o - mu * I_o - delta(I) * I_o - sum(lambda(1,:))*I_o + dot(lambda(:,1),pop_mat(2,:));
dI_r = pRandomMeetInfects * cbar_S * S_r - mu * I_r - delta(I) * I_r - sum(lambda(2,:))*I_r + dot(lambda(:,2),pop_mat(2,:)); 
dI_f = pRandomMeetInfects * c_f * S_f - mu * I_f - delta(I) * I_f - sum(lambda(3,:))*I_f + dot(lambda(:,3),pop_mat(2,:));

dR_o = mu * I_o - gamma * R_o - sum(lambda(1,:))*R_o + dot(lambda(:,1),pop_mat(3,:));
dR_r = mu * I_r - gamma * R_r - sum(lambda(2,:))*R_r + dot(lambda(:,2),pop_mat(3,:));
dR_f = mu * I_f - gamma * R_f - sum(lambda(3,:))*R_f + dot(lambda(:,3),pop_mat(3,:));

dD = delta(I) * I;

dxdt = [dS_o, dS_r, dS_f, dI_o, dI_r, dI_f, dR_o, dR_r, dR_f, dD]';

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
global ubar_S;
global ubar_I;
global ubar_R;
global ref_SIR_traj_interp;
global u_S;
global freqInfections;

y = [ref_SIR_traj_interp(t), z']';
c_star_current = c_star(t,y);

S_o = y(1);
S_r = y(2);
S_f = y(3);
I_o = y(4);
I_r = y(5);
I_f = y(6);
R_o = y(7);
R_r = y(8);
R_f = y(9);
D = y(10);

I = I_o + I_r + I_f;
R = R_o + R_r + R_f;

V_S_o = z(1);
V_S_r = z(2);
V_S_f = z(3);
V_I_o = z(4);
V_I_r = z(5);
V_I_f = z(6);
V_R_o = z(7);
V_R_r = z(8);
V_R_f = z(9);

c_f = (c_star_current * S_o + cbar_S * S_r) / (S_o + S_r);

if freqInfections
    pRandomMeetInfects = beta * cbar_I * I / ...
        (c_star_current * S_o + cbar_S * S_r + c_f * S_f + cbar_I * I + cbar_R * R);
else
    pRandomMeetInfects = beta * cbar_I * I;
end

lambda = lambda_matrix(u_S(c_star_current), ubar_S, I);

dV_S_o = - (u_S(c_star_current) - pRandomMeetInfects * c_star_current * (V_S_o - V_I_o) - dot(lambda(1,:), [0, V_S_o - V_S_r, V_S_o - V_S_f]));
dV_S_r = - (ubar_S - pRandomMeetInfects * cbar_S * (V_S_r - V_I_r) - dot(lambda(2,:), [V_S_r - V_S_o, 0, V_S_r - V_S_f]));
dV_S_f = - (u_S(c_f) - pRandomMeetInfects * c_f * (V_S_f - V_I_f) - dot(lambda(3,:), [V_S_f - V_S_o, V_S_f - V_S_r, 0]));

dV_I_o = - (ubar_I + mu * (V_R_o - V_I_o) + delta(I) * (V_D(t) - V_I_o) - dot(lambda(1,:), [0, V_I_o - V_I_r, V_I_o - V_I_f]));
dV_I_r = - (ubar_I + mu * (V_R_r - V_I_r) + delta(I) * (V_D(t) - V_I_r) - dot(lambda(2,:), [V_I_r - V_I_o, 0, V_I_r - V_I_f]));
dV_I_f = - (ubar_I + mu * (V_R_f - V_I_f) + delta(I) * (V_D(t) - V_I_f) - dot(lambda(3,:), [V_I_f - V_I_o, V_I_f - V_I_r, 0]));

dV_R_o = - (ubar_R + gamma * (V_S_o - V_R_o) - dot(lambda(1,:), [0, V_R_o - V_R_r, V_R_o - V_R_f]));
dV_R_r = - (ubar_R + gamma * (V_S_r - V_R_r) - dot(lambda(2,:), [V_R_r - V_R_o, 0, V_R_r - V_R_f]));
dV_R_f = - (ubar_R + gamma * (V_S_f - V_R_f) - dot(lambda(3,:), [V_R_f - V_R_o, V_R_f - V_R_r, 0]));


dzdt = [dV_S_o, dV_S_r, dV_S_f, dV_I_o, dV_I_r, dV_I_f, dV_R_o, dV_R_r, dV_R_f]';
end


function dydt = SIRSD_MFG(t, y)

global mu;
global beta;
global delta;
global gamma;
global cbar_R;
global cbar_I;
global cbar_S;
global ubar_S;
global ubar_I;
global ubar_R;
global u_S;
global freqInfections;


S_o = y(1);
S_r = y(2);
S_f = y(3);
I_o = y(4);
I_r = y(5);
I_f = y(6);
R_o = y(7);
R_r = y(8);
R_f = y(9);
D = y(10);
V_S_o= y(11);
V_S_r = y(12);
V_S_f= y(13);
V_I_o = y(14);
V_I_r= y(15);
V_I_f = y(16);
V_R_o = y(17);
V_R_r= y(18);
V_R_f = y(19);

I = I_o + I_r + I_f;
R = R_o + R_r + R_f;

pop_mat = [S_o S_r S_f; I_o I_r I_f; R_o R_r R_f];

c_star_current = c_star(t,y);
assert((S_o + S_r)>0);
c_f = (c_star_current * S_o + cbar_S * S_r) / (S_o + S_r);

if freqInfections
    pRandomMeetInfects = beta * cbar_I * I / (c_star_current * S_o + cbar_S * S_r + c_f * S_f + cbar_I * I + cbar_R * R);
else
    pRandomMeetInfects = beta * cbar_I * I;
end

lambda = lambda_matrix(u_S(c_star_current), ubar_S, I);

dS_o = - pRandomMeetInfects * c_star_current * S_o + gamma * R_o - sum(lambda(1,:))*S_o + dot(lambda(:,1),pop_mat(1,:));
dS_r = - pRandomMeetInfects * cbar_S * S_r + gamma * R_r - sum(lambda(2,:))*S_r + dot(lambda(:,2),pop_mat(1,:));
dS_f = - pRandomMeetInfects * c_f * S_f + gamma * R_f - sum(lambda(3,:))*S_f + dot(lambda(:,3),pop_mat(1,:));

dI_o = pRandomMeetInfects * c_star_current * S_o - mu * I_o - delta(I) * I_o - sum(lambda(1,:))*I_o + dot(lambda(:,1),pop_mat(2,:));
dI_r = pRandomMeetInfects * cbar_S * S_r - mu * I_r - delta(I) * I_r - sum(lambda(2,:))*I_r + dot(lambda(:,2),pop_mat(2,:)); 
dI_f = pRandomMeetInfects * c_f * S_f - mu * I_f - delta(I) * I_f - sum(lambda(3,:))*I_f + dot(lambda(:,3),pop_mat(2,:));

dR_o = mu * I_o - gamma * R_o - sum(lambda(1,:))*R_o + dot(lambda(:,1),pop_mat(3,:));
dR_r = mu * I_r - gamma * R_r - sum(lambda(2,:))*R_r + dot(lambda(:,2),pop_mat(3,:));
dR_f = mu * I_f - gamma * R_f - sum(lambda(3,:))*R_f + dot(lambda(:,3),pop_mat(3,:));

dD = delta(I) * I;

dV_S_o = - (u_S(c_star_current) - pRandomMeetInfects * c_star_current * (V_S_o- V_I_o) - dot(lambda(1,:), [0, V_S_o - V_S_r, V_S_o - V_S_f]));
dV_S_r = - (ubar_S - pRandomMeetInfects * cbar_S * (V_S_r - V_I_r) - dot(lambda(2,:), [V_S_r - V_S_o, 0, V_S_r - V_S_f]));
dV_S_f = - (u_S(c_f) - pRandomMeetInfects * c_f * (V_S_f - V_I_f) - dot(lambda(3,:), [V_S_f - V_S_o, V_S_f - V_S_r, 0]));

dV_I_o = - (ubar_I + mu * (V_R_o - V_I_o) + delta(I) * (V_D(t) - V_I_o) - dot(lambda(1,:), [0, V_I_o - V_I_r, V_I_o - V_I_f]));
dV_I_r = - (ubar_I + mu * (V_R_r - V_I_r) + delta(I) * (V_D(t) - V_I_r) - dot(lambda(2,:), [V_I_r - V_I_o, 0, V_I_r - V_I_f]));
dV_I_f = - (ubar_I + mu * (V_R_f - V_I_f) + delta(I) * (V_D(t) - V_I_f) - dot(lambda(3,:), [V_I_f - V_I_o, V_I_f - V_I_r, 0]));

dV_R_o = - (ubar_R + gamma * (V_S_o - V_R_o) - dot(lambda(1,:), [0, V_R_o - V_R_r, V_R_o - V_R_f]));
dV_R_r = - (ubar_R + gamma * (V_S_r - V_R_r) - dot(lambda(2,:), [V_R_r - V_R_o, 0, V_R_r - V_R_f]));
dV_R_f = - (ubar_R + gamma * (V_S_f - V_R_f) - dot(lambda(3,:), [V_R_f - V_R_o, V_R_f - V_R_r, 0]));

dydt = [dS_o, dS_r, dS_f, dI_o, dI_r, dI_f, dR_o, dR_r, dR_f, dD, dV_S_o, dV_S_r, dV_S_f, dV_I_o, dV_I_r, dV_I_f, dV_R_o, dV_R_r, dV_R_f]';

end


function res = boundary_cond(y_0,y_T)
global xi;
global rho_r;
global rho_f;

res = [ 
    y_0(1) - (1 - rho_r - rho_f) * (1 - xi)       % start with almost all in S
    y_0(2) - rho_r * (1 - xi)             % proportion rho_r in reckless group
    y_0(3) - rho_f * (1 - xi)             % proportion rho_f in follower group
    y_0(4) - xi * (1 - rho_r - rho_f)             % the rest in I split among o, r, f
    y_0(5) - xi * rho_r                   
    y_0(6) - xi * rho_f
    y_0(7)                  % nobody in R among optimizers
    y_0(8)                  % """ reckless
    y_0(9)                  % """ followers
    y_0(10)                 % nobody in D
    y_T(11)                 % and no terminal penalty for S_o
    y_T(12)                 % V_S_r
    y_T(13)                 % V_S_f
    y_T(14)                 % and no terminal penalty for I_o
    y_T(15)                 % V_I_r
    y_T(16)                 % V_I_f
    y_T(17)                 % and no terminal penalty for R_o
    y_T(18)                 % V_R_r
    y_T(19)                 % V_R_f
    ];
end

