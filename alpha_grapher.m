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

Sweeps the optimizer to reckless switching coefficient alpha with switching between optimizers and reckless.
For each alpha in alpha_vals: solves a reference forward ODE, a backward value ODE,
then a coupled forward–backward TPBVP (bvp5c) for the MFG equilibrium, and plots
how infection, optimizer contact, switching intensity, and meeting hazard vary with alpha.

Primary outputs created by running this file:
  - plots figrue 13 in the manuscript
  - One bvp5c solve per alpha
  - Figures:
      * inf         : total infected I(t)=I_o+I_r+I_f
      * cont        : optimizer contact policy c^*(t) for S_o
      * switch_rate : the rate of switching from optimizer to reckless
      * pmeet_fig   : the probability that a contact with a random person in the population will cause infection for a susceptible
  - Colorbars provided

Parameters:
    alpha_vals : List of alpha values to sweep
    eta        : Base scale for optimizer to reckless switch rate
    alpha      : Current sweep value (global) for exponent on optimizer to
    reckless switching

    T          : Planning horizon / simulation window
    xi         : Initial infected fraction
    rho_r      : Initial reckless share in S (and used to split initial I)
    rho_f      : Initial follower share in S (and used to split initial I)
    gamma      : Immunity loss rate (R -> S)
    mu         : Recovery rate (I -> R)
    beta       : Probability of infection for suceptible upon contact with infected
    freqInfections : Toggle infection type (true = frequency dependent meeting hazard; false = density dependent)
    delta(I)   : Death rate for infected (I -> D)

    ubar_D     : Death penalty level used in V_D(t); more negative increases fear of death
    future_death_discounting_rate : Discount rate applied to death penalty over time (typically 0)

    b_S,b_R,b_I : Utility curvature/location parameters; set interior contact maximizers cbar_z = b_z/2
    a_S,a_R,a_I : Baseline utility levels per group
    g           : Utility exponent
    cbar_S   : Baseline stubborn susceptible contact rate / utility maximizing contact rate for susceptible individuals
    cbar_I   : Constant utility maximizing contact rate for infected individuals
    cbar_R   : Constant utility maximizing contact rate for recovered (immune) individuals
    c_prescribed(t,x) : Baseline (non-strategic) contact policy used to generate reference trajectory and BVP initial guess

State ordering used throughout:
  Population states: [S_o, S_r, S_f, I_o, I_r, I_f, R_o, R_r, R_f, D]
  Value states:      [V_S_o, V_S_r, V_S_f, V_I_o, V_I_r, V_I_f, V_R_o, V_R_r, V_R_f]
  Full BVP state y:  [S_o,S_r,S_f,I_o,I_r,I_f,R_o,R_r,R_f,D,V_S_o,V_S_r,V_S_f,V_I_o,V_I_r,V_I_f,V_R_o,V_R_r,V_R_f]
%}
function alpha_grapher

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

global eta; %coefficient on O -> R transitions
eta = 1/30;
global alpha; %exponent on O -> R transitions

global xi;          % fraction of initially Infecteds
xi = 0.005;  %corresponds to Fig. 3 in Cho's paper
% xi = 0.7;  %corresponds to Fig. 5(a) in Cho's paper

global rho_r;         % initial fraction of reckless Susceptibles
rho_r = 0.5;

global rho_f;         % initial fraction of follower Susceptiblesr
rho_f = 0;

global gamma;     %Rate of loss of resistance
gamma = 1 / 90;
%gamma = 0;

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


delta_1 = 1e-3;
delta_2 = 2e-3;
delta_left_cutoff = 0.15;
delta_right_cutoff = 0.25;
%Cubic polynomial with floor, cieling
t = @(I) max(0, min(1, (I - delta_left_cutoff) / (delta_right_cutoff - delta_left_cutoff)));
delta = @(I) delta_1 + (delta_2 - delta_1) * (t(I)^2 * (3 - 2*t(I)));


T=365;
T=100;

future_death_discounting_rate = 0;
ubar_D = -1e2;  %death penalty
%ubar_D = 0;


c_prescribed = @(t,y) cbar_R;

alpha_vals = [0, 1, 2, 5, 10, 20, 30, 50, 100, 200, 500];

switch_rate = figure;
hold on;
set(gcf,'Position',[100 100 560 200]);

cont = figure;
hold on;

set(gcf,'Position',[100 100 560 200]);


inf = figure;
hold on;

set(gcf,'Position',[100 100 560 200]);

pmeet_fig = figure;
hold on;
set(gcf,'Position',[100 100 560 200]);

cmap_full = viridis(256);
cmap = cmap_full(32:20:232, :);

for i = 1:length(alpha_vals)
    alpha = alpha_vals(i)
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
    
    % now formulate & solve the TPBVP for the MFG version, where S_o people adjust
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
    
    figure(inf);
    plot(sol.x, sol.y(4,:) + sol.y(5,:) + sol.y(6,:), 'LineWidth', 2, 'Color', cmap(i,:));
    
    figure(cont);
    plot(tt, c_S_MFG_optimal, 'LineWidth', 2, 'Color', cmap(i,:));
    
    Ivec = sum(y_MFG_optimal(:,4:6), 2);        
    uo   = u_S(c_S_MFG_optimal(:));         
    ur   = ubar_S;
    
    z12  = eta * (1 - Ivec) .* (1+alpha*(ur - uo));      % lambda_{1,2}(t)
    
    figure(switch_rate);
    plot(tt, z12, 'LineWidth', 2, 'Color', cmap(i,:));

    pMeet_vec = zeros(size(tt));
    for j = 1:length(tt)
        S_o = y_MFG_optimal(j,1);
        S_r = y_MFG_optimal(j,2);
        S_f = y_MFG_optimal(j,3);
        I   = sum(y_MFG_optimal(j,4:6));
        R   = sum(y_MFG_optimal(j,7:9));
        c   = c_S_MFG_optimal(j);
        pMeet_vec(j) = pRandomMeetInfects(c, S_o, S_r, S_f, I, R);
        %pMeet_vec(j) = c * S_o + cbar_S * S_r + c_f * S_f + cbar_I * I + cbar_R * R;
    end

    figure(pmeet_fig);
    plot(tt, pMeet_vec, 'LineWidth', 2, 'Color', cmap(i,:));

end

figure(pmeet_fig);
colormap(cmap);
cb = colorbar('TicksMode', 'manual');
%clim([0.5, length(alpha_vals)+0.5]);
caxis([0.5, length(alpha_vals)+0.5]);
cb.Ticks = 1:length(alpha_vals);
cb.TickLabels = alpha_vals;
cb.Label.String = '\alpha value';
xlabel('Time');
xlim([0 T]);
ylabel('pRandomMeetInfects');
title('Probability a Random Contact Causes Infection');
set(findall(gcf,'Type','axes'), 'Box','on', 'Layer','top');


figure(switch_rate);
colormap(cmap);                     % use sliced discrete colormap
cb = colorbar('TicksMode', 'manual');

% Force colorbar to show discrete blocks
%clim([0.5, length(alpha_vals)+  0.5]);  % Centers each color block on an integer
caxis([0.5, length(alpha_vals)+  0.5]);  % Centers each color block on an integer
cb.Ticks = 1:length(alpha_vals);

% Label each tick as a fraction

fraction_labels = alpha_vals;
cb.TickLabels = fraction_labels;
cb.Label.String = '\alpha value';

% Label axes
xlabel('Time');
xlim([0 T]);
ylabel('Switching Rate');
title('Switching Rate from Optimizer to Reckless');
set(findall(gcf,'Type','axes'), 'Box','on', 'Layer','top');


figure(cont);
colormap(cmap);                     % use sliced discrete colormap
cb = colorbar('TicksMode', 'manual');

% Force colorbar to show discrete blocks
%clim([0.5, length(alpha_vals)+  0.5]);  % Centers each color block on an integer
caxis([0.5, length(alpha_vals)+  0.5]);  % Centers each color block on an integer
cb.Ticks = 1:length(alpha_vals);


cb.TickLabels = alpha_vals;
cb.Label.String = '\alpha value';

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
%clim([0.5, length(alpha_vals)+  0.5]);  % Centers each color block on an integer
caxis([0.5, length(alpha_vals)+  0.5]);  % Centers each color block on an integer
cb.Ticks = 1:length(alpha_vals);

cb.TickLabels = fraction_labels;
cb.Label.String = '\alpha value';

% Label axes
xlabel('Time');
xlim([0 T]);
ylabel('Infected Population');
ylim([0 1]);
title('MFG + SIRSD Dynamics');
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
    global alpha;

    %full switching between o and r
    z = [0, eta * (1 - I) * (1+alpha * (ur - uo)), 0; 1/30, 0, 0; 0, 0, 0];


    %constant switching between o and r
    %z = [0, eta, 0; 1/30, 0, 0; 0, 0, 0];

    %no switching
    %z = zeros(3,3);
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

function p = pRandomMeetInfects(c_S, S_o, S_r, S_f, I, R)
    % Probability a random encounter leads to getting Infected
    global beta cbar_I cbar_S cbar_R freqInfections;

    if S_o + S_r <= 0
        % no optimizers/reckless left: define c_f safely
        c_f = 0;
    else
        c_f = (c_S * S_o + cbar_S * S_r) / (S_o + S_r);
    end

    if freqInfections
        denom = c_S * S_o + cbar_S * S_r + c_f * S_f + cbar_I * I + cbar_R * R;
        p     = beta * cbar_I * I / denom;
    else
        p     = beta * cbar_I * I;
    end
end


function best_c_S = c_star(t, y)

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
V_S_o = y(11);
V_S_r = y(12);
V_S_f = y(13);
V_I_o = y(14);

V_diff = V_S_o * ones(3, 1) - [V_S_o; V_S_r; V_S_f];

lambda1 = @(c) [1, 0, 0] * lambda_matrix(u_S(c), ubar_S, I);

if freqInfections
    % follower contact rate
    c_f = @(c) (c * S_o + cbar_S * S_r) / (S_o + S_r);

    % pMeet = beta * cbar_I * I / denom as implemented in pRandomMeetInfects.
    % When ALL Susceptible Optimizers use c, denom = a * c + K.
    if S_o + S_r > 0
        w = 1 + S_f / (S_o + S_r);
    else
        w = 1;
    end
    a = w * S_o;
    K = w * cbar_S * S_r + cbar_I * I + cbar_R * R;

    % A single Optimizer cannot influence pMeet, so the Nash condition is
    % u_S'(c) = pMeet(c) * (V_S_o - V_I_o) + (switching terms), NOT d/dc of c * pMeet(c).
    % infection_term is the antiderivative of pMeet(c), so maximizing
    % the function below recovers exactly that condition.
    if a > 0 && K > 0
        infection_term = @(c) beta * cbar_I * I / a * log1p(a * c / K);
    else
        % a = 0 (no other Susceptible Optimizers): pMeet does not depend on c
        infection_term = @(c) c .* pRandomMeetInfects(c, S_o, S_r, S_f, I, R);
    end

    func = @(c) -( ...
       u_S(c) ...
       - infection_term(c) .* (V_S_o - V_I_o) ...
       - dot(lambda1(c), V_diff) ...
    );
else
    coeff = beta * cbar_I * (V_S_o - V_I_o) * I;
    func = @(c) -(u_S(c) - coeff*c - dot(lambda1(c), V_diff));
end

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
    pMeet = pRandomMeetInfects(c_star_current, S_o, S_r, S_f, I, R);
else
    pMeet = beta * cbar_I * I;
end

lambda = lambda_matrix(u_S(c_star_current), ubar_S, I);

dS_o = - pMeet * c_star_current * S_o + gamma * R_o - sum(lambda(1,:))*S_o + dot(lambda(:,1),pop_mat(1,:));
dS_r = - pMeet * cbar_S * S_r + gamma * R_r - sum(lambda(2,:))*S_r + dot(lambda(:,2),pop_mat(1,:));
dS_f = - pMeet * c_f * S_f + gamma * R_f - sum(lambda(3,:))*S_f + dot(lambda(:,3),pop_mat(1,:));

dI_o = pMeet * c_star_current * S_o - mu * I_o - delta(I) * I_o - sum(lambda(1,:))*I_o + dot(lambda(:,1),pop_mat(2,:));
dI_r = pMeet * cbar_S * S_r - mu * I_r - delta(I) * I_r - sum(lambda(2,:))*I_r + dot(lambda(:,2),pop_mat(2,:)); 
dI_f = pMeet * c_f * S_f - mu * I_f - delta(I) * I_f - sum(lambda(3,:))*I_f + dot(lambda(:,3),pop_mat(2,:));

dR_o = mu * I_o - gamma * R_o - sum(lambda(1,:))*R_o + dot(lambda(:,1),pop_mat(3,:));
dR_r = mu * I_r - gamma * R_r - sum(lambda(2,:))*R_r + dot(lambda(:,2),pop_mat(3,:));
dR_f = mu * I_f - gamma * R_f - sum(lambda(3,:))*R_f + dot(lambda(:,3),pop_mat(3,:));

dD = delta(I) * I;

dxdt = [dS_o, dS_r, dS_f, dI_o, dI_r, dI_f, dR_o, dR_r, dR_f, dD]';

end

function dxdt = SIRSD_only_orig(t, x)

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
    pMeet = pRandomMeetInfects(c_star_current, S_o, S_r, S_f, I, R);
else
    pMeet = beta * cbar_I * I;
end

dS_o = - pMeet * c_star_current * S_o + gamma * R_o;
dS_r = - pMeet * cbar_S * S_r + gamma * R_r;
dS_f = - pMeet * c_f * S_f + gamma * R_f;

dI_o = pMeet * c_star_current * S_o - mu * I_o - delta(I) * I_o;
dI_r = pMeet * cbar_S * S_r - mu * I_r - delta(I) * I_r; 
dI_f = pMeet * c_f * S_f - mu * I_f - delta(I) * I_f;

dR_o = mu * I_o - gamma * R_o;
dR_r = mu * I_r - gamma * R_r;
dR_f = mu * I_f - gamma * R_f;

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
   % pRandomMeetInfects = beta * cbar_I * I / ...
       % (c_star_current * S_o + cbar_S * S_r + c_f * S_f + cbar_I * I + cbar_R * R);
    pMeet = pRandomMeetInfects(c_star_current, S_o, S_r, S_f, I, R);

else
    pMeet = beta * cbar_I * I;
end

lambda = lambda_matrix(u_S(c_star_current), ubar_S, I);

%TODO: rewrite the following to use the popmat?

dV_S_o = - (u_S(c_star_current) - pMeet * c_star_current * (V_S_o - V_I_o) - dot(lambda(1,:), [0, V_S_o - V_S_r, V_S_o - V_S_f]));
dV_S_r = - (ubar_S - pMeet * cbar_S * (V_S_r - V_I_r) - dot(lambda(2,:), [V_S_r - V_S_o, 0, V_S_r - V_S_f]));
dV_S_f = - (u_S(c_f) - pMeet * c_f * (V_S_f - V_I_f) - dot(lambda(3,:), [V_S_f - V_S_o, V_S_f - V_S_r, 0]));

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
    %pRandomMeetInfects = beta * cbar_I * I / (c_star_current * S_o + cbar_S * S_r + c_f * S_f + cbar_I * I + cbar_R * R);
    pMeet = pRandomMeetInfects(c_star_current, S_o, S_r, S_f, I, R);
else
    pMeet = beta * cbar_I * I;
end

lambda = lambda_matrix(u_S(c_star_current), ubar_S, I);

dS_o = - pMeet * c_star_current * S_o + gamma * R_o - sum(lambda(1,:))*S_o + dot(lambda(:,1),pop_mat(1,:));
dS_r = - pMeet * cbar_S * S_r + gamma * R_r - sum(lambda(2,:))*S_r + dot(lambda(:,2),pop_mat(1,:));
dS_f = - pMeet * c_f * S_f + gamma * R_f - sum(lambda(3,:))*S_f + dot(lambda(:,3),pop_mat(1,:));

dI_o = pMeet * c_star_current * S_o - mu * I_o - delta(I) * I_o - sum(lambda(1,:))*I_o + dot(lambda(:,1),pop_mat(2,:));
dI_r = pMeet * cbar_S * S_r - mu * I_r - delta(I) * I_r - sum(lambda(2,:))*I_r + dot(lambda(:,2),pop_mat(2,:)); 
dI_f = pMeet * c_f * S_f - mu * I_f - delta(I) * I_f - sum(lambda(3,:))*I_f + dot(lambda(:,3),pop_mat(2,:));

dR_o = mu * I_o - gamma * R_o - sum(lambda(1,:))*R_o + dot(lambda(:,1),pop_mat(3,:));
dR_r = mu * I_r - gamma * R_r - sum(lambda(2,:))*R_r + dot(lambda(:,2),pop_mat(3,:));
dR_f = mu * I_f - gamma * R_f - sum(lambda(3,:))*R_f + dot(lambda(:,3),pop_mat(3,:));

dD = delta(I) * I;

%TODO: rewrite the following to use the popmat?

dV_S_o = - (u_S(c_star_current) - pMeet * c_star_current * (V_S_o- V_I_o) - dot(lambda(1,:), [0, V_S_o - V_S_r, V_S_o - V_S_f]));
dV_S_r = - (ubar_S - pMeet * cbar_S * (V_S_r - V_I_r) - dot(lambda(2,:), [V_S_r - V_S_o, 0, V_S_r - V_S_f]));
dV_S_f = - (u_S(c_f) - pMeet * c_f * (V_S_f - V_I_f) - dot(lambda(3,:), [V_S_f - V_S_o, V_S_f - V_S_r, 0]));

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

