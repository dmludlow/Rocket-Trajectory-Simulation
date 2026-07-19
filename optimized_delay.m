clc; clear; close all;
addpath('Engines');

%% Configuration
design_base = configure();
delay_test_vals = 0:0.1:5; % Test 0 to 4 seconds
apogees_ft = zeros(size(delay_test_vals));
m2ft = 3.28084;

fprintf('Running Delay Optimization Sweep...\n');

%% Sweep Loop
for i = 1:length(delay_test_vals)
    % 1. Update design with current delay
    design = design_base;
    design.s1_stage_delay = delay_test_vals(i);
    
    % 2. Initialize
    [stage1, stage2, ~, ~] = init_rocket(design);
    X0 = zeros(14, 1); 
    pitch_deg = 90 - design.launch_angle_deg;
    yaw_deg = design.launch_azimuth_deg;
    theta = deg2rad(pitch_deg); psi = deg2rad(yaw_deg); phi = 0;
    
    q0 = cos(phi/2)*cos(theta/2)*cos(psi/2) + sin(phi/2)*sin(theta/2)*sin(psi/2);
    q1 = sin(phi/2)*cos(theta/2)*cos(psi/2) - cos(phi/2)*sin(theta/2)*sin(psi/2);
    q2 = cos(phi/2)*sin(theta/2)*cos(psi/2) + sin(phi/2)*cos(theta/2)*sin(psi/2);
    q3 = cos(phi/2)*cos(theta/2)*sin(psi/2) - sin(phi/2)*sin(theta/2)*cos(psi/2);
    X0(7:10) = [q0; q1; q2; q3];
    X0(14) = stage1.initial_mass;

    % 3. Run Ascent Phases (No Recovery)
    % Rail
    options1 = odeset('Events', @(t, X) rail_event(t, X, stage1), 'RelTol', 1e-6, 'AbsTol', 1e-9);
    [t1, X1] = ode45(@(t, X) rocket_ode(t, X, stage1), [0, design.sim_time], X0, options1);
    
    % S1 Burnout
    t_rail = t1(end); X0_2 = X1(end, :)';
    options2 = odeset('Events', @(t, X) s1_burnout_event(t, X, stage1), 'RelTol', 1e-6, 'AbsTol', 1e-9);
    [t2, X2] = ode45(@(t, X) rocket_ode(t, X, stage1), [t_rail, design.sim_time], X0_2, options2);
    
    % Coast to S2 Ignition
    t_s1_burnout = t2(end); 
    X0_3 = X2(end, :)'; 
    X0_3(14) = stage2.initial_mass;
    
    stage2_coast = stage2; 
    stage2_coast.thrust = zeros(size(stage2.thrust)); 
    stage2_coast.m_dot = zeros(size(stage2.m_dot));
    
    t_ignition = design.s1_stage_delay;
    options3 = odeset('Events', @(t, X) s2_ignition_event(t, X, t_ignition), 'RelTol', 1e-6, 'AbsTol', 1e-9);
    
    if t_s1_burnout < t_ignition
        [t3, X3] = ode45(@(t, X) rocket_ode(0, X, stage2_coast), [t_s1_burnout, t_ignition], X0_3, options3);
    else
        t3 = t_s1_burnout; X3 = X0_3'; t_ignition = t_s1_burnout;
    end
    
    % S2 Burn
    t_ign_actual = t3(end); X0_4 = X3(end, :)';
    options4 = odeset('Events', @(t, X) s2_burnout_event(t, X, t_ign_actual, stage2), 'RelTol', 1e-6, 'AbsTol', 1e-9);
    [t4, X4] = ode45(@(t, X) rocket_ode(t - t_ign_actual, X, stage2), [t_ign_actual, design.sim_time], X0_4, options4);
    
    % S2 Coast to Apogee
    t_s2_burnout = t4(end); X0_5 = X4(end, :)';
    options5 = odeset('Events', @apogee_event, 'RelTol', 1e-6, 'AbsTol', 1e-9);
    t_dry = max(stage2.time);
    [t5, X5] = ode45(@(t, X) rocket_ode(t_dry, X, stage2), [t_s2_burnout, design.sim_time], X0_5, options5);
    
    % 4. Record Max Altitude
    X_sustainer = [X1; X2; X3; X4; X5];
    apogees_ft(i) = max(-X_sustainer(:,3)) * m2ft; 
end

%% Plot and Output
[max_apogee, max_idx] = max(apogees_ft);
optimal_delay = delay_test_vals(max_idx);

fprintf('\nOptimization Complete.\n');
fprintf('Optimal S1-to-S2 Delay: %.2f seconds\n', optimal_delay);
fprintf('Maximum Apogee:         %.2f ft\n\n', max_apogee);

figure('Name', 'Delay Optimization', 'Color', 'w');
plot(delay_test_vals, apogees_ft, '-ok', 'LineWidth', 1.5, 'MarkerFaceColor', 'b');
xline(optimal_delay, '--r', 'Optimal Delay');
xlabel('S1 Burnout to S2 Ignition Delay (s)');
ylabel('Sustainer Apogee (ft)');
title('Staging Delay vs Apogee');
grid on;

%% Required Event Functions
function [value, isterminal, direction] = rail_event(t, X, rocket)
    value = norm(X(1:3)) - rocket.rail_length;
    isterminal = 1;  direction = 1;
end
function [value, isterminal, direction] = s1_burnout_event(t, X, rocket)
    value = t - max(rocket.time); 
    isterminal = 1;  direction = 1;
end
function [value, isterminal, direction] = s2_ignition_event(t, X, delay)
    value = t - delay;
    isterminal = 1;  direction = 1;
end
function [value, isterminal, direction] = s2_burnout_event(t, X, t_ign, rocket)
    value = t - (t_ign + max(rocket.time));
    isterminal = 1;  direction = 1;
end
function [value, isterminal, direction] = apogee_event(t, X)
    q0 = X(7); q1 = X(8); q2 = X(9); q3 = X(10);
    DCM = [q0^2+q1^2-q2^2-q3^2, 2*(q1*q2 - q0*q3),   2*(q1*q3 + q0*q2);
           2*(q1*q2 + q0*q3),   q0^2-q1^2+q2^2-q3^2, 2*(q2*q3 - q0*q1);
           2*(q1*q3 - q0*q2),   2*(q2*q3 + q0*q1),   q0^2-q1^2-q2^2+q3^2];
    velocity = [X(4); X(5); X(6)];
    position_dot = DCM * velocity;
    value = position_dot(3); 
    isterminal = 1;  direction = 1; 
end