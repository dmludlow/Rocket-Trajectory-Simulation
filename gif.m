% Using NED scalar first quaternion reference frame
% All units are SI units

clc; clear; close all;

addpath('Engines');

%% Parameter Initialization
% Load configurations
design = configure();
[stage1, stage2, s1_recovery, s2_recovery] = init_rocket(design);

% Initial state vector
% X = [x, y, z, u, v, w, q0, q1, q2, q3, p, q, r, m]'
X0 = zeros(14, 1); 

% Launch angle
pitch_deg = 90 - design.launch_angle_deg;
yaw_deg = design.launch_azimuth_deg;
theta = deg2rad(pitch_deg);
psi = deg2rad(yaw_deg);
phi = 0;
q0 = cos(phi/2)*cos(theta/2)*cos(psi/2) + sin(phi/2)*sin(theta/2)*sin(psi/2);
q1 = sin(phi/2)*cos(theta/2)*cos(psi/2) - cos(phi/2)*sin(theta/2)*sin(psi/2);
q2 = cos(phi/2)*sin(theta/2)*cos(psi/2) + sin(phi/2)*cos(theta/2)*sin(psi/2);
q3 = cos(phi/2)*cos(theta/2)*sin(psi/2) - sin(phi/2)*sin(theta/2)*cos(psi/2);
X0(7:10) = [q0; q1; q2; q3];

X0(14) = stage1.initial_mass;

sim_time = [0 design.sim_time];

%% Run Simulation
% Ignition to End of Rail
options1 = odeset('Events', @(t, X) rail_event(t, X, stage1), 'RelTol', 1e-6, 'AbsTol', 1e-9);
[t1, X1] = ode45(@(t, X) rocket_ode(t, X, stage1), [0, design.sim_time], X0, options1);

% End of Rail to Stage 1 Burnout
t_rail = t1(end);
X0_2 = X1(end, :)';
options2 = odeset('Events', @(t, X) s1_burnout_event(t, X, stage1), 'RelTol', 1e-6, 'AbsTol', 1e-9);
[t2, X2] = ode45(@(t, X) rocket_ode(t, X, stage1), [t_rail, design.sim_time], X0_2, options2);

% Stage 1 Burnout to Stage 2 Ignition
t_s1_burnout = t2(end);
X0_3 = X2(end, :)';
X0_3(14) = stage2.initial_mass; % Mass drops at S1 separation

% Ulit version of Stage 2 to prevent thrust during coast
stage2_coast = stage2;
stage2_coast.thrust = zeros(size(stage2.thrust));
stage2_coast.m_dot = zeros(size(stage2.m_dot));

t_ignition = design.s1_stage_delay;
options3 = odeset('Events', @(t, X) s2_ignition_event(t, X, t_ignition), 'RelTol', 1e-6, 'AbsTol', 1e-9);

if t_s1_burnout < t_ignition
    % Pass t = 0 so CG and I lock at their initial Stage 2 values
    [t3, X3] = ode45(@(t, X) rocket_ode(0, X, stage2_coast), [t_s1_burnout, t_ignition], X0_3, options3);
else
    t3 = t_s1_burnout; X3 = X0_3';
    t_ignition = t_s1_burnout;
end

% Stage 2 Ignition to Stage 2 Burnout
t_ign_actual = t3(end);
X0_4 = X3(end, :)';
options4 = odeset('Events', @(t, X) s2_burnout_event(t, X, t_ign_actual, stage2), 'RelTol', 1e-6, 'AbsTol', 1e-9);

% Pass (t - t_ign_actual) to zero-align the motor thrust array
[t4, X4] = ode45(@(t, X) rocket_ode(t - t_ign_actual, X, stage2), [t_ign_actual, design.sim_time], X0_4, options4);

% Stage 2 Burnout to Apogee
t_s2_burnout = t4(end);
X0_5 = X4(end, :)';
options5 = odeset('Events', @apogee_event, 'RelTol', 1e-6, 'AbsTol', 1e-9);

% Pass max(time) to lock thrust to 0 and lock CG/I to their final dry values
t_dry = max(stage2.time);
[t5, X5] = ode45(@(t, X) rocket_ode(t_dry, X, stage2), [t_s2_burnout, design.sim_time], X0_5, options5);

% Stage 1 Recovery (Parallel to Stage 2 Flight)
% Starts at Stage 1 burnout/separation. 
% Overwrite attitude to engine-down (q0=1, others=0) and zero out angular rates.
X0_s1_rec = X2(end, :)';
%X0_s1_rec(7:10) = [1; 0; 0; 0]; % Nose points exactly up (Z-axis down)
%X0_s1_rec(11:13) = [0; 0; 0];   % Zero angular rates
%X0_s1_rec(5:6) = [0; 0];        % Zero lateral body velocities

s1_recovery.deploy_time = t_s1_burnout; % Add deployment time

options_s1_rec = odeset('Events', @ground_impact_event, 'RelTol', 1e-6, 'AbsTol', 1e-9);
[t_s1_rec, X_s1_rec] = ode45(@(t, X) rocket_ode(t, X, s1_recovery), [t_s1_burnout, design.sim_time], X0_s1_rec, options_s1_rec);

% Stage 2 Recovery
% Starts at Stage 2 Apogee.
X0_s2_rec = X5(end, :)';
%X0_s2_rec(7:10) = [1; 0; 0; 0]; % Nose points exactly up
%X0_s2_rec(11:13) = [0; 0; 0];   % Zero angular rates
%X0_s2_rec(5:6) = [0; 0];        % Zero lateral body velocities

s2_recovery.deploy_time = t5(end); % Add deployment time (apogee)

options_s2_rec = odeset('Events', @ground_impact_event, 'RelTol', 1e-6, 'AbsTol', 1e-9);
[t_s2_rec, X_s2_rec] = ode45(@(t, X) rocket_ode(t, X, s2_recovery), [t5(end), design.sim_time], X0_s2_rec, options_s2_rec);

%% Combine Trajectories
% The full path of the Sustainer (Stage 2)
t_sustainer = [t1; t2; t3; t4; t5; t_s2_rec];
X_sustainer = [X1; X2; X3; X4; X5; X_s2_rec];

% The full path of the Booster (Stage 1)
t_booster = [t1; t2; t_s1_rec];
X_booster = [X1; X2; X_s1_rec];
%% Print Outs and Plotting
% Conversion factor for printing and plotting
m2ft = 3.28084;

% Print out time, altitude, and mach number for following events
% End of rail, S1 burnout, S1 Apogee, S2 Ignition, S2 Burnout, Apogee, Chute1 deploy, Chute 2
% deploy, S1 impact, S2 impact
% 3D trajectory plot with color indicating speed and ticker for seperation
% and apogee

% Event name, altitude, speed ft/s, mach number
figure(1);
hold on; grid on; axis equal;
% --- Plot Sustainer ---
north_s2 = X_sustainer(:,1);
east_s2  = X_sustainer(:,2);
down_s2  = X_sustainer(:,3);
u_s2 = X_sustainer(:,4); v_s2 = X_sustainer(:,5); w_s2 = X_sustainer(:,6);
airspeed_s2 = sqrt(u_s2.^2 + v_s2.^2 + w_s2.^2);
patch([east_s2*m2ft; nan], [north_s2*m2ft; nan], [-down_s2*m2ft; nan], [airspeed_s2*m2ft; nan], ...
    'FaceColor', 'none', 'EdgeColor', 'interp', 'LineWidth', 2);
% --- Plot Booster ---
north_s1 = X_booster(:,1);
east_s1  = X_booster(:,2);
down_s1  = X_booster(:,3);
u_s1 = X_booster(:,4); v_s1 = X_booster(:,5); w_s1 = X_booster(:,6);
airspeed_s1 = sqrt(u_s1.^2 + v_s1.^2 + w_s1.^2);
% Using a slightly thinner or dashed line can help distinguish the booster
patch([east_s1*m2ft; nan], [north_s1*m2ft; nan], [-down_s1*m2ft; nan], [airspeed_s1*m2ft; nan], ...
    'FaceColor', 'none', 'EdgeColor', 'interp', 'LineWidth', 2, 'LineStyle', ':');
c = colorbar;
c.Label.String = 'Airspeed (ft/s)';
colormap jet; 
xlabel('East (ft)');
ylabel('North (ft)');
zlabel('Altitude (ft)');
title('3D Flight Trajectory');
view(3); % Ensures a 3D perspective
hold off;

% Table Below
% Speed of sound approximation 
a = 340.3; 
get_mach = @(X) norm(X(4:6)) / a;
get_speed_m = @(X) norm(X(4:6));
get_speed_fps = @(X) norm(X(4:6)) * m2ft;

% Find Stage 1 Apogee (minimum Z value during S1 recovery)
[~, s1_apg_idx] = min(X_s1_rec(:,3));

% Gather Event Data: {Event Name, Time (s), Altitude (m), Altitude (ft), Speed (m/s), Speed (ft/s), Mach}
events = {
    'End of Rail',       t1(end),              -X1(end, 3),              -X1(end, 3)*m2ft,              get_speed_m(X1(end, :)),              get_speed_fps(X1(end, :)),              get_mach(X1(end, :));
    'S1 Burnout',        t2(end),              -X2(end, 3),              -X2(end, 3)*m2ft,              get_speed_m(X2(end, :)),              get_speed_fps(X2(end, :)),              get_mach(X2(end, :));
    'Chute 1 Deploy',    t2(end),              -X2(end, 3),              -X2(end, 3)*m2ft,              get_speed_m(X2(end, :)),              get_speed_fps(X2(end, :)),              get_mach(X2(end, :));
    'S1 Apogee',         t_s1_rec(s1_apg_idx), -X_s1_rec(s1_apg_idx, 3), -X_s1_rec(s1_apg_idx, 3)*m2ft, get_speed_m(X_s1_rec(s1_apg_idx, :)), get_speed_fps(X_s1_rec(s1_apg_idx, :)), get_mach(X_s1_rec(s1_apg_idx, :));
    'S2 Ignition',       t3(end),              -X3(end, 3),              -X3(end, 3)*m2ft,              get_speed_m(X3(end, :)),              get_speed_fps(X3(end, :)),              get_mach(X3(end, :));
    'S2 Burnout',        t4(end),              -X4(end, 3),              -X4(end, 3)*m2ft,              get_speed_m(X4(end, :)),              get_speed_fps(X4(end, :)),              get_mach(X4(end, :));
    'S2 Apogee',         t5(end),              -X5(end, 3),              -X5(end, 3)*m2ft,              get_speed_m(X5(end, :)),              get_speed_fps(X5(end, :)),              get_mach(X5(end, :));
    'Chute 2 Deploy',    t5(end),              -X5(end, 3),              -X5(end, 3)*m2ft,              get_speed_m(X5(end, :)),              get_speed_fps(X5(end, :)),              get_mach(X5(end, :));
    'S1 Impact',         t_s1_rec(end),        -X_s1_rec(end, 3),        -X_s1_rec(end, 3)*m2ft,        get_speed_m(X_s1_rec(end, :)),        get_speed_fps(X_s1_rec(end, :)),        get_mach(X_s1_rec(end, :));
    'S2 Impact',         t_s2_rec(end),        -X_s2_rec(end, 3),        -X_s2_rec(end, 3)*m2ft,        get_speed_m(X_s2_rec(end, :)),        get_speed_fps(X_s2_rec(end, :)),        get_mach(X_s2_rec(end, :));
};
events = sortrows(events, 2);
% Print Table
fprintf('\n========================================================================================================\n');
fprintf(' %-18s | %-10s | %-10s | %-10s | %-12s | %-12s | %-10s\n', 'Event', 'Time (s)', 'Alt (m)', 'Alt (ft)', 'Speed (m/s)', 'Speed (ft/s)', 'Mach');
fprintf('--------------------------------------------------------------------------------------------------------\n');
for i = 1:size(events, 1)
    fprintf(' %-18s | %10.2f | %10.2f | %10.2f | %12.2f | %12.2f | %10.3f\n', ...
        events{i, 1}, events{i, 2}, events{i, 3}, events{i, 4}, events{i, 5}, events{i, 6}, events{i, 7});
end
fprintf('========================================================================================================\n\n');

%% Stage events
function [value, isterminal, direction] = rail_event(t, X, rocket)
    value = norm(X(1:3)) - rocket.rail_length;
    isterminal = 1;  
    direction = 1;
end

function [value, isterminal, direction] = s1_burnout_event(t, X, rocket)
    value = t - max(rocket.time); 
    isterminal = 1;  
    direction = 1;
end

function [value, isterminal, direction] = s2_ignition_event(t, X, delay)
    value = t - delay;
    isterminal = 1;  
    direction = 1;
end

function [value, isterminal, direction] = s2_burnout_event(t, X, t_ign, rocket)
    value = t - (t_ign + max(rocket.time));
    isterminal = 1;  
    direction = 1;
end

function [value, isterminal, direction] = apogee_event(t, X)
    % Calculate vertical velocity in world frame using DCM
    q0 = X(7); q1 = X(8); q2 = X(9); q3 = X(10);
    DCM = [q0^2+q1^2-q2^2-q3^2, 2*(q1*q2 - q0*q3),   2*(q1*q3 + q0*q2);
           2*(q1*q2 + q0*q3),   q0^2-q1^2+q2^2-q3^2, 2*(q2*q3 - q0*q1);
           2*(q1*q3 - q0*q2),   2*(q2*q3 + q0*q1),   q0^2-q1^2-q2^2+q3^2];
           
    velocity = [X(4); X(5); X(6)];
    position_dot = DCM * velocity;
    
    value = position_dot(3); % Reaches 0
    isterminal = 1;  
    direction = 1; % Stops when velocity goes from negative (upward) to positive (downward)
end

function [value, isterminal, direction] = ground_impact_event(t, X)
    % Z is positive down, so altitude is -Z. Impact is when Z >= 0.
    value = X(3); 
    isterminal = 1;  
    direction = 1; % Only trigger when crossing from negative Z to positive Z
end








%% Calculating and plotting more metrics
%% PDR Telemetry Extraction & Plotting
% Concatenate the ascent and coast phases (ignoring parachute descent)
t_ascent = [t1; t2; t3; t4];
X_ascent = [X1; X2; X3; X4];

%t_ascent = [t1; t2; t3; t4; t5];
%SX_ascent = [X1; X2; X3; X4; X5];

N = length(t_ascent);
alt = zeros(N,1); airspeed = zeros(N,1); mach_num = zeros(N,1);
q_dyn = zeros(N,1); alpha = zeros(N,1); pitch = zeros(N,1);
thrust = zeros(N,1); drag = zeros(N,1); cg = zeros(N,1); cp = zeros(N,1);
normal_force = zeros(N,1);

for i = 1:N
    t_i = t_ascent(i);
    x_i = X_ascent(i, :)';
    
    % Sync time to the correct stage properties
    if t_i <= t1(end)
        rocket = stage1; t_aero = t_i;
    elseif t_i <= t2(end)
        rocket = stage1; t_aero = t_i;
    elseif t_i <= t3(end)
        rocket = stage2_coast; t_aero = 0; % Coast CG/Mass lock
    else
        rocket = stage2; t_aero = t_i - t3(end); % S2 Burn
    end
    
    % Kinematics
    alt(i) = -x_i(3);
    vel = x_i(4:6);
    q = x_i(7:10) / norm(x_i(7:10));
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);
    
    DCM = [q0^2+q1^2-q2^2-q3^2, 2*(q1*q2 - q0*q3),   2*(q1*q3 + q0*q2);
           2*(q1*q2 + q0*q3),   q0^2-q1^2+q2^2-q3^2, 2*(q2*q3 - q0*q1);
           2*(q1*q3 - q0*q2),   2*(q2*q3 + q0*q1),   q0^2-q1^2-q2^2+q3^2];
           
    pitch(i) = asind(-2*(q1*q3 - q0*q2));
    
    % Environment
    rho = 1.225 * (1 - (0.0065 * max(alt(i), 0)) / 288.15)^4.256;
    a = 340.3;
    
    W_mag = rocket.wind_speed * (max(alt(i), 0.1) / 10.0)^(1/7);
    W_NED = [W_mag * cosd(rocket.wind_heading); W_mag * sind(rocket.wind_heading); 0];
    W_body = DCM' * W_NED;
    v_air = vel - W_body;
    airspeed(i) = norm(v_air);
    mach_num(i) = airspeed(i) / a;
    q_dyn(i) = 0.5 * rho * airspeed(i)^2;
    
    if airspeed(i) < 0.01
        alpha(i) = 0;
    else
        alpha(i) = acosd(v_air(1) / airspeed(i));
    end
    
    % Aero & Mass Properties
    thrust(i) = interp1(rocket.time, rocket.thrust, t_aero, 'linear', 0);
    cg(i) = interp1(rocket.time, rocket.cg, t_aero, 'linear', 'extrap');
    cp(i) = interp1(rocket.mach, rocket.cp, mach_num(i), 'linear', 'extrap');
    cd = interp1(rocket.mach, rocket.cd, mach_num(i), 'linear', 'extrap');
    cna = interp1(rocket.mach, rocket.cna, mach_num(i), 'linear', 'extrap'); 
    
    drag(i) = q_dyn(i) * rocket.ref_area * cd;
    
    % Calculate signed normal force in the pitch plane (Body Z-axis)
    cross_flow = [0; v_air(2); v_air(3)];
    if norm(cross_flow) > 0
        normal_dir = cross_flow / norm(cross_flow);
    else
        normal_dir = [0; 0; 0];
    end
    
    F_normal_mag = q_dyn(i) * rocket.ref_area * cna * deg2rad(alpha(i));
    F_normal_vec = -F_normal_mag * normal_dir;
    
    normal_force(i) = F_normal_vec(3); % Extract Z-axis body force
end

% Numerical derivative for acceleration (in Gs)
accel = gradient(airspeed, t_ascent) / 9.81;

%% Generate PDR Plots
% 1. Static Margin (CG, CP, and Stability Margin)
figure('Name', 'Static Margin', 'Color', 'w');

% Left Y-Axis: CG and CP Locations
yyaxis left
plot(t_ascent, cp, 'g--', 'LineWidth', 1.5); hold on;
plot(t_ascent, cg, 'b--', 'LineWidth', 1.5);
set(gca, 'YDir', 'reverse'); % Invert Y so nose (0) is at top
ylabel('Distance from Nose Tip (m)');

% Right Y-Axis: Stability Margin in Calibers
yyaxis right
% Calculate margin in calibers: (CP - CG) / diameter
margin_calibers = (cp - cg) / stage1.diameter; 
plot(t_ascent, margin_calibers, 'LineWidth', 1.5);
ylabel('Stability Margin (Calibers)');
% Do not reverse the right y-axis so positive margin points upward

xline([t2(end), t3(end)], '--k', {'Staging', 'S2 Ignition'});
xlabel('Time (s)'); 
title('Center of Pressure, Gravity, and Stability Margin vs Time');
legend('Center of Pressure', 'Center of Gravity', 'Stability Margin (Calibers)', 'Location', 'best');
grid on;

% 2. Angle of Attack, Pitch Angle & Normal Force
figure('Name', 'Attitude & Normal Force', 'Color', 'w');

yyaxis left
plot(t_ascent, alpha, 'r', 'LineStyle','-','LineWidth', 1.5); hold on;
plot(t_ascent, pitch, 'b', 'LineStyle','-','LineWidth', 1.5);
ylabel('Angle (Degrees)');

yyaxis right
plot(t_ascent, normal_force,'LineStyle','--','Color', '#c9c9c9', 'LineWidth', 1);
ylabel('Normal Force (N)');

xline([t1(end), t2(end)], '--k', {'Rail Exit', 'Staging'});
xlabel('Time (s)'); 
title('Attitude and Normal Aerodynamic Force vs Time');
legend('Angle of Attack', 'Pitch Angle', 'Normal Force', 'Location', 'best');
grid on;

% 3. Altitude
figure('Name', 'Altitude', 'Color', 'w');
plot(t_ascent, alt * m2ft, 'k', 'LineWidth', 2);
xline(t2(end), '--r', 'Staging');
xline(t4(end), '--r', 'Burnout');
xlabel('Time (s)'); ylabel('Altitude (ft)');
title('Ascent Altitude vs Time');
grid on;

% 4. Velocity and Mach
figure('Name', 'Velocity & Mach', 'Color', 'w');
yyaxis left
plot(t_ascent, airspeed * m2ft, 'b', 'LineWidth', 1.5);
ylabel('Airspeed (ft/s)');
yyaxis right
%plot(t_ascent, mach_num, 'r--', 'LineWidth', 1.5);
xline(t2(end), '--r', 'Staging');
xline(t4(end), '--r', 'Burnout');
ylabel('Mach Number');
xlabel('Time (s)');
title('Velocity and Mach vs Time');
grid on;

% 5. Acceleration
figure('Name', 'Acceleration');
plot(t_ascent, accel, 'k', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('Acceleration (G)');
xline(t2(end), '--r', 'Staging');
xline(t4(end), '--r', 'Burnout');
title('Axial Acceleration vs Time');
grid on;

% 6. Dynamic Pressure
figure('Name', 'Dynamic Pressure', 'Color', 'w');
plot(t_ascent, q_dyn / 1000, 'b', 'LineWidth', 1.5); % Plot in kPa
xlabel('Time (s)'); ylabel('Dynamic Pressure (kPa)');
xline(t2(end), '--r', 'Staging');
title('Dynamic Pressure (q) vs Time');
grid on;

% 7. Thrust and Drag
figure('Name', 'Forces', 'Color', 'w');
plot(t_ascent, thrust, 'g', 'LineWidth', 1.5); hold on;
plot(t_ascent, drag, 'r', 'LineWidth', 1.5);
xline(t2(end), '--r', 'Staging');
xlabel('Time (s)'); ylabel('Force (N)');
title('Thrust and Drag vs Time');
legend('Thrust', 'Aerodynamic Drag', 'Location', 'best');
grid on;

%% Generate 360 Rotation GIF of 3D Trajectory
fprintf('Generating 360-degree rotation GIF...\n');

% Bring Figure 1 to the front and lock axes for rotation
fig1 = figure(1); 
axis vis3d; 

filename = 'trajectory_360.gif';
elevation = 30;              % Fixed viewing elevation
azimuth_steps = 0:1:360;     % 2-degree increments

for n = 1:length(azimuth_steps)
    view(azimuth_steps(n), elevation);
    drawnow;
    
    % Capture the plot frame
    frame = getframe(fig1); 
    im = frame2im(frame); 
    [imind, cm] = rgb2ind(im, 256); 
    
    % Write to the GIF File 
    if n == 1 
        imwrite(imind, cm, filename, 'gif', 'Loopcount', inf, 'DelayTime', 0.05); 
    else 
        imwrite(imind, cm, filename, 'gif', 'WriteMode', 'append', 'DelayTime', 0.05); 
    end 
end

fprintf('GIF successfully saved as %s\n', filename);