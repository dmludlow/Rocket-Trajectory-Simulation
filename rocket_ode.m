function dXdt = rocket_ode(t, X, rocket)
%% Unpack State Vector
% X = [x, y, z, u, v, w, q0, q1, q2, q3, p, q, r, m]'
position = [X(1); X(2); X(3)];        % z is positive DOWN in NED
velocity = [X(4); X(5); X(6)]; 
q = [X(7); X(8); X(9); X(10)];
q = q / norm(q);                    % Normalize quaternion at each step to prevent  drift
omega = [X(11); X(12); X(13)];      % [p; q; r]
m = X(14);

%% Rocket Parameters
thrust = interp1(rocket.time, rocket.thrust, t, 'linear', 0);
m_dot = interp1(rocket.time, rocket.m_dot, t, 'linear', 0);
cg = interp1(rocket.time, rocket.cg, t, 'linear', 'extrap');
I_vec = interp1(rocket.time, rocket.I, t, 'linear', 'extrap');
I = diag(I_vec);

%% DCM Body -> NED (opposite direction is the transpose)
q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);
DCM = [q0^2+q1^2-q2^2-q3^2, 2*(q1*q2 - q0*q3),   2*(q1*q3 + q0*q2);
         2*(q1*q2 + q0*q3),   q0^2-q1^2+q2^2-q3^2, 2*(q2*q3 - q0*q1);
         2*(q1*q3 - q0*q2),   2*(q2*q3 + q0*q1),   q0^2-q1^2-q2^2+q3^2];

%% Environment
altitude = -position(3);     % Z positive down in NED
if altitude < 0
    altitude = 0;            % Cannot have negative altitude
end

rho = 1.225 * (1 - (0.0065 * altitude) / 288.15)^4.256;    % sea level standard assumptions
speed_of_sound = 340.3;      % Can swap for a temperature-dependent calculation
airspeed = norm(velocity);
mach = airspeed / speed_of_sound;

% Wind Shear Model (1/7th Power Law)
W_ref = rocket.wind_speed;         % Wind speed at reference altitude (m/s)
h_ref = 10.0;        % Reference altitude (m)
wind_heading = rocket.wind_heading;   % Wind blowing TO the East (degrees)

% Calculate magnitude and NED vector
W_mag = W_ref * (altitude / h_ref)^(1/7);
W_NED = [W_mag * cosd(wind_heading); W_mag * sind(wind_heading); 0];

W_body = DCM' * W_NED;
v_air = velocity - W_body;
airspeed = norm(v_air);

%% Aero
if airspeed < 0.01 % Prevent airspeed singularity
    alpha = 0;
else
    % Angle of attack relative to oncoming air
    alpha = acos(v_air(1) / airspeed);
    
    % Clamp alpha to prevent Barrowman singularity at high crosswinds
    if alpha > deg2rad(20)
        alpha = deg2rad(20);
    end
end

cd = interp1(rocket.mach, rocket.cd, mach, 'linear', 'extrap');
cna = interp1(rocket.mach, rocket.cna, mach, 'linear', 'extrap');
cp = interp1(rocket.mach, rocket.cp, mach, 'linear', 'extrap');

%% Forces
q_dyn = 0.5 * rho * airspeed^2;

if airspeed < 0.01 % Prevent airspeed singularity
    F_aero = [0; 0; 0];
    
elseif isfield(rocket, 'parachute_area') && rocket.parachute_area > 0
    % Recovery: Parachute drag opposes the 3D velocity vector directly
    v_dir = velocity / airspeed; 
    
    % Time-dependent inflation curve
    if isfield(rocket, 'deploy_time')
        t_elapsed = t - rocket.deploy_time;
        inflation_time = 2.0; % Time in seconds for full inflation
        
        % Squared curve limits sudden jerk, capped at 1.0 (100% area)
        inflation_factor = min((max(t_elapsed, 0) / inflation_time)^2, 1.0);
    else
        inflation_factor = 1.0;
    end
    
    current_area = rocket.parachute_area * inflation_factor;
    F_aero = -q_dyn * current_area * rocket.parachute_cd * v_dir;
else 
    % Ascent uses Barrowman 
    S = rocket.ref_area;
    
    % Axial Drag (acts straight back along the body -X axis)
    F_axial = [-q_dyn * S * cd; 0; 0];
    
    % Normal Force (acts in the Y-Z plane, opposing cross-wind)
    F_normal_mag = q_dyn * S * cna * alpha;
    cross_flow = [0; v_air(2); v_air(3)];
    
    if norm(cross_flow) > 0 
        normal_dir = cross_flow / norm(cross_flow);
    else
        normal_dir = [0; 0; 0];
    end
    
    F_normal = -F_normal_mag * normal_dir;
    F_aero = F_axial + F_normal;
end

F_thrust = [thrust; 0; 0]; % Thrust only axially

% Rotate NED gravity into the Body frame using the DCM transpose
g_NED = [0; 0; 9.81];
g_body = DCM' * g_NED;

Total_Force = F_thrust + F_aero + (m * g_body);

%% Moments (M = r x F)
if isfield(rocket, 'parachute_area') && rocket.parachute_area > 0
    % RECOVERY PHASE: Treat as a point mass, no aerodynamic torques
    Moments = [0; 0; 0];
else
    % ASCENT PHASE: Static restoring moment and damping
    r_cp = [cg - cp; 0; 0]; % Moment arm in body frame
    
    if airspeed < 0.01
        Moments = cross(r_cp, F_aero);
    else
        % Dynamic Pitch/Yaw aerodynamic damping approximation
        % Based on the lever arm between the total aerodynamic center and the CG
        C_mq = -2.0 * cna * ((cp - cg) / rocket.diameter)^2; 

        l_ref = rocket.diameter; 
        damp_factor = 0.5 * q_dyn * S * l_ref^2 * C_mq / airspeed;
        M_damping = [0; damp_factor * omega(2); damp_factor * omega(3)];
        
        Moments = cross(r_cp, F_aero) + M_damping;
    end
end

%% dXdt

% Position
position_dot = DCM * velocity;

% Velocity
velocity_dot = (Total_Force / m) - cross(omega, velocity); % Accounts for rotation of body frame relative to NED

% Quaternion
p_rate = omega(1); q_rate = omega(2); r_rate = omega(3);
Omega_matrix = [ 0, -p_rate, -q_rate, -r_rate;
                 p_rate,  0,  r_rate, -q_rate;
                 q_rate, -r_rate,  0,  p_rate;
                 r_rate,  q_rate, -p_rate,  0];
q_dot = 0.5 * Omega_matrix * q;

% Omega
omega_dot = I \ (Moments - cross(omega, I * omega)); % Includes gyroscopic term

%% Rail constraint
% If distance traveled is less than rail length, force 1-DoF motion
distance_traveled = norm(position);
if distance_traveled < rocket.rail_length && position_dot(3) <= 0 % On rail and traveling up
    velocity_dot(2:3) = [0; 0];  % Force lateral accelerations to zero
    omega_dot = [0; 0; 0];       % No rotation (p, q, r)
    q_dot = [0; 0; 0; 0];        % Hold initial attitude
end

%% Pack derivitive vector
dXdt = [position_dot;     % x_dot, y_dot, z_dot
        velocity_dot;     % u_dot, v_dot, w_dot
        q_dot;            % q0_dot, q1_dot, q2_dot, q3_dot
        omega_dot;        % p_dot, q_dot, r_dot
        m_dot];           % m_dot
end