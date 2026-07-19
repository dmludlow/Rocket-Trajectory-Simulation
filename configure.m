function design = configure()
%% ------------ Use this file to configure simulation ------------
% All points measured from tip of nose cone
% 'front' refers to the leading edge of the rocket, 'rear' refers to engine side

%% Launch Conditions
% design.wind_speed = 2.37; % m/s (moderate breeze)
design.wind_speed = 0; % 4.47; % m/s (moderate breeze)
design.wind_heading = 90;
design.rail_length = 5 / 3.28084;            % ft -> m
design.launch_angle_deg = 5;         % degrees from vertical
design.launch_azimuth_deg = 0;       % 0 = North, 90 = East ...
design.sim_time = 60 * 4;            % sim time in seconds
    
%% Engines
% Stage 1 Motor
design.s1_motor_path = 'Engines/D20.csv'; 
design.s1_motor_mass_initial = 0.0241; % kg 
design.s1_motor_mass_prop = 0.0087;    % kg 
design.s1_motor_cg_offset = 0.5303;    % 70mm    % m (Distance from nose to motor CG)
design.s1_stage_delay = 0.5; %2; %8;          % s (Delay before upper stage ignition) 

% Stage 2 Motor
design.s2_motor_path = 'Engines/G74.csv'; 
design.s2_motor_mass_initial = 0.0876; % kg 
design.s2_motor_mass_prop = 0.0393;    % kg 
design.s2_motor_cg_offset = 0.4009;     % 83mm long   % m (Distance from nose to motor CG)
design.s2_stage_delay = 0;       % Doesn't matter, overridden


%% Recovery
% Stage 1 Recovery
design.s1_parachute_area = 0; %pi * (0.30/2)^2;         % m^2
design.s1_parachute_cd = 0.8;
design.s1_deployment_delay = 0;       % s

% Stage 2 Recovery
design.s2_parachute_area = pi * (0.30/2)^2;         % m^2 
design.s2_parachute_cd = 0.8;        
design.s2_deployment_delay = 0;     % s
   
%% Stage 1 Geometry and Mass
% Dry mass properties
design.s1_dry_mass = 0.034;       %(tube + fins)       % kg (Booster mass minus motor)
design.s1_cg_dry = 0.305;                % m (Distance from nose to S1 dry CG when stacked)
design.s1_I_dry = diag([3.8e-5, 0.0026732, 0.0026732]);
    
% S1 Body Tube
design.s1_tube_length = 0.0829;           % m
design.s1_tube_diam = 0.0184;             % m
    
% S1 Fins
design.s1_fin_shape = 'elliptical';
design.s1_fin_n = 4;                 
design.s1_fin_root_chord = 0.0595;        
design.s1_fin_span = 0.0399;              
design.s1_fin_location = 0.5058;          % m (Distance from nose to fin root leading edge)

%% Stage 2 Geometry and Mass
% Mass properties (dry)
design.s2_dry_mass = 0.17416;              % kg (S2 mass minus motor)
design.s2_cg_dry = 0.261;                % m (Distance from nose tip to S2 dry CG)
design.s2_I_dry = diag([3.8e-5, 0.0026732, 0.0026732]);
    
% Nosecone
design.s2_nose_shape = 'haak';
design.s2_nose_length = 0.2087;           % m 
design.s2_nose_base_diam = 0.0645;        % m (Largest diameter of the rocket)
    
% S2 Motor Tube
design.s2_tube_length = 0.116;     % m
design.s2_tube_diam = 0.0294;       % m
    
% S2 Fins 
design.s2_fin_shape = 'elliptical'; 
design.s2_fin_n = 4;                 % Number of fins
design.s2_fin_root_chord = 0.0593;        % m 
design.s2_fin_span = 0.0547;              % m 
design.s2_fin_location = 0.3831;          % m (Distance from nose to fin root leading edge)

%% Interstages
% S2 -> Nose Cone Interstage
design.s2_trans_location = design.s2_nose_length;
design.s2_trans_length = 0.1177;                               % m
design.s2_trans_front_diam = design.s2_nose_base_diam;
design.s2_trans_rear_diam = design.s2_tube_diam;          % m
design.s2_trans_mass = 0.016;                                 % m

% S1 -> S2 Interstage
design.s1_trans_location = design.s2_nose_length + design.s2_tube_length +...
    design.s2_trans_length;
design.s1_trans_length = 0.04;                               % m
design.s1_trans_front_diam = design.s2_tube_diam;
design.s1_trans_rear_diam = design.s1_tube_diam;          % m 
design.s1_trans_mass = 0.007;                                 % kg

end