function [stage1, stage2, s1_recovery, s2_recovery] = init_rocket(design)

%% ----------- Need I over time logic -----------

addpath('Engines')
% Takes simulation configuration and computes all values needed for ode45

% stage1: Fully stacked rcoket in flight
% stage2: Stage 2 in flight
% s1_recovery: Stage 1 after separation
% s2_recovery: Stage 2 after burnout

% --- Scalar props ---
% rail_length   -> length in m
% inital_mass   -> mass in kg
% diameter      -> widest d in m
% ref_area      -> circle with d

% --- Vector props ---
% time          -> time (pulled from thrust profile)
% thrust        -> thrust in N
% m_dot         -> mass flow rate
% cg            -> cg location
% mass          -> mass of stage
% I             -> inertia tensor over time

% mach          -> mach array
% cd            -> cd mach array
% cp            -> cp mach array
% cna           -> cna mach array

%% Stage 1
% Scalar masss + geometry properties
stage1.wind_speed = design.wind_speed;
stage1.wind_heading = design.wind_heading;
stage1.rail_length = design.rail_length;
stage1.initial_mass = design.s1_motor_mass_initial +...
    design.s2_motor_mass_initial +...
    design.s1_dry_mass +...
    design.s2_dry_mass +...
    design.s2_trans_mass +...
    design.s1_trans_mass;
stage1.diameter = design.s2_nose_base_diam;
stage1.ref_area = pi * (stage1.diameter / 2)^2;

% Import thrust & extract time
thrust_curve1 = load(design.s1_motor_path);
stage1.time = thrust_curve1(:,1);
stage1.thrust = thrust_curve1(:,2);

% Time dependent arrays
total_impulse1 = trapz(stage1.time, stage1.thrust);
stage1.m_dot = -stage1.thrust * (design.s1_motor_mass_prop / total_impulse1);

% Prop mass array
prop_mass1 = design.s1_motor_mass_prop + cumtrapz(stage1.time, stage1.m_dot);

% Cg stuff
initial_cg1 = (design.s1_motor_mass_initial * design.s1_motor_cg_offset +...
    design.s2_motor_mass_initial * design.s2_motor_cg_offset +...
    design.s1_dry_mass * design.s1_cg_dry +...
    design.s2_dry_mass * design.s2_cg_dry +...
    (design.s2_trans_location + design.s2_trans_length/2) * design.s2_trans_mass +...
    (design.s1_trans_location + design.s1_trans_length/2) * design.s1_trans_mass)...
    / stage1.initial_mass;

static_mass1 = stage1.initial_mass - design.s1_motor_mass_prop;
stage1.mass = static_mass1 + prop_mass1;

initial_moment1 = stage1.initial_mass * initial_cg1; 

burned_prop_mass1 = design.s1_motor_mass_prop - prop_mass1;

moment1 = initial_moment1 - (burned_prop_mass1 * design.s1_motor_cg_offset);

% CG array over time
stage1.cg = moment1 ./ stage1.mass;

% Dynamic Moment of Inertia for Fully Stacked Rocket (Stage 1)
% Approximating pitch/yaw inertia as a uniform cylinder: I = (1/12) * m * L^2
L1_total = design.s2_nose_length + design.s2_tube_length + design.s2_trans_length + ...
           design.s1_tube_length + design.s1_trans_length;
           
I_xx1 = ones(length(stage1.time), 1) * design.s1_I_dry(1,1); % Preserve roll inertia
I_yy1 = (1/12) * stage1.mass * (L1_total^2);
stage1.I = [I_xx1, I_yy1, I_yy1];
% Aero calculations (mach dependent)
geo_stage1.nose_shape = design.s2_nose_shape;
geo_stage1.nose_length = design.s2_nose_length;
geo_stage1.diameter = design.s2_nose_base_diam;
geo_stage1.rear_diameter = design.s1_tube_diam;
geo_stage1.body_length = design.s1_tube_length +...
    design.s2_tube_length +...
    design.s1_trans_length +...
    design.s2_trans_length;

interstage1.length = design.s1_trans_length;
interstage1.d_front = design.s1_trans_front_diam;
interstage1.d_rear = design.s1_trans_rear_diam;
interstage1.location = design.s1_trans_location;

interstage2.length = design.s2_trans_length;
interstage2.d_front = design.s2_trans_front_diam;
interstage2.d_rear = design.s2_trans_rear_diam;
interstage2.location = design.s2_trans_location;

fins1.n = design.s1_fin_n;
fins1.root = design.s1_fin_root_chord;
fins1.span = design.s1_fin_span;
fins1.location = design.s1_fin_location;
fins1.d_local = design.s1_tube_diam;

fins2.n = design.s2_fin_n;
fins2.root = design.s2_fin_root_chord;
fins2.span = design.s2_fin_span;
fins2.location = design.s2_fin_location;
fins2.d_local = design.s2_tube_diam;

tube1.length = design.s1_tube_length;
tube1.diam = design.s1_tube_diam;
tube1.location = design.s1_trans_location + design.s1_trans_length; % Start of S1 tube

tube2.length = design.s2_tube_length;
tube2.diam = design.s2_tube_diam;
tube2.location = design.s2_nose_length + design.s2_trans_length; % Start of S2 tube

geo_stage1.tubes = [tube1, tube2];

geo_stage1.interstages = [interstage1 interstage2];
geo_stage1.fins = [fins1 fins2];

stage1.mach = linspace(0,1,50);

stage1.cd  = zeros(size(stage1.mach));
stage1.cna = zeros(size(stage1.mach));
stage1.cp  = zeros(size(stage1.mach));

for i = 1:length(stage1.mach)
    current_mach = stage1.mach(i);
    
    [cna_cur, cp_cur, cd_cur] = aero_calc(current_mach, geo_stage1);
    
    stage1.cna(i) = cna_cur;
    stage1.cp(i) = cp_cur;
    stage1.cd(i) = cd_cur;
end

%% Stage 2
% Scalar masss + geometry properties
stage2.wind_speed = design.wind_speed;
stage2.wind_heading = design.wind_heading;
stage2.rail_length = 0;
stage2.initial_mass = design.s2_motor_mass_initial +...
    design.s2_dry_mass +...
    design.s2_trans_mass;
stage2.diameter = design.s2_nose_base_diam;
stage2.ref_area = pi * (stage2.diameter / 2)^2;

% Import thrust & extract time
thrust_curve2 = load(design.s2_motor_path);
stage2.time = thrust_curve2(:,1);
stage2.thrust = thrust_curve2(:,2);

% Time dependent arrays
total_impulse2 = trapz(stage2.time, stage2.thrust);
stage2.m_dot = -stage2.thrust * (design.s2_motor_mass_prop / total_impulse2);

% Prop mass array
prop_mass2 = design.s2_motor_mass_prop + cumtrapz(stage2.time, stage2.m_dot);

% Cg stuff
initial_cg2 = (design.s2_motor_mass_initial * design.s2_motor_cg_offset +...
    design.s2_dry_mass * design.s2_cg_dry +...
    (design.s2_trans_location + design.s2_trans_length/2) * design.s2_trans_mass) ...
    / stage2.initial_mass;

static_mass2 = stage2.initial_mass - design.s2_motor_mass_prop;
stage2.mass = static_mass2 + prop_mass2;

initial_moment2 = stage2.initial_mass * initial_cg2; 

burned_prop_mass2 = design.s2_motor_mass_prop - prop_mass2;

moment2 = initial_moment2 - (burned_prop_mass2 * design.s2_motor_cg_offset);

% CG array over time
stage2.cg = moment2 ./ stage2.mass;

% Dynamic Moment of Inertia for Sustainer (Stage 2)
L2_total = design.s2_nose_length + design.s2_tube_length + design.s2_trans_length;

I_xx2 = ones(length(stage2.time), 1) * design.s2_I_dry(1,1); % Preserve roll inertia
I_yy2 = (1/12) * stage2.mass * (L2_total^2);
stage2.I = [I_xx2, I_yy2, I_yy2];

% Aero calculations (mach dependent)
geo_stage2.nose_shape = design.s2_nose_shape;
geo_stage2.nose_length = design.s2_nose_length;
geo_stage2.diameter = design.s2_nose_base_diam;
geo_stage2.rear_diameter = design.s2_tube_diam;
geo_stage2.body_length = design.s2_tube_length + design.s2_trans_length;

interstage2.length = design.s2_trans_length;
interstage2.d_front = design.s2_trans_front_diam;
interstage2.d_rear = design.s2_trans_rear_diam;
interstage2.location = design.s2_trans_location;

fins2.n = design.s2_fin_n;
fins2.root = design.s2_fin_root_chord;
fins2.span = design.s2_fin_span;
fins2.location = design.s2_fin_location;
fins2.d_local = design.s2_tube_diam;

geo_stage2.interstages = interstage2;
geo_stage2.fins = fins2;

geo_stage2.tubes = tube2;

stage2.mach = linspace(0,1,50);

stage2.cd  = zeros(size(stage2.mach));
stage2.cna = zeros(size(stage2.mach));
stage2.cp  = zeros(size(stage2.mach));

for i = 1:length(stage2.mach)
    current_mach = stage2.mach(i);
    
    [cna_cur, cp_cur, cd_cur] = aero_calc(current_mach, geo_stage2);
    
    stage2.cna(i) = cna_cur;
    stage2.cp(i) = cp_cur;
    stage2.cd(i) = cd_cur;
end

%% Stage 1 Recovery
% Scalar mass properties
s1_recovery.wind_speed = design.wind_speed;
s1_recovery.wind_heading = design.wind_heading;
s1_recovery.rail_length = 0; 
s1_recovery.initial_mass = design.s1_motor_mass_initial -...
    design.s1_motor_mass_prop +...
    design.s1_dry_mass +...
    design.s1_trans_mass;

% Ref area and Parachute specific fields
s1_recovery.diameter = design.s1_tube_diam;
s1_recovery.ref_area = design.s1_parachute_area; 
s1_recovery.parachute_area = design.s1_parachute_area;
s1_recovery.parachute_cd = design.s1_parachute_cd;

% Time dependent arrays (Dummy arrays for coasting/descent)
s1_recovery.time = [0, 1000]'; % Arbitrary long time domain for interp1
s1_recovery.thrust = [0, 0]';
s1_recovery.m_dot = [0, 0]';

% CG and I (Locked at final dry values)
dry_cg1 = design.s1_cg_dry;
s1_recovery.cg = [dry_cg1, dry_cg1]';
s1_recovery.I = [diag(design.s1_I_dry)'; diag(design.s1_I_dry)'];

% Aero arrays (Zeroed out to disable Barrowman aerodynamics during recovery)
s1_recovery.mach = [0, 1]';
s1_recovery.cna = [0, 0]';
s1_recovery.cp = [0, 0]';
s1_recovery.cd = [0, 0]'; % Rocket body drag is 0, parachute drag overrides

%% Stage 2 Recovery
% Scalar mass properties
s2_recovery.wind_speed = design.wind_speed;
s2_recovery.wind_heading = design.wind_heading;
s2_recovery.rail_length = 0; 
s2_recovery.initial_mass = design.s2_motor_mass_initial -...
    design.s2_motor_mass_prop +...
    design.s2_dry_mass +...
    design.s2_trans_mass;

% Ref area and Parachute specific fields
s2_recovery.diameter = design.s2_tube_diam;
s2_recovery.ref_area = design.s2_parachute_area; 
s2_recovery.parachute_area = design.s2_parachute_area;
s2_recovery.parachute_cd = design.s2_parachute_cd;

% Time dependent arrays (Dummy arrays for coasting/descent)
s2_recovery.time = [0, 1000]'; % Arbitrary long time domain for interp1
s2_recovery.thrust = [0, 0]';
s2_recovery.m_dot = [0, 0]';

% CG and I (Locked at final dry values)
dry_cg2 = design.s2_cg_dry;
s2_recovery.cg = [dry_cg2, dry_cg2]';
s2_recovery.I = [diag(design.s2_I_dry)'; diag(design.s2_I_dry)'];

% Aero arrays (Zeroed out to disable Barrowman aerodynamics during recovery)
s2_recovery.mach = [0, 1]';
s2_recovery.cna = [0, 0]';
s2_recovery.cp = [0, 0]';
s2_recovery.cd = [0, 0]'; % Rocket body drag is 0, parachute drag overrides

end