function [cna_total, cp_total, cd_total] = aero_calc(mach, geo)
%% Geo Struct Organization

% nose_shape
% nose_length
% diameter  
% rear_diameter
% interstages: [1x2 struct] % Array containing both interstages
% fins: [1x2 struct] % Array containing both sets of fins
%% Calculations
CNa_nose_calc = 2; % always 2 with barrowman
switch geo.nose_shape
    case 'conical'
        CP_nose_calc = 2/3 * geo.nose_length;
    case 'haak'
        CP_nose_calc = 2/3 * geo.nose_length;
end
Cd_nose_calc = 0.1; % standard nosecone drag coefficient assumption

% Initialize with nosecone values
cna_total = CNa_nose_calc; 
moment_total = CNa_nose_calc * CP_nose_calc;
cd_total = Cd_nose_calc;
    
% Loop through interstages
for i = 1:length(geo.interstages)
    t = geo.interstages(i);
    [CNa_t, CP_t, Cd_t] = barrowman_transition(t.length, t.d_front, t.d_rear, t.location, geo.diameter);
        
    cna_total = cna_total + CNa_t;
    moment_total = moment_total + (CNa_t * CP_t);
    cd_total = cd_total + Cd_t;
end
    
% Loop through fin sets
for i = 1:length(geo.fins)
    f = geo.fins(i);
    [CNa_f, CP_f, Cd_f] = barrowman_elliptical_fins(f.n, f.root, f.span, f.location, f.d_local, geo.diameter);

    cna_total = cna_total + CNa_f;
    moment_total = moment_total + (CNa_f * CP_f);
    cd_total = cd_total + Cd_f;
end

% Loop through body tubes for cross-flow lift
A_ref = pi * (geo.diameter / 2)^2;
if isfield(geo, 'tubes')
    for i = 1:length(geo.tubes)
        tb = geo.tubes(i);
        A_planform = tb.length * tb.diam;
        
        CNa_tube = 2 * (A_planform / A_ref);
        CP_tube = tb.location + (tb.length / 2);
        
        cna_total = cna_total + CNa_tube;
        moment_total = moment_total + (CNa_tube * CP_tube);
    end
end

% Body Tube Skin Friction ---
% S_wet = pi * diameter * length
S_wet_body = pi * geo.diameter * geo.body_length;
A_ref = pi * (geo.diameter / 2)^2;
Cf_body = 0.005 * 1.2; % Standard subsonic skin friction coefficient
Cd_body_friction = Cf_body * (S_wet_body / A_ref);
    
cd_total = cd_total + Cd_body_friction;
        
% Vehicle CP
cp_total = moment_total / cna_total;
        
% Add base drag using the final rear diameter of the active geometry
cd_total = cd_total + calculate_base_drag(geo.rear_diameter, geo.diameter, mach);
end

function [CNa_t, CP_t, Cd_t] = barrowman_transition(L, d_front, d_rear, x_start, d_ref)
    % Safety check: flow separates on decreasing transitions, producing 0 normal force
    if d_front >= d_rear
        CNa_t = 0;
        CP_t  = 0;
        Cd_t  = 0;
        return;
    end
    
    CNa_t = 2 * ((d_rear / d_ref)^2 - (d_front / d_ref)^2);
    ratio = d_front / d_rear;
    CP_t = x_start + (L / 3) * (1 + (1 - ratio) / (1 - ratio^2));
    Cd_t = 0; 
end

function [CNa_f, CP_f, Cd_f] = barrowman_elliptical_fins(N, c_r, s, x_start, d_local, d_ref)
    % N       : Number of fins
    % c_r     : Root chord
    % s       : Fin span
    % x_start : Location of fin root leading edge
    % d_local : Diameter of the tube the fins are attached to
    % d_ref   : Maximum reference diameter of the entire rocket
    
    CNa_f_isolated = (4 * N * (s / d_ref)^2) / (1 + sqrt(1 + (2 * s / c_r)^2));
    
    % Use local diameter for interference
    K_fb = 1 + (d_local / (d_local + 2 * s)); 
    
    CNa_f = K_fb * CNa_f_isolated;
    
    CP_f = x_start + (0.288 * c_r);
    
    A_fin = (pi / 4) * c_r * s;          
    A_ref = (pi / 4) * d_ref^2;    
    
    Cf = 0.004;               
    Cd_f = Cf * (2 * N * A_fin) / A_ref; 
end

function Cd_base = calculate_base_drag(d_rear, d_ref, mach)
    % d_rear : Diameter at the very rear of the active geometry
    % d_ref  : Maximum reference diameter of the entire rocket
    % mach   : Current Mach number
    
    area_ratio = (d_rear / d_ref)^2;
    
   
    if mach < 1.0
        Cd_base_mach = 0.12 + 0.13 * mach^2;
    else
        Cd_base_mach = 0.25 / mach;
    end
    
    Cd_base = area_ratio * Cd_base_mach;
end