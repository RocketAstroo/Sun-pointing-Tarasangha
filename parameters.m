%This file contains a function called parameters which returns a structure
%p which contains all the necessary parameter values (all are in SI units
%and radians until unless specially mentioned)

function p = parameters()

%Constants 
    p.mu0 = 4 * pi * 10^(-7);
    p.gravitational_const = 6.6743e-11;


% Earth parameters
    p.mass_earth = 5.9722e24; 
    p.radius_earth = 6.3781e6; 
    p.w_earth = 7.292115e-5; 

% Satellite parameters 
    p.mass_sat = 12;
    p.long_side_sat = 30e-2; 
    p.med_side_sat = 20e-2; 
    p.short_side_sat = 10e-2;
    %Iam considering the sat to be a cuboid with uniform mass distribution,
    %which is completely stupidity, but i dont have other choice for now
    %So geometric axes and principal axes coincide but in reality it wont't
    %which i need to care once the final model is ready
    p.Ixx = (p.mass_sat/12) * (p.med_side_sat^2 + p.short_side_sat^2); %X principal axis is the long axis of the sat(prolate body)
    

    % Iyy is rotation about the medium (Y) axis, depends on long and short sides.
p.Iyy = (p.mass_sat/12) * (p.long_side_sat^2 + p.short_side_sat^2);
% Izz is rotation about the short (Z) axis, depends on long and medium sides.
p.Izz = (p.mass_sat/12) * (p.long_side_sat^2 + p.med_side_sat^2);
    p.Inertia_tensor_sat = diag([p.Ixx,p.Iyy,p.Izz]);

%Orbital parameters
    p.inclination_orbit = 36 * (pi / 180); %SSPO orbit
    p.altitude_orbit = 500e3; 
    p.semi_major_orbit = p.altitude_orbit + p.radius_earth;
    p.vel_orbit = sqrt((p.gravitational_const * p.mass_earth) / (p.semi_major_orbit)); 
    p.period_orbit = 2 * pi * (p.semi_major_orbit) / p.vel_orbit; 
    p.sun_vec_eci = [-0.63; 0.71; 0.31];

% XACT-50 ADCS

%magnetorquers parameters(not explicitly given, so just rough estimates)
%%p.turns = [225;225; 225];
%%p.cross_sec_area = [0.0000785;0.0000785;0.0000785];
p.na = 2.5;
p.max_moment_per_rod = 0.2;
p.max_current_overall = 0.24;

%reaction wheels
p.max_torque_per_wheel = 0.006;
p.satu_momentum_per_wheel = 50e-3; 
p.mass_per_wheel = 0.24;
p.height = 25e-3;
p.radius = 29e-3;
p.I0 = (1/2)*p.mass_per_wheel*(p.radius^2);
p.I = (1/4)*p.mass_per_wheel*(p.radius^2) + (1/12)*p.mass_per_wheel*(p.height)^2;
p.I_w_cw_x = [p.I0 0 0; 0 p.I 0; 0 0 p.I];
p.I_w_cw_y = [p.I 0 0; 0 p.I0 0; 0 0 p.I];
p.I_w_cw_z = [p.I 0 0; 0 p.I 0; 0 0 p.I0];
p.max_w = p.satu_momentum_per_wheel/p.I0;
p.max_w_dot = p.max_torque_per_wheel/p.I0;
p.peak_power = 9;
p.supply_voltage = 12;
p.peak_current = p.peak_power/p.supply_voltage;
p.curent_per_w_dot = p.peak_current/p.max_w_dot;

%Date
    p.date = [2025, 07, 2, 4, 47, 0]; % Y, M, D, H, M, S (IST) - Use current time for consistency
    p.jd = gregorian_to_julian(p.date); % Julian Date of simulation start

end