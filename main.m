%Main file where the simulation actual run

% Clear workspace, close figures, clear command window
clear; close all; clc;

%Getting all the parameters
p = parameters();

%Initialization of the state vector
 %Initialization of the translational parameters
  x0_eci = p.semi_major_orbit;
  y0_eci = 0;
  z0_eci = 0;
  r0_eci = [x0_eci;y0_eci;z0_eci];

  xdot0_eci = 0;
  ydot0_eci = p.vel_orbit*cos(p.inclination_orbit);
  zdot0_eci = p.vel_orbit*sin(p.inclination_orbit);
  v0_eci = [xdot0_eci;ydot0_eci;zdot0_eci];

 %Initialization of the rotational parameters
  %Initialization of euler angles 3-2-1 sequence (intrinsic rotations)
  psi0 = 0; 
  theta0 = 0; 
  phi0 = 0; 

  ang_body_wrt_orbital = [0;0;0];



  %Conversion of euler angles to euler parameters/quaternions
  e10 = sin(phi0/2)*cos(theta0/2)*cos(psi0/2) - cos(phi0/2)*sin(theta0/2)*sin(psi0/2);
  e20 = cos(phi0/2)*sin(theta0/2)*cos(psi0/2) + sin(phi0/2)*cos(theta0/2)*sin(psi0/2);
  e30 = cos(phi0/2)*cos(theta0/2)*sin(psi0/2) - sin(phi0/2)*sin(theta0/2)*cos(psi0/2);
  eta0 = cos(phi0/2)*cos(theta0/2)*cos(psi0/2) + sin(phi0/2)*sin(theta0/2)*sin(psi0/2);
  e0 = [e10; e20; e30; eta0];
  e0 = e0/ norm(e0); %For the sake of Normalization of the parameters

  %Initialization of angular velocity of the body w.r.t eci but represented in body axes
  wx0 = 0.01;
  wy0 = 0.01;
  wz0 = 0.01;
  w0 = [wx0; wy0; wz0];



  %Initialization of torquer and wheel current
  torquer_current0 = 0;
  wheel_current0 = 0;
  
%Initialization of date, time 
start_jd = gregorian_to_julian(p.date); % Julian Date of simulation start

%Step size of the RK4 step fixed solver and timespan of the simulation
h = 0.1;
no_of_orbits = 175;
tspan = [0, 50];
time_stamps = 0:h:tspan(2);
len = length(time_stamps);
current_pt = 1;

%Initialization of angular velocity of the wheels
  w_wh0 = [0;0;0];
  w_wh_x = zeros(len, 1);
w_wh_y = zeros(len, 1);
w_wh_z = zeros(len, 1);

%For plotting various B from direct igrf, sensor, filtered
Bx_I = zeros(len, 1);
By_I = zeros(len, 1);
Bz_I = zeros(len, 1);
Bx_b = zeros(len, 1);
By_b = zeros(len, 1);
Bz_b = zeros(len, 1);

psi_eci = zeros(len, 1);
theta_eci = zeros(len, 1);
phi_eci = zeros(len, 1);

psi_orb = zeros(len, 1);
theta_orb = zeros(len, 1);
phi_orb = zeros(len, 1);

ang_err = zeros(len, 1);

z_body = [0;0;1]; %Z-axis is perpendicular to plane of the solar panels
target = p.sun_vec_eci/norm(p.sun_vec_eci);

z_eci = body2eci(z_body, psi0, theta0, phi0);

ang_err(1) = acos(dot(z_eci, target));




%Initialization of the overall state vector and dhdt values
  state = zeros(length(r0_eci)+length(v0_eci)+length(e0)+length(w0) + length(w_wh0) + length(torquer_current0) + length(wheel_current0),len);
  state(:,1) = [r0_eci;v0_eci;e0;w0; w_wh0; torquer_current0; wheel_current0];

%sampling count
  count = 10;

    for j = current_pt:len-1
    
    %sampling
    if count > 9

    r = state(1:3,j);      
    v = state(4:6,j);    
    e = state(7:10,j); 
    e = e/norm(e); %Normalize Quaternion to avoid drifiting due to accumulation of errors
    w = state(11:13, j);   

    %Translational dynamics
    rcap = r/norm(r);
    force_gravity = ((p.gravitational_const*p.mass_earth*p.mass_sat)/(norm(r)^2))*(-rcap);
    accel = force_gravity/p.mass_sat;

    %Rotational dynamics
    edot = (1/2)*[0, w(3), -w(2), w(1); ...
                 -w(3), 0, w(1), w(2); ...
                  w(2), -w(1), 0, w(3); ...
                  -w(1), -w(2), -w(3), 0]*e;
    
    %Calling IGRF model
    current_jd = p.jd + time_stamps(j)/(24*3600);
    gmst_rad = gmst_rad_from_jd(current_jd);
    
    r_ecef = eci2ecef(r, gmst_rad); 
    lat_long = ecef2lat_long(r_ecef);

    [Bn_nT, Be_nT, Bd_nT] = igrf("1-Jul-2025", lat_long(1)*(180/pi), lat_long(2)*(180/pi), (p.semi_major_orbit)/1000,'geocentric');
    Bu_nT = -Bd_nT;
    Bn = Bn_nT*1e-9;
    Be = Be_nT*1e-9;
    Bu = Bu_nT*1e-9;
    B_neu = [Bn; Be; Bu];
    theta3 = 90 + atan(r_ecef(2)/r_ecef(1));
    theta1 = 90 - atan(r_ecef(3)/(sqrt(r_ecef(1)^2 + r_ecef(2)^2)));
    B_ecef = neu2ecef(B_neu,theta3,theta1);
    B_eci = ecef2eci(B_ecef, gmst_rad);

    psi = atan(2*(e(1)*e(2) + e(4)*e(3))/(1-2*(e(2)^2 + e(3)^2)));
    theta = asin(2*(e(4)*e(2) - e(1)*e(3)));
    phi = atan(2*(e(2)*e(3) + e(4)*e(1))/(1-2*(e(1)^2 + e(2)^2)));

    B_body = eci2body(B_eci, psi, theta, phi);

    count = 0;

    else 

        count = count+1;

    end
    

    Bx_I(j) = B_eci(1);
    By_I(j) = B_eci(2);
    Bz_I(j) = B_eci(3);
    Bx_b(j) = B_body(1);
    By_b(j) = B_body(2);
    Bz_b(j) = B_body(3);





        k1 = physics(time_stamps(j),state(:,j),p,B_body);
        torquer_current = k1(17);
        wheel_current = k1(18);
        k2 = physics(time_stamps(j) + (h/2),state(:,j) + (h/2)*k1,p,B_body);
        k3 = physics(time_stamps(j) + (h/2),state(:,j) + (h/2)*k2,p,B_body);
        k4 = physics(time_stamps(j) + h,state(:,j) + h*k3,p,B_body);
        
        state(:,j+1) = state(:,j) + (h/6)*(k1 + 2*k2 + 2*k3 + k4);

        w_wh_x(j+1) = state(14,j+1);
        w_wh_y(j+1) = state(15,j+1);
        w_wh_z(j+1) = state(16,j+1);


         state(17,j+1) = torquer_current;
        state(18, j+1) = wheel_current;
        
        e1 = state(7,j+1);
        e2 = state(8,j+1);
        e3 = state(9,j+1);
        e4 = state(10,j+1);
       
        psi_eci(j+1) = atan(2*(e1*e2 + e4*e3)/(1-2*(e2^2 + e3^2)));
        theta_eci(j+1) = asin(2*(e4*e2 - e1*e3));
        phi_eci(j+1) = atan(2*(e2*e3 + e4*e1)/(1-2*(e1^2 + e2^2)));


    z_body = [0;0;1]; %Z-axis is perpendicular to plane of the solar panels
     target = p.sun_vec_eci/norm(p.sun_vec_eci);

    z_eci = body2eci(z_body, psi_eci(j+1), theta_eci(j+1), phi_eci(j+1));
   ang_err(j+1) = acos(dot(z_eci, target));

     
    end
     
    disp("Simulation ended");


% Extract translational state
r_eci_sol = state(1:3,:);
v_eci_sol = state(4:6,:);
% Extract rotational state
e_sol = state(7:10, :);
angular_velocities_sol = state(11:13, :);

% --- Plotting ---
%% Satellite Orbit
figure;
plot3(r_eci_sol(1,:), r_eci_sol(2,:), r_eci_sol(3,:), "b", 'LineWidth', 2, 'DisplayName', 'Satellite Trajectory');
grid on;
hold on;
[X, Y, Z] = sphere;
X = X * p.radius_earth;
Y = Y * p.radius_earth;
Z = Z * p.radius_earth;
surf(X, Y, Z, 'FaceAlpha', 0.5, 'EdgeColor', 'none', 'DisplayName', 'Earth');
axis equal;
title('Satellite Orbit Around Earth');
xlabel('X (m)');
ylabel('Y (m)');
zlabel('Z (m)');
legend('Location', 'best'); % Call legend once after all plots for this figure
hold off;

%% Magnetic Field in ECI Frame
figure;
plot(time_stamps, Bx_I * 1e9, "b-", 'LineWidth', 1.5, 'DisplayName', 'B_x ECI'); % Convert to nT
hold on;
plot(time_stamps, By_I * 1e9, "g-", 'LineWidth', 1.5, 'DisplayName', 'B_y ECI');
plot(time_stamps, Bz_I * 1e9, "r-", 'LineWidth', 1.5, 'DisplayName', 'B_z ECI');
grid on;
xlabel("Time (sec)");
ylabel("Magnetic Field (nT)");
legend('Location', 'best'); % Call legend once after all plots for this figure
hold off;

%% Magnetic Field in Body Frame (Actual, Sensor, Filtered)
figure;
sgtitle('Magnetic Field Components in Body Frame');
% Subplot 1
subplot(3,1,1);
plot(time_stamps, Bx_b * 1e9, "b-", 'LineWidth', 1.5, 'DisplayName', 'B_x Body (Actual)');
hold on;

grid on;
xlabel("Time (sec)");
ylabel("B_x (nT)");
title('X-component of Magnetic Field');
legend('Location', 'best'); % Call legend once per subplot
hold off;

% Subplot 2
subplot(3,1,2);
plot(time_stamps, By_b * 1e9, "b-", 'LineWidth', 1.5, 'DisplayName', 'B_y Body (Actual)');
hold on;

grid on;
xlabel("Time (sec)");
ylabel("B_y (nT)");
title('Y-component of Magnetic Field');
legend('Location', 'best'); % Call legend once per subplot
hold off;

% Subplot 3
subplot(3,1,3);
plot(time_stamps, Bz_b * 1e9, "b-", 'LineWidth', 1.5, 'DisplayName', 'B_z Body (Actual)');
hold on;

grid on;
xlabel("Time (sec)");
ylabel("B_z (nT)");
title('Z-component of Magnetic Field');
legend('Location', 'best'); % Call legend once per subplot
hold off;

%% Euler Angles (Separate Figures)
figure;
plot(time_stamps, psi_orb * 180/pi, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Actual $\psi$');
hold on

grid on;
title("Yaw ($\psi$) vs Time", 'Interpreter', 'latex');
xlabel("Time (sec)");
ylabel("Angle (deg)");
hold off;

figure;
plot(time_stamps, theta_orb * 180/pi, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Actual $\theta$');
hold on

grid on;
title("Pitch ($\theta$) vs Time", 'Interpreter', 'latex');
xlabel("Time (sec)");
ylabel("Angle (deg)");
hold off;

figure;
plot(time_stamps, phi_orb * 180/pi, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Actual $\phi$');
hold on

grid on;
title("Roll ($\phi$) vs Time", 'Interpreter', 'latex');
xlabel("Time (sec)");
ylabel("Angle (deg)");
hold off;

%% Angular Velocities (Actual, Sensor, Filtered)
figure;
sgtitle('Satellite Angular Velocities in Body Frame');
% Subplot 1
subplot(3,1,1);
plot(time_stamps, angular_velocities_sol(1, :) * 180/pi, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Actual $\omega_x$');
hold on;

grid on;
title('Angular Velocity omega_x vs Time', 'Interpreter', 'latex');
xlabel("Time (sec)");
ylabel("omega_x (deg/s)", 'Interpreter', 'latex');
legend('Location', 'best');
hold off;

% Subplot 2
subplot(3,1,2);
plot(time_stamps, angular_velocities_sol(2, :) * 180/pi, 'g-', 'LineWidth', 1.5, 'DisplayName', 'Actual $\omega_y$');
hold on;

grid on;
title('Angular Velocity omega_y vs Time', 'Interpreter', 'latex');
xlabel("Time (sec)");
ylabel("omega_y (deg/s)", 'Interpreter', 'latex');
legend('Location', 'best');
hold off;

% Subplot 3
subplot(3,1,3);
plot(time_stamps, angular_velocities_sol(3, :) * 180/pi, 'y-', 'LineWidth', 1.5, 'DisplayName', 'Actual $\omega_z$');
hold on;

grid on;
title('Angular Velocity omega_z vs Time', 'Interpreter', 'latex');
xlabel("Time (sec)");
ylabel("omega_z (deg/s)", 'Interpreter', 'latex');
legend('Location', 'best');
hold off;

%% current
figure;
plot(time_stamps, abs(state(17,:)), "b-", 'LineWidth', 1.5, 'DisplayName', 'Torquer Current');
hold on;
xlabel("Time (sec)");
ylabel("Current (A)");
title('Torquer current');
legend('Location', 'best');
hold off;

figure;
plot(time_stamps, abs(state(18,:)), "b-", 'LineWidth', 1.5, 'DisplayName', 'Wheel Current');
hold on;
xlabel("Time (sec)");
ylabel("Current (A)");
title('Wheel current');
legend('Location', 'best');
hold off;

figure;
plot(time_stamps, abs(state(17, :)+state(18,:)), "b-", 'LineWidth', 1.5, 'DisplayName', 'Total Current');
hold on;
xlabel("Time (sec)");
ylabel("Current (A)");
title('Total current');
legend('Location', 'best');
hold off;

figure;
plot(time_stamps, abs(state(17,:))*5 +state(18,:)*12 , "r-", 'LineWidth', 1.5, 'DisplayName', 'Power');
hold on;
xlabel("Time (sec)");
ylabel("Power (W)");
title('Power');
legend('Location', 'best');
hold off;

figure;
plot(time_stamps, ang_err * 180/pi, "r-", 'LineWidth', 1.5, 'DisplayName', 'Error angle');
hold on;
xlabel("Time (sec)");
ylabel("Angle err (deg)");
title('Angle error with the target');
hold off;

%% Angular Velocities of wheels
figure;
sgtitle('Angular Velocities of the wheel');
% Subplot 1
subplot(3,1,1);
plot(time_stamps,  abs(w_wh_x) * 180/pi, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Actual w_wh_x');
hold on;

grid on;
title('w_wh_x vs Time', 'Interpreter', 'latex');
xlabel("Time (sec)");
ylabel("w_wh_x (deg/s)", 'Interpreter', 'latex');
legend('Location', 'best');
hold off;

% Subplot 2
subplot(3,1,2);
plot(time_stamps,  abs(w_wh_y) * 180/pi, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Actual w_wh_y');
hold on;

grid on;
title('w_wh_y vs Time', 'Interpreter', 'latex');
xlabel("Time (sec)");
ylabel("w_wh_y (deg/s)", 'Interpreter', 'latex');
legend('Location', 'best');
hold off;

% Subplot 3
subplot(3,1,3);
plot(time_stamps,  abs(w_wh_z) * 180/pi, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Actual w_wh_z');
hold on;

grid on;
title('w_wh_z vs Time', 'Interpreter', 'latex');
xlabel("Time (sec)");
ylabel("w_wh_z (deg/s)", 'Interpreter', 'latex');
legend('Location', 'best');
hold off;

