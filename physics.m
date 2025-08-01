function [state_dot] = physics(t, state, p, B_body)

    r = state(1:3);      
    v = state(4:6);    
    e = state(7:10); 
    e = e/norm(e); %Normalize Quaternion to avoid drifiting due to accumulation of errors
    w = state(11:13);   
    w_wh = state(14:16);

    %Translational dynamics
    rcap = r/norm(r);
    force_gravity = ((p.gravitational_const*p.mass_earth*p.mass_sat)/(norm(r)^2))*(-rcap);
    accel = force_gravity/p.mass_sat;

    psi_eci = atan(2*(e(1)*e(2) + e(4)*e(3))/(1-2*(e(2)^2 + e(3)^2)));
    theta_eci = asin(2*(e(4)*e(2) - e(1)*e(3)));
    phi_eci = atan(2*(e(2)*e(3) + e(4)*e(1))/(1-2*(e(1)^2 + e(2)^2)));


    angle_wrt_orb = eci2orb(r,v, psi_eci, theta_eci, phi_eci);
    psi_orb = angle_wrt_orb(1);
    theta_orb = angle_wrt_orb(2);
    phi_orb = angle_wrt_orb(3);


    %Rotational dynamics
    edot = (1/2)*[0, w(3), -w(2), w(1); ...
                 -w(3), 0, w(1), w(2); ...
                  w(2), -w(1), 0, w(3); ...
                  -w(1), -w(2), -w(3), 0]*e;
    
    mag_torque = [0;0;0];
    torquer_current = 0;
    %Reaction wheel control 

        target = p.sun_vec_eci/norm(p.sun_vec_eci);
        z_body = [0;0;1]; %Z-axis is perpendicular to plane of the solar panels
        z_eci = body2eci(z_body, psi_eci, theta_eci, phi_eci);
        kp = eye(3)*1;
         kd = eye(3)*0.5;

        % In physics.m

% --- Robust Attitude Error Calculation ---
dot_prod = dot(z_eci, target);

% Use a small tolerance for the checks
tolerance = 1e-6;

% Case 1: Pointing is nearly correct (Angle is near 0 deg)
if (1.0 - dot_prod) < tolerance
    e = [0;0;0];

% Case 2: Pointing is nearly opposite (Angle is near 180 deg)
elseif (1.0 + dot_prod) < tolerance
    % The axis is not well-defined by the cross product, so we must create one.
    % We can find an arbitrary axis perpendicular to z_eci.
    
    % Cross z_eci with any vector that isn't parallel to it.
    % A safe choice is the X-axis, unless z_eci is aligned with it.
    if abs(z_eci(1)) < 0.9 
        perp_axis = cross(z_eci, [1;0;0]);
    else % If z_eci is aligned with X-axis, use the Y-axis instead
        perp_axis = cross(z_eci, [0;1;0]);
    end
    rotation_axis = perp_axis / norm(perp_axis);
    
    % The angle is 180 deg (pi rad), so sin(angle/2) = sin(90 deg) = 1.
    e = rotation_axis; 

% Case 3: Normal operation (Angle is between 0 and 180)
else
    cross_prod = cross(z_eci, target);
    rotation_axis = cross_prod / norm(cross_prod);
    rotation_angle = acos(dot_prod);
    e = rotation_axis * sin(rotation_angle/2);
end

       
       
       error_torque = kp*e - kd*w; 
       w_wh_dot = inv(diag([p.I0, p.I0, p.I0])) * (-error_torque);

        if abs(w_wh_dot(1)) > p.max_w_dot

            w_wh_dot(1) = sign(w_wh_dot(1))*p.max_w_dot; % Limit the rate of change for w_wh(1)
        end

        if abs(w_wh_dot(2)) > p.max_w_dot

            w_wh_dot(2) = sign(w_wh_dot(2))*p.max_w_dot; % Limit the rate of change for w_wh(1)
        end

        if abs(w_wh_dot(3)) > p.max_w_dot

            w_wh_dot(3) = sign(w_wh_dot(3))*p.max_w_dot; % Limit the rate of change for w_wh(1)
        end

        H = p.I0*w_wh;

       if (abs(w_wh(1)) > abs(p.max_w) || abs(w_wh(2)) > abs(p.max_w) || abs(w_wh(3)) > abs(p.max_w)) 

    k = 12000;
    mag_moment = k*cross(H, B_body);
    rod_current = mag_moment/(p.na); 

  total_abs_current = sum(abs(rod_current));

  if total_abs_current > p.max_current_overall
    % Calculate the scaling factor needed to bring the sum down to the max
    scaling_factor = p.max_current_overall / total_abs_current;
    % Apply the scaling factor to all components
    rod_current = rod_current * scaling_factor;
  end

    torquer_current = sum(abs(rod_current));

    mag_torque = cross((p.na*rod_current),B_body);



       end

    
    %Reaction wheel control 
  
    wheel_current = sum(abs(w_wh_dot*p.curent_per_w_dot));

    fprintf('Time: %fs \n',t);

    %External torques
    moment_total = mag_torque;

    %Euler's dynamic equations
    wdot = p.Inertia_tensor_sat \ (moment_total - cross(w, p.Inertia_tensor_sat*w) - cross(w, p.I_w_cw_x*[w_wh(1);0;0]) - cross(w, p.I_w_cw_y*[0;w_wh(2);0]) ...
        - cross(w, p.I_w_cw_z*[0;0;w_wh(3)]) - p.I_w_cw_x*[w_wh_dot(1);0;0] - p.I_w_cw_y*[0;w_wh_dot(2);0] - p.I_w_cw_z*[0;0;w_wh_dot(3)]);

    state_dot = [v; accel; edot; wdot; w_wh_dot; torquer_current; wheel_current];

end