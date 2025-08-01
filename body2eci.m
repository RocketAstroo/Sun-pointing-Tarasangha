function v_eci = body2eci(v_body, psi, theta, phi)

C = [cos(theta)*cos(psi), cos(theta)*sin(psi), -sin(theta); ...
    (-cos(phi)*sin(psi) + sin(phi)*sin(theta)*cos(psi)), (cos(phi)*cos(psi) + sin(phi)*sin(theta)*sin(psi)), sin(phi)*cos(theta); ...
    (sin(phi)*sin(psi) + cos(phi)*sin(theta)*cos(psi)), (-sin(phi)*cos(psi) + cos(phi)*sin(theta)*sin(psi)), cos(phi)*cos(theta)];

v_eci = C'*v_body;

end