function int_res = interaction_combined_slip(com_res)

% com_res = combined_slip;
mu = com_res(3);
cp = mean([com_res(1),com_res(2)]);                                         % Eventually change to a non-isotropic behaviour
a = com_res(5)/1000;                                                        % Half-Length of contact patch [m]
x = linspace(-a,a,100);                                                     % Further contact patch distance [m]
Vr = com_res(4);
Vsx = com_res(6);
Vsy = com_res(7);
delta_t = (a - x)/Vr;                                                       % Time from entrence to mid part of CP [s]
Vs = [Vsx;Vsy];                                                             % Slip velocities vector [m/s]
Vs_module = norm(Vs);                                                       % Slip velocities vector module [m/s]
e = -Vs*delta_t;                                                            % Deflection of an element that is still in adhesion [m]
sigma_x = com_res(8);
sigma_y = com_res(9);
sigma = [sigma_x;sigma_y];                                                  % Theoretical ratio [-]
sigma_module = norm(sigma);                                                 % Theoretical ratio module [-]
ex = e(1,:);                                                                % Deflection of an element that is still in adhesion x [m]
ey = e(2,:);                                                                % Deflection of an element that is still in adhesion y [m]
e_module = norm(e);                                                         % Deflection of an element that is still in adhesion module [m]
Fz = com_res(10);                                                           % Vertical Load [N]
qz = 3*Fz/(4.*a).*(1-(x./a).^2);                                            % Force distribution per distance [N/m]
q_adh_aux = cp*(a - x).*sigma;
idx = sqrt(q_adh_aux(1,:).^2 + q_adh_aux(2,:).^2) > mu*qz;                  % Logical idexes of the adhesion region
xt = max(x.*idx);                                                           % Transition from adhesion to sliding region [m]
x_adh = x.*idx;
x_adh(x_adh==0) = [];                                                       % Adhesion contact patch region [m]
x_sl = x.*~idx;                                                             % Sliding contact patch region [m]                                                     
q_adh = cp*(a - x_adh).*sigma;                                              % Friction force vector adhesion region [N/m]
q_sl = -Vs/Vs_module*mu*qz;
q_sl = q_sl.*x_sl;                                                          % Friction force vector sliding region [N/m]

theta_rad = (2/3)*cp*a^2/(mu*Fz);                                           
sigma_sl = 1/theta_rad;                                                     % Slip where sliding starts [-]

if sigma_module < sigma_sl                                                  % Force module [N]
    F_module = mu*Fz*(3*theta_rad*sigma_module - ...
        3*(theta_rad*sigma_module)^2 + (theta_rad*sigma_module)^3);
else
    F_module = mu*Fz;
end

F = F_module*sigma/sigma_module;                                            % Force column vector [N]
Fx = F(1);                                                                  % Longitudinal force vector [N]
Fy = F(2);                                                                  % Lateral force vector [N]
t_m = 1/3*a*(1 - 3*abs(theta_rad*sigma_module) + ...
    3*(theta_rad*sigma_module)^2 - ...
    abs(theta_rad*sigma_module)^3)/(1 - abs(theta_rad*sigma_module) + ...
    1/3*(theta_rad*sigma_module)^2);                                        % Distance from cp centre to Fy (for sel alignment moment) [m]
Mz_m = -t_m*Fy;                                                             % Self alignment moment [N*m]

int_res = [Fx;Fy;Mz_m];