function com_res = combined_slip(R,fss,rss,m,Cf_alpha,alpha,mu,Vx,omega)

%% Pure Side Slip

% Initial data
Cz = inv(2/fss + 2/rss);                                    % Vertical Stiffness [N/mm]
Fz = m * 9.81;                                              % Vertical Load [N]
alpha_rad = deg2rad(alpha);                                    % Slip Angle [rad]

% Calculations
delta = Fz/Cz;                                              % Vertical deflection [mm]
a = sqrt((R/1000)^2 - (R/1000 - delta/1000)^2)*1000;        % Half-Length of contact patch [mm]
x = linspace(-a,a,100);                                     % Contact patch distance [mm]
qz = 3*Fz/(4.*a).*(1-(x./a).^2);                             % Force distribution per distance [N/mm]
cpy = (Cf_alpha/(2*(a/1000)^2));                            % Lateral tread element stiffness per unit length [N/(rad*m^2)]
sigma_y = tan(alpha_rad);                                   % Practical Slip [-]
v = (a - x).*sigma_y;                                       % Deflection in lateral direction [mm]
theta_y_rad = 2*cpy*(a/1000)^2/(3*mu*Fz);                   % [rad]
theta_y = theta_y_rad*180/pi;                               % [deg]
lambda = 1 - theta_y_rad*abs(tan(alpha_rad));               % [-]
alpha_sl_rad = atan(1/theta_y_rad);                         % Start of slide Slip Angle [rad]
alpha_sl = alpha_sl_rad*180/pi;                             % Start of slide Slip Angle [deg] Check if it's ok
xt_y = 2*lambda*a/1000;                                     % Transition point from adhesion to sliding [mm]

if abs(alpha_rad) <= alpha_sl_rad                                   % Lateral Force [N]
    Fy = 3*mu*Fz*theta_y_rad*sigma_y.*(1 - abs(theta_y_rad*sigma_y) + 1/3*(theta_y_rad*sigma_y).^2);
elseif abs(alpha_rad) > alpha_sl_rad & abs(alpha_rad) < pi/2
    Fy = mu*Fz*sign(alpha_rad);
end

if abs(alpha_rad) <= alpha_sl_rad                                   % Self aligning moment [N*mm]
    Mz = -mu*Fz*a*theta_y_rad*sigma_y.*(1 - 3*(theta_y_rad*sigma_y) + 3*(theta_y_rad*sigma_y).^2 - abs(theta_y_rad*sigma_y).^3);
elseif abs(alpha_rad) > alpha_sl & abs(alpha_rad) < pi/2
    Mz = 0;
end

if abs(alpha_rad) <= alpha_sl_rad                                   % Pneumatic trail [mm]
    t = -Mz/Fy;
elseif abs(alpha_rad) > alpha_sl & abs(alpha_rad) < pi/2
    t = 0;
end

%% Pure Longitudinal Slip

% Initial data
re = R - 1/3*delta;                                         % Effective rolling radius [mm]
Vsx = Vx - omega*re/1000;                                   % Longitudinal slip speed [m/s]
Vsy = -Vsx*tan(alpha_rad);                                  % Lateral velocity [m/s]
% omega_o = Vx/(re/1000);                                     % Speed of revolution (No slip) [s-1]

Vr = Vx - Vsx;                                              % Linear speed of rolling [m/s]
k = -Vsx/Vx;                                                % Longitudinal slip ratio [-]
sigma_x = k/(1 + k);                                        % Theoretical slip [-]
Cf_k = 1.5*Cf_alpha;                                        % Longitudinal tread element stiffness [N/rad]
cpx = Cf_k/(2*(a/1000)^2);                                  % Longitudinal tread element stiffness per unit length [N/(rad*m^2)]
theta_x_rad = 2/3*cpx*(a/1000)^2/(mu*Fz);

if k <= 0
    % braking
    ksl = -1/(1 + theta_x_rad);                             % Longitudinal slip ratio braking [-]
else
    % driving
    ksl = -1/(1 - theta_x_rad);                             % Longitudinal slip ratio driving [-]
end

com_res = [cpx;cpy;mu;Vr;a;Vsx;Vsy;sigma_x;sigma_y;Fz;ksl];