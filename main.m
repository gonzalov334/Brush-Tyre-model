clear
clc

%% -------------- BRUSH MODEL MAIN SCRIPT --------------
R = 300;                                                    % Tyre radius [mm]
fss = 120;                                                  % Front Spring Stiffness [N/mm]
rss = 170;                                                  % Rear Spring Stiffness [N/mm]
m_fr = 300;                                                 % FR mass [kg]
m_fl = 300;                                                 % FL mass [kg]
m_rr = 450;                                                 % RR mass [kg]
m_rl = 450;                                                 % RL mass [kg]
Cf_alpha = 1.27e5;                                          % Lateral tread element stiffness [N/rad]
mu = 0.95;                                                  % Dry conditions slip coefficient [-]
Vx = 60;                                                    % Longitudinal velocity [m/s]
omega = Vx/(R/1000);                                        % Speed of revolution (Assuming any slip) [s-1]

%% -------------- OBTAINING RESULTS FROM OUR FUNCTIONS --------------
FR_res = forces_vs_slip(R,fss,rss,m_fr,Cf_alpha,mu,Vx,omega);
FL_res = forces_vs_slip(R,fss,rss,m_fl,Cf_alpha,mu,Vx,omega);
RR_res = forces_vs_slip(R,fss,rss,m_rr,Cf_alpha,mu,Vx,omega);
RL_res = forces_vs_slip(R,fss,rss,m_rl,Cf_alpha,mu,Vx,omega);

%% -------------- LONG. FORCE VS SLIP ANGLES PLOTS --------------
figure
tyres_res = tiledlayout(2,2);
title(tyres_res,"Lateral Force VS Longitudinal Force")
nexttile
plot_tyres_res(FL_res(3,:),FL_res(1,:),"Front Left Tyre","Slip Angle (deg)","Longitudinal Force (N)")

nexttile
plot_tyres_res(FR_res(3,:),FR_res(1,:),"Front Right Tyre","Slip Angle (deg)","Longitudinal Force (N)")

nexttile
plot_tyres_res(RL_res(3,:),RL_res(1,:),"Rear Left Tyre","Slip Angle (deg)","Longitudinal Force (N)")

nexttile
plot_tyres_res(RR_res(3,:),RR_res(1,:),"Rear Right Tyre","Slip Angle (deg)","Longitudinal Force (N)")

%% -------------- FRICTION CIRCLE --------------
figure
tyres_res = tiledlayout(2,2);
title(tyres_res,"Tyres Longitudinal Force VS Slip Angles")
nexttile
plot_tyres_res(FL_res(1,:),FL_res(2,:),"Front Left Tyre","Longitudinal Force (N)","Lateral Force (N)")
axis equal

nexttile
plot_tyres_res(FR_res(1,:),FR_res(2,:),"Front Right Tyre","Longitudinal Force (N)","Lateral Force (N)")
axis equal

nexttile
plot_tyres_res(RL_res(1,:),RL_res(2,:),"Rear Left Tyre","Longitudinal Force (N)","Lateral Force (N)")
axis equal

nexttile
plot_tyres_res(RR_res(1,:),RR_res(2,:),"Rear Right Tyre","Longitudinal Force (N)","Lateral Force (N)")
axis equal

%% -------------- SELF ALIGNMENT MOMENT VS SLIP ANGLE --------------
figure
tyres_forces = tiledlayout(2,2);
title(tyres_forces,"Self Alignment Moment VS Slip Angle")
nexttile
plot_tyres_res(FL_res(3,:),FL_res(4,:),"Front Left Tyre","Slip Angle (deg)","Moment (N*m)")

nexttile
plot_tyres_res(FR_res(3,:),FR_res(4,:),"Front Right Tyre","Slip Angle (deg)","Moment (N*m)")

nexttile
plot_tyres_res(RL_res(3,:),RL_res(4,:),"Rear Left Tyre","Slip Angle (deg)","Moment (N*m)")

nexttile
plot_tyres_res(RR_res(3,:),RR_res(4,:),"Rear Right Tyre","Slip Angle (deg)","Moment (N*m)")

%% -------------- LATERAL FORCE VS SLIP ANGLE --------------
figure
tyres_forces = tiledlayout(2,2);
title(tyres_forces,"Lateral Force VS Slip Angle")
nexttile
plot_tyres_res(FL_res(3,:),FL_res(2,:),"Front Left Tyre","Slip Angle (deg)","Lateral Force (N)")

nexttile
plot_tyres_res(FR_res(3,:),FR_res(2,:),"Front Right Tyre","Slip Angle (deg)","Lateral Force (N)")

nexttile
plot_tyres_res(RL_res(3,:),RL_res(2,:),"Rear Left Tyre","Slip Angle (deg)","Lateral Force (N)")

nexttile
plot_tyres_res(RR_res(3,:),RR_res(2,:),"Rear Right Tyre","Slip Angle (deg)","Lateral Force (N)")

%% -------------- SELF ALIGNMENT MOMENT VS LON. FORCE --------------
figure
tyres_forces = tiledlayout(2,2);
title(tyres_forces,"Self Alignment Moment VS Long. Force")
nexttile
plot_tyres_res(FL_res(1,:),FL_res(4,:),"Front Left Tyre","Longitudinal Force (N)","Moment (N*m)")

nexttile
plot_tyres_res(FR_res(1,:),FR_res(4,:),"Front Right Tyre","Longitudinal Force (N)","Moment (N*m)")

nexttile
plot_tyres_res(RL_res(1,:),RL_res(4,:),"Rear Left Tyre","Longitudinal Force (N)","Moment (N*m)")

nexttile
plot_tyres_res(RR_res(1,:),RR_res(4,:),"Rear Right Tyre","Longitudinal Force (N)","Moment (N*m)")

%% -------------- FUNCTIONS --------------
function F_res = forces_vs_slip(R,fss,rss,m,Cf_alpha,mu,Vx,omega)
    alpha = linspace(-20,20,500);
    Fx_r = zeros(size(alpha));
    Fy_r = zeros(size(alpha));
    Mz = zeros(size(alpha));
    
    for s = 1:size(alpha,2)
        com_res_main = combined_slip(R,fss,rss,m,Cf_alpha,alpha(s),mu,Vx,omega);
        int_res_main = interaction_combined_slip(com_res_main);
        Fx_r(s) = int_res_main(1);
        Fy_r(s) = int_res_main(2);
        Mz(s) = int_res_main(3);
    end
    F_res = [Fx_r;Fy_r;alpha;Mz];
end

function plot_tyres_res(Xdata,Ydata,title_plot,Xlabel,Ylabel)
    plot(Xdata,Ydata)
    xlabel(Xlabel)
    ylabel(Ylabel)
    title(title_plot)
    grid on
end