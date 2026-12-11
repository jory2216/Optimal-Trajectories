clc
clear
% close all

% ASEN 6020 Optimal Trajectories
% Final Project

%% 2-Impulse parametric optimization

% hygeia parameters
% R = 407.2/2;        % km
% mu = 7;             % km3/s2
% T = 13.828;         % h
% omega = 2*pi/(T*3600);

% normalized parameters
R = 1;
mu = 1;

% transfer orbital dynamics
% p = @(e, phi) R * (1 - e .* cos(phi / 2));
p = @(e,phi) R*((1-e) + 2*e.*sin(phi/4).^2);

v_r1 = @(e, phi) sqrt(mu / p(e, phi)) .* e .* sin(phi / 2);
v_t1 = @(e, phi) sqrt(mu * p(e, phi)) / R;

J_pro = @(z,s,omega) 2 * sqrt(v_r1(z(1),z(2)).^2 + (s*v_t1(z(1),z(2)) - omega * R).^2);

% a = @(e,phi) p(e,phi)./(1-e.^2);
% 
% E1 = @(e,phi) acos((e-cos(phi/2))./ ...
%                    (1-e.*cos(phi/2)));
% 
% tf = @(e,phi) 2*sqrt(a(e,phi).^3/mu).* ...
%               (pi-E1(e,phi)+e.*sin(E1(e,phi)));

% discontinuity robust dynamics
a = @(e,phi) p(e,phi)./((1-e).*(1+e));

dE = @(e,phi) 2*atan2( ...
    sqrt(1+e).*sin(phi/4), ...
    sqrt(1-e).*cos(phi/4));

tf = @(e,phi) 2*sqrt(a(e,phi).^3/mu).* ...
    (dE(e,phi) + e.*sin(dE(e,phi)));

%% numerically solve
options = optimoptions('fmincon', ...
    'Display','off', ...
    'Algorithm','sqp', ...
    'ConstraintTolerance',1e-8, ...
    'OptimalityTolerance',1e-8, ...
    'MaxIterations',500, ...
    'MaxFunctionEvaluations',2000);

% constant constraints
lb = [1e-6;   1e-6     ];           
ub = [0.99;   2*pi-1e-6];   

directions = [1, -1];

% thetas = pi/12:pi/12:3*pi/2;
thetas = deg2rad(5:5:355);
omegas = 0:0.05:0.95;

% Asteroid rotation
k_pro = [0, 1, 2];
k_retro = [1, 2, 3];

Nw = length(omegas);
Nt = length(thetas);
Nk = length(k_pro);

% Prograde
xp = NaN(Nw,Nt,Nk,2);
Jpro = NaN(Nw,Nt,Nk);
exit_pro = NaN(Nw,Nt,Nk);
res_pro = NaN(Nw,Nt,Nk);

% Retrograde
xr = NaN(Nw,Nt,Nk,2);
Jretro = NaN(Nw,Nt,Nk);
exit_retro = NaN(Nw,Nt,Nk);
res_retro = NaN(Nw,Nt,Nk);

% Critical values
theta_crit = NaN(Nw,1);
J_crit = NaN(Nw,1);

% retrograde multiplier
s_pro = 1; s_retro = -1;


% % iterate over asteroid rotations
% for i = 1:2
%     s = directions(i);
%     k_i = k(i);

% iterate over normalized rotation rate
for i = 1:Nw
    omg_i = omegas(i);
    fprintf('Solving omega = %.3f (%d/%d)\n',omg_i,i,Nw);

    % loop over theta values
    for j = 1:Nt
        theta_i = thetas(j);
        
        % loop over asteroid rotations
        for l = 1:Nk
        
            for s = directions
                if s == 1
                    k_i = k_pro(l);
                else
                    k_i = k_retro(l);
                end
            
                F = @(e,phi) s*phi - theta_i - omg_i*tf(e,phi) + 2*pi*k_i;
                g = @(z) deal([], F(z(1),z(2)));
                objective = @(z) J_pro(z,s,omg_i);
            
                phiGrid = linspace(lb(2), ub(2), 121);
                bestCost = Inf;
            
                for e0 = [lb(1), 0.2, 0.6, 0.9, ub(1)]
                    fGrid = F(e0,phiGrid);
                    crossings = find(sign(fGrid(1:end-1)) .* sign(fGrid(2:end)) < 0);
                    phiSeeds = phiGrid(fGrid == 0);
            
                    for m = crossings
                        phiSeeds(end+1) = fzero(@(phi) F(e0,phi), phiGrid(m:m+1));
                    end
            
                    for phi0 = phiSeeds
                        [z,cost,flag] = fmincon(objective, [e0; phi0], ...
                            [], [], [], [], lb, ub, g, options);
            
                        residual = F(z(1),z(2));
                        if flag > 0 && abs(residual) < 1e-8 && cost < bestCost
                            bestCost = cost;
                            if s == 1
                                xp(i,j,l,:) = z;
                                Jpro(i,j,l) = cost;
                                exit_pro(i,j,l) = flag;
                                res_pro(i,j,l) = residual;
                            else
                                xr(i,j,l,:) = z;
                                Jretro(i,j,l) = cost;
                                exit_retro(i,j,l) = flag;
                                res_retro(i,j,l) = residual;
                            end
                        end
                    end
                end
            end
        end
    end
end

%% Determine critical angular separation

[Jpro_min, idx_pro] = min(Jpro, [], 3, 'omitnan');
[Jretro_min, idx_retro] = min(Jretro, [], 3, 'omitnan');

Kpro_opt = k_pro(idx_pro);
Kretro_opt = k_retro(idx_retro);

Kpro_opt(isnan(Jpro_min)) = NaN;
Kretro_opt(isnan(Jretro_min)) = NaN;

D = Jpro_min - Jretro_min;
Jmin = min(Jpro_min, Jretro_min, 'omitnan');


for i = 1:Nw

    % Find prograde-to-retrograde crossover
    idx = find(D(i,1:end-1) <= 0 & ...
               D(i,2:end) > 0, 1);

    if ~isempty(idx)

        D1 = D(i,idx);
        D2 = D(i,idx+1);

        % Linear interpolation fraction
        alpha = -D1/(D2-D1);

        theta_crit(i) = thetas(idx) + ...
            alpha*(thetas(idx+1)-thetas(idx));

        J_crit(i) = Jpro_min(i,idx) + ...
            alpha*(Jpro_min(i,idx+1)-Jpro_min(i,idx));

    end
end

%% Data check
% e_opt = x(1)
% phi_opt = rad2deg(x(2))
% tf_opt = tf(x(1),x(2))
% DV_opt = Jmin * 1000    % m/s

%% plot
% figure()
% mesh(thetas, k, Jmin*1000)
% ylabel("Angular wrapping index k")
% xlabel("Body-fixed separation angle (rad)")
% zlabel("Minimum \Delta V (m/s)")
% title("Optimal 2-Impulse \DeltaV")
% 
% figure()
% plot(rad2deg(thetas), Jmin(1,:)*1000)
% grid on
% xlabel("Body-fixed separation angle (rad)")
% ylabel("Minimum \Delta V (m/s)")
% yyaxis right
% plot(rad2deg(thetas), x(1,:,1), 'o-')
% ylabel("Eccentricity")
% title("Optimal 2-Impulse \DeltaV and Eccentricity")

% plot prograde vs retrograde for singular rotation rate
% figure()
% hold on
% grid on
% 
% plot(rad2deg(thetas), Jpro(1,:)*1000, ...
%     'b', 'LineWidth', 1.5)
% 
% plot(rad2deg(thetas), Jpro(2,:)*1000, ...
%     'r', 'LineWidth', 1.5)
% 
% plot(rad2deg(thetas), min(Jpro,[],1,'omitnan')*1000, ...
%     'k--', 'LineWidth', 1.5)
% 
% xlabel("Body-fixed angular separation (deg)")
% ylabel("Minimum \Delta V (m/s)")
% legend("Prograde","Retrograde","Minimum of both")
% xlim([0 360])
% title("Prograde vs Retrograde minimum 2-Impulse \DeltaV")

% plot Jmin  between pro and retro over range of omegas
figure()
mesh(rad2deg(thetas), omegas, Jmin)
shading interp
hold on
colorbar
grid on

plot3(rad2deg(theta_crit), omegas(:), J_crit, ...
    'k-', 'LineWidth', 3)

xlabel('Angular separation (deg)')
ylabel('Normalized rotation rate')
zlabel('Normalized minimum \Delta V')
title("Minimum Two-Impulse Transfer Cost")
view(45,30)

%%
% plot critical angle
figure()
plot(omegas,rad2deg(theta_crit),'o-', ...
    'LineWidth',1.5)
grid on

xlabel('Normalized rotation rate')
ylabel('Critical angular separation (deg)')
title('Prograde-Retrograde Transition')
ylim([0 360])

% seperated cost surfaces
figure()
surf(rad2deg(thetas),omegas,Jpro_min)
shading interp
colorbar
xlabel('\theta (deg)')
ylabel('\omega normalized')
zlabel('Normalized \Delta V')
title('Prograde (k = 0)')

figure()
surf(rad2deg(thetas),omegas,Jretro_min)
shading interp
colorbar
xlabel('\theta (deg)')
ylabel('\omega normalized')
zlabel('Normalized \Delta V')
title('Retrograde (k = 1)')

%% Optimal eccentricity
ecc = xr(:,:,:,1);
[I,J] = ndgrid(1:Nw, 1:Nt);
ecc_retro = ecc(sub2ind(size(ecc), I, J, idx_retro));
ecc_retro(isnan(Jretro_min)) = NaN;

figure()
surf(rad2deg(thetas),omegas, ecc_retro)
shading interp
colorbar
xlabel('Angular separation (deg)')
ylabel('Normalized rotation rate')
zlabel('Optimal eccentricity')
title('Retrograde Optimal Eccentricity')

ecc = xp(:,:,:,1);
[I,J] = ndgrid(1:Nw, 1:Nt);
ecc_pro = ecc(sub2ind(size(ecc), I, J, idx_pro));
ecc_pro(isnan(Jpro_min)) = NaN;

figure()
surf(rad2deg(thetas),omegas, ecc_pro)
shading interp
colorbar
xlabel('Angular separation (deg)')
ylabel('Normalized rotation rate')
zlabel('Optimal eccentricity')
title('Prograde Optimal Eccentricity')