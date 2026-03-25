clc;
clear;

% Define the system parameters and range for alpha
alpha_range = linspace(-3, -0.25, 300);  % Define range for alpha
V_final = [];
Liapunov = zeros(1, length(alpha_range));  % Pre-allocate Lyapunov exponent array
contatore=0;
% Loop through different alpha values
for j = 1:length(alpha_range)
    alpha = alpha_range(j);
    contatore = contatore + 1 
    % Define parameters a, b, c based on alpha
    a = 0.2 + 0.09 * alpha;
    b = 0.2 - 0.06 * alpha;
    c = 5.7 - 1.18 * alpha;

    % Define the primary system of equations (dydt)
    dydt = @(t, Y) [-Y(2) - Y(3);
                    Y(1) + a * Y(2);
                    b + Y(3) * (Y(1) - c)];
                
    % Initial conditions and time span for dydt
    Y0 = [0.1, 0.1, 0.1];
    tspan = [0 5000];
    [T, Y] = ode45(dydt, tspan, Y0);

    % Define the velocity system of equations (dvdt) using the full Y solution


    dvdt = @(t, Z) [-Z(2) - Z(3);
                    Z(1) + a * Z(2);
                    b + Z(3) * (Z(1) - c);
                    -Z(5) - Z(6);
                    Z(4) + a * Z(5);
                    Z(4) * Z(3) + Z(6) * (Z(1) - c)];
    
    % Initial conditions for dvdt
    V0 = [Y(end,1),Y(end,2),Y(end,3),1/sqrt(3), 1/sqrt(3), 1/sqrt(3)];
    [T, Z] = ode45(dvdt, tspan, V0);
    
    % Calculate the final magnitude of V for Lyapunov exponent
    V_final(j) = sqrt(Z(end,4)^2 + Z(end,5)^2 + Z(end,6)^2);
    Liapunov(j) = (1 / T(end)) * log(V_final(j));

    % Plot 3D phase space for velocity
%     figure(1)
%     plot3(Z(:,4), Z(:,5), Z(:,6));
%     xlabel('V_x');
%     ylabel('V_y');
%     zlabel('V_z');
%     title(['3D Phase Space Projection of Velocity, \alpha = ', num2str(alpha)]);
%     hold on;  % Keep all plots on the same figure
end

% hold off;  % Release the hold after the loop completes

% Plot Lyapunov exponent vs. alpha
figure(2)
plot(alpha_range, Liapunov, 'b-', 'LineWidth', 1.5);
xlabel('\alpha');
ylabel('Lyapunov Exponent');
title('Lyapunov Exponent vs. \alpha');
