% 1.a.3 Heading Estimation using Gyroscope

% 1) Stima del versore verticale (direzione della gravità)
a_mean_vec = mean(A, 2);                % vettore 3x1
u_g = a_mean_vec / norm(a_mean_vec);    % versore unitario

% 2) Proiezione della velocità angolare sull'asse verticale
% (in alternativa, versione semplificata: omega_vert = G(3,:).'; )
omega_vert = (u_g.' * G).';             % vettore colonna N x 1 [rad/s]

% 3) Integrazione nel tempo per ottenere l'heading continuo [rad]
theta = cumtrapz(timestep, omega_vert); % assume theta(1) = 0

% 4) Heading associato a ciascun passo rilevato
% Opzione A: valore dell'heading all'istante del passo
heading_steps = theta(step_indices);

% Opzione B (spesso più stabile per il punto 1.a.4): 
% heading medio tra il passo k e il passo k+1
heading_steps_avg = zeros(num_steps - 1, 1);
for k = 1 : (num_steps - 1)
    heading_steps_avg(k) = mean(theta(step_indices(k) : step_indices(k+1)));
end

% Plot di verifica in gradi
figure()
plot(timestep, rad2deg(theta), 'b', 'LineWidth', 1.2); hold on;
plot(timestep(step_indices), rad2deg(heading_steps), 'ro', 'MarkerFaceColor', 'r');
xlabel('Time [s]');
ylabel('Heading [deg]');
title('Estimated Heading from Gyroscope');
legend('Continuous heading', 'Heading at steps');
grid on;

