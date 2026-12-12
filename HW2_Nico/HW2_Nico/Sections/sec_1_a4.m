% 1.a.4 Relative position

% conosco posizione in 0
N_steps = length(step_lengths); 

x_pos = zeros(N_steps + 1, 1);
y_pos = zeros(N_steps + 1, 1);

x_pos_avg = zeros(N_steps + 1, 1);
y_pos_avg = zeros(N_steps + 1, 1);


for i = 1 : N_steps

     x_pos(i+1) = x_pos(i) + step_lengths(i) * cos(heading_steps(i));
     y_pos(i+1) = y_pos(i) + step_lengths(i) * sin(heading_steps(i));

     x_pos_avg(i+1) = x_pos_avg(i) + step_lengths(i) * cos(heading_steps_avg(i));
     y_pos_avg(i+1) = y_pos_avg(i) + step_lengths(i) * sin(heading_steps_avg(i));

end

% Errori di chiusura del cerchio rispetto a P0 = (0, 0)
closure_err     = hypot(x_pos(end),     y_pos(end));
closure_err_avg = hypot(x_pos_avg(end), y_pos_avg(end));

% Errore punto-punto tra le due traiettorie ad ogni passo k = 0 ... N_steps
err_x    = x_pos - x_pos_avg;
err_y    = y_pos - y_pos_avg;
pos_err  = hypot(err_x, err_y);          % Distanza euclidea [m]
rmse_pos = sqrt(mean(pos_err.^2));       % RMSE complessivo [m]
step_idx = (0 : N_steps).';

% PLOT 1: Confronto diretto tra i due percorsi 2D
figure('Name', '1.a.4 - Confronto Traiettorie PDR', 'Position', [80, 100, 760, 660]);

plot(x_pos, y_pos, 'r-o', 'LineWidth', 1.4, 'MarkerSize', 4, ...
    'DisplayName', sprintf('Heading istantaneo (chiusura: %.2f m)', closure_err));
hold on;
plot(x_pos_avg, y_pos_avg, 'b-s', 'LineWidth', 1.4, 'MarkerSize', 4, ...
    'DisplayName', sprintf('Heading medio (chiusura: %.2f m)', closure_err_avg));

% Partenza e punti finali
plot(0, 0, 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g', 'LineWidth', 1.5, ...
    'DisplayName', 'Partenza P_0 (0,0)');
plot(x_pos(end), y_pos(end), 'rp', 'MarkerSize', 12, 'MarkerFaceColor', 'r', ...
    'DisplayName', 'Fine (istantaneo)');
plot(x_pos_avg(end), y_pos_avg(end), 'bp', 'MarkerSize', 12, 'MarkerFaceColor', 'b', ...
    'DisplayName', 'Fine (medio)');

hold off;
axis equal;
grid on;
xlabel('x [m]');
ylabel('y [m]');
title('Confronto Traiettorie PDR: Heading Istantaneo vs Heading Medio');
legend('Location', 'best');

% PLOT 2: Errore di posizione tra le due decisioni al variare del passo k
figure('Name', '1.a.4 - Errore tra le due scelte', 'Position', [860, 100, 820, 660]);
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% Pannello superiore: distanza euclidea tra le due stime
ax1 = nexttile;
plot(step_idx, pos_err, 'k-o', 'LineWidth', 1.4, 'MarkerSize', 4, ...
    'DisplayName', 'Errore euclideo ||P_{ist}(k) - P_{avg}(k)||');
hold on;
yline(rmse_pos, 'r--', 'LineWidth', 1.3, ...
    'DisplayName', sprintf('RMSE = %.3f m', rmse_pos));
hold off;
grid on;
ylabel('Errore posizione [m]');
title(sprintf('Scarto tra Traiettoria Istantanea e Mediata (Max = %.3f m, Finale = %.3f m)', ...
    max(pos_err), pos_err(end)));
legend('Location', 'northwest');

% Pannello inferiore: errore scomposto lungo X e lungo Y
ax2 = nexttile;
plot(step_idx, err_x, '-o', 'Color', [0 0.447 0.741], 'LineWidth', 1.3, 'MarkerSize', 4, ...
    'DisplayName', '\Delta x(k) = x_{ist}(k) - x_{avg}(k)');
hold on;
plot(step_idx, err_y, '-s', 'Color', [0.85 0.325 0.098], 'LineWidth', 1.3, 'MarkerSize', 4, ...
    'DisplayName', '\Delta y(k) = y_{ist}(k) - y_{avg}(k)');
yline(0, 'k:', 'LineWidth', 1.0, 'HandleVisibility', 'off');
hold off;
grid on;
xlabel('Numero di passo k');
ylabel('Errore componente [m]');
title('Scomposizione dello scarto lungo gli assi X e Y');
legend('Location', 'best');

linkaxes([ax1, ax2], 'x');