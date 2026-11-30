
%% ================================================================
%  TEMPLATE GRAFICI GENERICO
%  Esempi con dati qualsiasi (sinusoidi, gaussiane 2D, statistiche, filtri):
%  copia il blocco che ti serve e sostituisci i dati con i tuoi.
%  - Font e dimensioni sono decisi UNA VOLTA SOLA nella sezione 0
%  - Ogni grafico ha titolo, xlabel e ylabel (zlabel nei 3D)
%  - Nessuna funzione locale: tutto in un unico script
%% ================================================================
clc; close all; clear;


%% 0. STILE GLOBALE (cambi FS e cambia tutto)
FS = 12;                                            % dimensione font di TUTTO
set(groot, 'defaultAxesFontSize', FS);              % numeri sugli assi
set(groot, 'defaultAxesFontName', 'Helvetica');
set(groot, 'defaultTextFontSize', FS);              % testi
set(groot, 'defaultTextFontName', 'Helvetica');
set(groot, 'defaultLegendFontSize', FS);            % legende
set(groot, 'defaultColorbarFontSize', FS);          % colorbar
set(groot, 'defaultAxesTitleFontSizeMultiplier', 1);   % titolo grande come le label
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1);
set(groot, 'defaultAxesTitleFontWeight', 'bold');
set(groot, 'defaultLineLineWidth', 1.5);
set(groot, 'defaultFigureColor', 'w');

% Dimensioni delle finestre [x y larghezza altezza]
pos_3x1 = [100 100  900 900];     % 3 grafici in colonna
pos_2x2 = [100 100 1100 800];     % 4 grafici
pos_1x3 = [100 100 1500 450];     % 3 grafici affiancati
pos_2x3 = [100 100 1500 800];     % 6 grafici

col = lines(3);                   % 3 colori fissi, usati sempre nello stesso ordine


%% DATI DI ESEMPIO
% Un asse temporale e un segnale rumoroso
t = linspace(0, 10, 500).';                          % COLONNA
x_pulito   = sin(2*pi*0.5*t) .* exp(-0.1*t);         % sinusoide che si smorza
x_rumoroso = x_pulito + 0.2*randn(size(t));

% Una griglia 2D: righe = y, colonne = x
x = linspace(-3, 3, 201);                            % RIGA
y = linspace(-2, 2, 161).';                          % COLONNA
[X, Y] = meshgrid(x, y);
x0 = 0.5;   y0 = -0.3;                               % centro delle gaussiane
sx_list = [0.4 0.8 1.2];                             % tre larghezze diverse
leg_s   = {'\sigma_x = 0.4', '\sigma_x = 0.8', '\sigma_x = 1.2'};
Zs = zeros(length(y), length(x), 3);
for k = 1:3
    Zs(:,:,k) = exp(-((X-x0).^2/(2*sx_list(k)^2) + (Y-y0).^2/(2*0.5^2)));
end


%% FIG 1 - TRE GRAFICI IN COLONNA: segnale rumoroso, filtrato, residuo
M = 15;                                              % lunghezza della media mobile
x_filtrato = filter(ones(M,1)/M, 1, x_rumoroso);
residuo    = x_rumoroso - x_filtrato;

figure('Name', 'Fig 1 - 3 grafici in colonna', 'Position', pos_3x1);

subplot(3,1,1); plot(t, x_rumoroso, 'b'); grid on;
title('Segnale rumoroso');
xlabel('Tempo [s]'); ylabel('Ampiezza [a.u.]');

subplot(3,1,2); plot(t, x_filtrato, 'r'); grid on;
title(sprintf('Segnale filtrato (media mobile su %d campioni)', M));
xlabel('Tempo [s]'); ylabel('Ampiezza [a.u.]');

subplot(3,1,3); plot(t, residuo, 'k'); grid on;
title('Residuo (rumoroso - filtrato)');
xlabel('Tempo [s]'); ylabel('Ampiezza [a.u.]');


%% FIG 2 - QUATTRO GRAFICI: tre curve separate + confronto sovrapposto
f_list = [0.5 1 2];
leg_f  = {'f = 0.5 Hz', 'f = 1 Hz', 'f = 2 Hz'};
figure('Name', 'Fig 2 - 4 grafici', 'Position', pos_2x2);

for i = 1:3
    subplot(2,2,i);
    plot(t, sin(2*pi*f_list(i)*t), 'Color', col(i,:)); grid on;
    title(['Sinusoide, ' leg_f{i}]);
    xlabel('Tempo [s]'); ylabel('Ampiezza [a.u.]');
end

subplot(2,2,4); hold on;
stili = {'-', '--', ':'};
for i = 1:3
    plot(t, sin(2*pi*f_list(i)*t), stili{i}, 'Color', col(i,:));
end
grid on; xlim([0 4]); legend(leg_f, 'Location', 'northeast');
title('Confronto (primi 4 s)');
xlabel('Tempo [s]'); ylabel('Ampiezza [a.u.]');


%% FIG 3 - SEI GRAFICI 2D: mappe (riga 1: lineare, riga 2: dB), colonne = parametro
figure('Name', 'Fig 3 - 6 mappe 2D', 'Position', pos_2x3);
for k = 1:3
    subplot(2,3,k);                                   % riga 1: scala lineare
    imagesc(x, y, Zs(:,:,k));
    set(gca, 'YDir', 'normal'); caxis([0 1]); colormap(jet);
    cb = colorbar; ylabel(cb, 'Valore normalizzato');
    title(['Scala lineare, ' leg_s{k}]);
    xlabel('x'); ylabel('y');

    subplot(2,3,3+k);                                 % riga 2: scala in dB
    imagesc(x, y, 20*log10(Zs(:,:,k) + eps));
    set(gca, 'YDir', 'normal'); caxis([-40 0]); colormap(jet);
    cb = colorbar; ylabel(cb, 'Valore [dB]');
    title(['Scala in dB, ' leg_s{k}]);
    xlabel('x'); ylabel('y');
end


%% FIG 4 - QUATTRO GRAFICI a piu' variabili: mappa + contorni, zoom, due sezioni
k = 2;                                                % uso la seconda gaussiana
figure('Name', 'Fig 4 - mappa e sezioni (4 grafici)', 'Position', pos_2x2);

% (1) mappa con linee di livello e punto di massimo
subplot(2,2,1);
imagesc(x, y, Zs(:,:,k));
set(gca, 'YDir', 'normal'); caxis([0 1]); colormap(jet); hold on;
contour(x, y, Zs(:,:,k), [0.25 0.5 0.75], 'w', 'LineWidth', 1.5);   % linee di livello
plot(x0, y0, 'w+', 'MarkerSize', 12);                                % massimo
cb = colorbar; ylabel(cb, 'Valore normalizzato');
title('Mappa con linee di livello (25%, 50%, 75%)');
xlabel('x'); ylabel('y');

% (2) zoom attorno al massimo
subplot(2,2,2);
ix = abs(x - x0) <= 1.5;
iy = abs(y - y0) <= 1;
imagesc(x(ix), y(iy), Zs(iy, ix, k));
set(gca, 'YDir', 'normal'); caxis([0 1]); colormap(jet);
cb = colorbar; ylabel(cb, 'Valore normalizzato');
title('Zoom attorno al massimo');
xlabel('x'); ylabel('y');

% (3) sezione lungo x (a y = y0) per i tre parametri
[~, jy] = min(abs(y - y0));
subplot(2,2,3); hold on;
for j = 1:3
    plot(x, Zs(jy, :, j), 'Color', col(j,:));
end
grid on; legend(leg_s, 'Location', 'northeast');
title('Sezione lungo x (a y = y_0)');
xlabel('x'); ylabel('Valore normalizzato');

% (4) sezione lungo y (a x = x0) per i tre parametri
[~, jx] = min(abs(x - x0));
subplot(2,2,4); hold on;
for j = 1:3
    plot(y, Zs(:, jx, j), 'Color', col(j,:));
end
grid on; legend(leg_s, 'Location', 'northeast');
title('Sezione lungo y (a x = x_0)');
xlabel('y'); ylabel('Valore normalizzato');


%% FIG 5 - TRE GRAFICI 3D: superfici diverse
r  = sqrt(X.^2 + Y.^2);
Zg = Zs(:,:,2);                                       % gaussiana
Zr = sin(3*r + eps) ./ (3*r + eps);                   % onda radiale che si smorza
Zp = (X.^2 - Y.^2) / 4;                               % sella
Zlist  = {Zg, Zr, Zp};
titoli = {'Gaussiana 2D', 'Onda radiale', 'Sella'};

figure('Name', 'Fig 5 - 3 superfici 3D', 'Position', pos_1x3);
for j = 1:3
    subplot(1,3,j);
    surf(x, y, Zlist{j});
    shading interp; colormap(jet); view(-40, 35); grid on;
    title(titoli{j});
    xlabel('x'); ylabel('y'); zlabel('z');
end


%% FIG 6 - TRE GRAFICI di tipo diverso: contorni pieni, scatter colorato, barre d'errore
figure('Name', 'Fig 6 - tipi diversi (3 grafici)', 'Position', pos_1x3);

subplot(1,3,1);                                       % contorni pieni
contourf(x, y, Zs(:,:,2), 10);
colormap(jet); cb = colorbar; ylabel(cb, 'Valore normalizzato');
title('Contorni pieni');
xlabel('x'); ylabel('y');

subplot(1,3,2);                                       % scatter colorato da una terza variabile
xs = randn(200,1);
ys = 0.5*xs + 0.5*randn(200,1);
scatter(xs, ys, 25, xs.^2 + ys.^2, 'filled'); grid on;
colormap(gca, jet); cb = colorbar; ylabel(cb, 'Distanza dall''origine^2');
title('Scatter colorato da una terza variabile');
xlabel('Variabile 1'); ylabel('Variabile 2');

subplot(1,3,3);                                       % barre d'errore
xe = 1:6;
ye = [2 3.1 3.9 5.2 5.8 7.1];
ee = 0.3 + 0.2*rand(1,6);
errorbar(xe, ye, ee, 'o-'); grid on; xlim([0 7]);
title('Misure con barre d''errore');
xlabel('Prova'); ylabel('Valore misurato');


%% FIG 7 - QUATTRO GRAFICI con scale logaritmiche
figure('Name', 'Fig 7 - scale logaritmiche (4 grafici)', 'Position', pos_2x2);

% (1) semilogy
tt = 0:0.1:10;
subplot(2,2,1);
semilogy(tt, exp(-tt/1), 'Color', col(1,:)); hold on;
semilogy(tt, exp(-tt/3), 'Color', col(2,:)); grid on;
legend({'\tau = 1 s', '\tau = 3 s'}, 'Location', 'northeast');
title('Decadimento esponenziale (semilog)');
xlabel('Tempo [s]'); ylabel('Ampiezza');

% (2) loglog
xv = logspace(-1, 2, 40);
subplot(2,2,2);
loglog(xv, 1./xv,   'Color', col(1,:)); hold on;
loglog(xv, 1./xv.^2, 'Color', col(2,:)); grid on;
legend({'1/x', '1/x^2'}, 'Location', 'northeast');
title('Leggi di potenza (log-log)');
xlabel('x'); ylabel('y');

% (3) dB-dB: 10*log10 su entrambi gli assi
P_dB = -10:2:30;   P = 10.^(P_dB/10);
err_a = 1 ./ (1 + 5*P);
err_b = 1 ./ (1 + P);
subplot(2,2,3); hold on;
plot(P_dB, 10*log10(err_a), 'o-', 'Color', col(1,:));
plot(P_dB, 10*log10(err_b), 's-', 'Color', col(2,:));
plot(P_dB, 10*log10(1./(5*P)), 'k--');
grid on; legend({'Metodo A', 'Metodo B', 'Limite teorico A'}, 'Location', 'southwest');
title('Errore vs rapporto segnale/rumore (dB-dB)');
xlabel('Rapporto segnale/rumore [dB]'); ylabel('10log_{10}(errore)');

% (4) semilogx: modulo in dB di un filtro passa-basso del primo ordine
f  = logspace(0, 4, 200);   fc = 100;
H  = 1 ./ (1 + 1j*f/fc);
subplot(2,2,4);
semilogx(f, 20*log10(abs(H)), 'Color', col(1,:)); hold on;
semilogx([f(1) f(end)], [-3 -3], 'k--'); grid on; ylim([-40 5]);
legend({'|H(f)|', '-3 dB'}, 'Location', 'southwest');
title('Risposta di un filtro passa-basso');
xlabel('Frequenza [Hz]'); ylabel('Modulo [dB]');


%% FIG 8 - QUATTRO GRAFICI di statistica
figure('Name', 'Fig 8 - statistica (4 grafici)', 'Position', pos_2x2);

dati = randn(2000, 1);

% (1) istogramma con densita' teorica sovrapposta
subplot(2,2,1);
histogram(dati, 30, 'Normalization', 'pdf'); hold on;
xg = linspace(-4, 4, 200);
plot(xg, exp(-xg.^2/2)/sqrt(2*pi), 'r'); grid on;
legend({'Istogramma', 'Gaussiana teorica'}, 'Location', 'northeast');
title('Istogramma di 2000 campioni');
xlabel('Valore'); ylabel('Densita'' di probabilita''');

% (2) funzione di distribuzione empirica
subplot(2,2,2);
ds = sort(dati);
plot(ds, (1:length(ds))/length(ds)); grid on;
title('Distribuzione cumulativa empirica');
xlabel('Valore'); ylabel('Probabilita''');

% (3) grafico a barre
subplot(2,2,3);
bar([12 19 7 15]); grid on;
set(gca, 'XTickLabel', {'A', 'B', 'C', 'D'});
title('Confronto tra categorie');
xlabel('Categoria'); ylabel('Conteggio');

% (4) dati con retta di regressione
xp = 0:0.5:10;
yp = 2*xp + 1 + randn(size(xp));
p  = polyfit(xp, yp, 1);
subplot(2,2,4);
plot(xp, yp, 'o'); hold on;
plot(xp, polyval(p, xp), 'r-'); grid on;
legend({'Dati', 'Retta di regressione'}, 'Location', 'northwest');
title(sprintf('Regressione lineare (pendenza = %.2f)', p(1)));
xlabel('x'); ylabel('y');


%% FIG 9 - QUATTRO GRAFICI di analisi in frequenza: segnale, spettro, filtro
fs = 100;                                             % frequenza di campionamento [Hz]
ts = (0:1/fs:5-1/fs).';
s  = sin(2*pi*5*ts) + 0.5*sin(2*pi*20*ts) + 0.3*randn(size(ts));
Ns = length(s);

figure('Name', 'Fig 9 - analisi in frequenza (4 grafici)', 'Position', pos_2x2);

subplot(2,2,1);
plot(ts(1:200), s(1:200)); grid on;
title('Segnale nel tempo (primi 2 s)');
xlabel('Tempo [s]'); ylabel('Ampiezza [a.u.]');

subplot(2,2,2);
S   = abs(fft(s)) / Ns;
fax = (0:Ns-1) * fs / Ns;
plot(fax(1:Ns/2), 20*log10(S(1:Ns/2) + eps)); grid on;
title('Spettro del segnale');
xlabel('Frequenza [Hz]'); ylabel('Modulo [dB]');

subplot(2,2,3);
h = ones(1,10)/10;                                    % media mobile su 10 campioni
stem(0:9, h, 'filled'); grid on;
title('Risposta impulsiva del filtro');
xlabel('n [campioni]'); ylabel('h[n]');

subplot(2,2,4);
Nf = 1024;
Hf = fft(h, Nf);
ff = (0:Nf/2-1) * fs / Nf;
plot(ff, 20*log10(abs(Hf(1:Nf/2)) + eps)); grid on; ylim([-60 5]);
title('Risposta in frequenza del filtro');
xlabel('Frequenza [Hz]'); ylabel('Modulo [dB]');
