
%% ================================================================
%  ALTRI MODI DI RAPPRESENTARE DATI A PIU' VARIABILI
%  Esempi con dati generici, stesso stile del template precedente.
%  Ogni grafico ha titolo, xlabel e ylabel (zlabel nei 3D).
%% ================================================================
clc; close all; clear;


%% 0. STILE GLOBALE (uguale al template precedente)
FS = 12;
set(groot, 'defaultAxesFontSize', FS);
set(groot, 'defaultAxesFontName', 'Helvetica');
set(groot, 'defaultTextFontSize', FS);
set(groot, 'defaultTextFontName', 'Helvetica');
set(groot, 'defaultLegendFontSize', FS);
set(groot, 'defaultColorbarFontSize', FS);
set(groot, 'defaultAxesTitleFontSizeMultiplier', 1);
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1);
set(groot, 'defaultAxesTitleFontWeight', 'bold');
set(groot, 'defaultLineLineWidth', 1.5);
set(groot, 'defaultFigureColor', 'w');

pos_2x2 = [100 100 1100 800];
pos_1x3 = [100 100 1500 450];
col = lines(3);


%% DATI DI ESEMPIO
% Una superficie z = f(x,y) su una griglia piu' grossolana (si vede meglio la rete)
[Xc, Yc] = meshgrid(linspace(-3,3,41), linspace(-2,2,31));
Zc = sin(Xc) .* cos(Yc) .* exp(-(Xc.^2 + Yc.^2)/8);


%% FIG 1 - QUATTRO GRAFICI 3D: curva, nuvola di punti, rete, superficie + contorni
figure('Name', 'Fig 1 - 3D (4 grafici)', 'Position', pos_2x2);

% (1) plot3: una curva nello spazio (3 variabili che dipendono da un parametro)
subplot(2,2,1);
th = linspace(0, 6*pi, 300);
plot3(cos(th), sin(th), th/(2*pi)); grid on; view(-35, 25);
title('Curva 3D (plot3)');
xlabel('x'); ylabel('y'); zlabel('z');

% (2) scatter3: posizione = 3 variabili, colore = 4a, dimensione = 5a
subplot(2,2,2);
np = 150;
px = randn(np,1);  py = randn(np,1);  pz = randn(np,1);
pc = px.^2 + py.^2;                    % quarta variabile -> colore
ps = 20 + 80*rand(np,1);               % quinta variabile -> dimensione
scatter3(px, py, pz, ps, pc, 'filled'); grid on; view(-35, 25);
colormap(gca, jet); cb = colorbar; ylabel(cb, 'Quarta variabile (colore)');
title('Nuvola di punti (colore e dimensione)');
xlabel('x'); ylabel('y'); zlabel('z');

% (3) mesh: solo la rete (wireframe), utile quando la superficie piena copre troppo
subplot(2,2,3);
mesh(Xc, Yc, Zc); colormap(gca, jet); view(-40, 35);
title('Rete (mesh)');
xlabel('x'); ylabel('y'); zlabel('z');

% (4) surfc: superficie con le linee di livello proiettate sotto
subplot(2,2,4);
surfc(Xc, Yc, Zc); shading interp; colormap(gca, jet); view(-40, 35);
title('Superficie con contorni (surfc)');
xlabel('x'); ylabel('y'); zlabel('z');


%% FIG 2 - QUATTRO GRAFICI 2D di una funzione a due variabili / matrici
figure('Name', 'Fig 2 - 2D (4 grafici)', 'Position', pos_2x2);

% (1) linee di livello con i valori scritti sopra
subplot(2,2,1);
[C, h] = contour(Xc, Yc, Zc, 8, 'k');
clabel(C, h); grid on;
title('Linee di livello con etichette');
xlabel('x'); ylabel('y');

% (2) pcolor: celle colorate, interpolate
subplot(2,2,2);
pcolor(Xc, Yc, Zc); shading interp; colormap(gca, jet);
cb = colorbar; ylabel(cb, 'Valore');
title('Mappa di colore (pcolor)');
xlabel('x'); ylabel('y');

% (3) matrice con i numeri scritti dentro ogni cella
subplot(2,2,3);
M = randi(9, 5, 5);
imagesc(M); colormap(gca, jet); caxis([1 9]); hold on;
cb = colorbar; ylabel(cb, 'Valore');
for r = 1:5
    for c = 1:5
        text(c, r, num2str(M(r,c)), 'HorizontalAlignment', 'center', 'Color', 'w', 'FontSize', FS);
    end
end
set(gca, 'XTick', 1:5, 'YTick', 1:5);
title('Matrice con i valori nelle celle');
xlabel('Colonna'); ylabel('Riga');

% (4) istogramma 2D: quanti punti cadono in ogni cella (x,y)
subplot(2,2,4);
xs2 = randn(3000,1);
ys2 = 0.6*xs2 + 0.8*randn(3000,1);
histogram2(xs2, ys2, 20, 'DisplayStyle', 'tile');
colormap(gca, jet); cb = colorbar; ylabel(cb, 'Conteggio');
title('Istogramma 2D');
xlabel('Variabile 1'); ylabel('Variabile 2');


%% FIG 3 - QUATTRO GRAFICI: famiglie di curve (un parametro che cambia)
x1  = linspace(0, 2*pi, 200);
a_v = linspace(0.5, 3, 10);
xw  = linspace(0, 10, 100);
aw  = 1:8;
Zw  = zeros(length(aw), length(xw));
for i = 1:length(aw)
    Zw(i,:) = sin(xw*(0.5 + 0.2*aw(i))) .* exp(-xw/8);
end

figure('Name', 'Fig 3 - Famiglie di curve (4 grafici)', 'Position', pos_2x2);

% (1) curve colorate in base al parametro, con colorbar
subplot(2,2,1); hold on;
cmap = parula(10);
for i = 1:10
    plot(x1, sin(a_v(i)*x1), 'Color', cmap(i,:));
end
colormap(gca, parula(256)); caxis([a_v(1) a_v(end)]);
cb = colorbar; ylabel(cb, 'Parametro a'); grid on;
title('Famiglia di curve, colore = parametro');
xlabel('x'); ylabel('sin(a x)');

% (2) waterfall: le curve disposte in profondita'
subplot(2,2,2);
waterfall(xw, aw, Zw); view(20, 40);
title('Curve in profondita'' (waterfall)');
xlabel('x'); ylabel('Curva (indice)'); zlabel('Ampiezza');

% (3) curve impilate in 2D con un offset verticale
subplot(2,2,3); hold on;
for i = 1:length(aw)
    plot(xw, Zw(i,:) + 2*(i-1), 'k');
end
set(gca, 'YTick', 0:2:2*(length(aw)-1), 'YTickLabel', aw); grid on;
title('Curve impilate con offset');
xlabel('x'); ylabel('Curva (indice)');

% (4) due assi y: due grandezze con unita' diverse sullo stesso asse x
subplot(2,2,4);
tt2 = linspace(0, 10, 200);
yyaxis left;  plot(tt2, sin(2*pi*0.5*tt2), 'Color', col(1,:)); ylabel('Ampiezza [a.u.]');
yyaxis right; plot(tt2, 20*exp(-0.2*tt2),  'Color', col(2,:)); ylabel('Temperatura [gradi]');
grid on;
title('Due grandezze, due assi y');
xlabel('Tempo [s]');


%% FIG 4 - TRE GRAFICI: campi vettoriali e superficie colorata da un'altra variabile
figure('Name', 'Fig 4 - Campi (3 grafici)', 'Position', pos_1x3);

[Xq, Yq] = meshgrid(-2:0.25:2);
U = -Yq;   V = Xq;                                    % campo di rotazione

subplot(1,3,1);
quiver(Xq, Yq, U, V); axis equal tight; grid on;
title('Campo vettoriale (quiver)');
xlabel('x'); ylabel('y');

subplot(1,3,2);
streamslice(Xq, Yq, U, V); axis tight; grid on;
title('Linee di flusso (streamslice)');
xlabel('x'); ylabel('y');

subplot(1,3,3);
Cc = Xc.^2 + Yc.^2;                                   % seconda variabile, usata come colore
surf(Xc, Yc, Zc, Cc); shading interp; colormap(gca, jet); view(-40, 35);
cb = colorbar; ylabel(cb, 'Seconda variabile (colore)');
title('Superficie colorata da un''altra variabile');
xlabel('x'); ylabel('y'); zlabel('z');


%% FIG 5 - TRE GRAFICI: categorie e composizioni
Mb     = [3 5 2; 4 6 3; 6 4 5; 5 7 4];                % 4 gruppi x 3 serie
nomi_g = {'G1', 'G2', 'G3', 'G4'};
leg_b  = {'Serie 1', 'Serie 2', 'Serie 3'};

figure('Name', 'Fig 5 - Categorie (3 grafici)', 'Position', pos_1x3);

subplot(1,3,1);
bar(Mb); grid on; set(gca, 'XTickLabel', nomi_g);
legend(leg_b, 'Location', 'northwest');
title('Barre raggruppate');
xlabel('Gruppo'); ylabel('Valore');

subplot(1,3,2);
bar(Mb, 'stacked'); grid on; set(gca, 'XTickLabel', nomi_g);
legend(leg_b, 'Location', 'northwest');
title('Barre impilate');
xlabel('Gruppo'); ylabel('Valore totale');

subplot(1,3,3);
xa = linspace(0, 10, 50).';
Ya = abs([sin(xa/2), 0.5*cos(xa), 0.3 + 0.2*sin(1.5*xa)]);
area(xa, Ya); grid on;
legend(leg_b, 'Location', 'northwest');
title('Aree impilate nel tempo');
xlabel('Tempo [s]'); ylabel('Contributo');


%% FIG 6 - QUATTRO GRAFICI: molte variabili insieme
figure('Name', 'Fig 6 - Molte variabili (4 grafici)', 'Position', pos_2x2);

% (1) slice: un volume f(x,y,z) tagliato con tre piani
subplot(2,2,1);
[Xv, Yv, Zv] = meshgrid(-2:0.2:2);
Vv = exp(-(Xv.^2 + Yv.^2 + 2*Zv.^2));
slice(Xv, Yv, Zv, Vv, 0, 0, 0);
shading interp; colormap(gca, jet); view(-35, 25);
cb = colorbar; ylabel(cb, 'Valore');
title('Volume tagliato (slice)');
xlabel('x'); ylabel('y'); zlabel('z');

% (2) coordinate parallele: ogni linea e' un'osservazione con 5 variabili
subplot(2,2,2);
D = rand(30, 5);
D(:,2) = D(:,1) + 0.3*rand(30,1);
D(:,4) = 1 - D(:,3) + 0.2*rand(30,1);
Dn = (D - min(D)) ./ (max(D) - min(D));               % ogni variabile portata tra 0 e 1
hg = plot(1:5, Dn.', 'Color', [0.6 0.6 0.6]); hold on;
hr = plot(1:5, Dn(1,:), 'r', 'LineWidth', 2.5);
set(gca, 'XTick', 1:5, 'XTickLabel', {'V1','V2','V3','V4','V5'}); grid on;
legend([hg(1) hr], {'Osservazioni', 'Osservazione 1'}, 'Location', 'northeast');
title('Coordinate parallele');
xlabel('Variabile'); ylabel('Valore normalizzato');

% (3) bolle: posizione (2 variabili) + colore (3a) + dimensione (4a)
subplot(2,2,3);
bx = 10*rand(40,1);
by = 0.5*bx + randn(40,1);
bs = 30 + 200*rand(40,1);
bc = rand(40,1);
scatter(bx, by, bs, bc, 'filled', 'MarkerFaceAlpha', 0.7); grid on;
colormap(gca, jet); cb = colorbar; ylabel(cb, 'Terza variabile (colore)');
title('Bolle: colore e dimensione');
xlabel('Variabile 1'); ylabel('Variabile 2');

% (4) matrice di correlazione tra le 5 variabili, con i numeri
subplot(2,2,4);
Cm = corrcoef(D);
imagesc(Cm); colormap(gca, jet); caxis([-1 1]); hold on;
cb = colorbar; ylabel(cb, 'Correlazione');
for r = 1:5
    for c = 1:5
        text(c, r, sprintf('%.2f', Cm(r,c)), 'HorizontalAlignment', 'center', 'Color', 'w', 'FontSize', FS);
    end
end
set(gca, 'XTick', 1:5, 'YTick', 1:5, 'XTickLabel', {'V1','V2','V3','V4','V5'}, 'YTickLabel', {'V1','V2','V3','V4','V5'});
title('Matrice di correlazione');
xlabel('Variabile'); ylabel('Variabile');
