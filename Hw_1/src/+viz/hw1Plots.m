function hw1Plots(results, options)
% hw1Plots Generate publication-quality figures for HW1 Section 1 (1.1, 1.2a, 1.2b).
    arguments
        results         (1,1) struct
        options.SaveDir (1,1) string = ""
        options.Prefix  (1,1) string = "HW1"
        options.Format  (1,1) string {mustBeMember(options.Format, ["pdf", "svg"])} = "pdf"
    end

    % =====================================================================
    % FIGURE 1: 1.1 Correlated Noise MSE [dB] vs Warm-up Length N0
    % =====================================================================
    ar1    = results.CorrelatedNoise;
    nRho   = numel(ar1.rhoValues);
    nN     = numel(ar1.NValues);
    colors = parula(nN);

    fig1 = figure( ...
        Name='1.1 - AR(1) MSE vs Warm-up Length N0', ...
        Color='w', Units='centimeters', Position=[2, 2, 18, 12]);

    tl1 = tiledlayout(fig1, 2, 2, TileSpacing='compact', Padding='compact');
    axes1 = gobjects(1, nRho);

    for ir = 1 : nRho
        ax = nexttile(tl1);
        axes1(ir) = ax;
        hold(ax, 'on');

        for iN = 1 : nN
            mseCurve_dB = squeeze(ar1.MSE_dB(ir, iN, :));
            plot(ax, ar1.N0Values, mseCurve_dB, '-o', ...
                Color=colors(iN, :), MarkerSize=3.5, LineWidth=1.1, ...
                DisplayName=sprintf('N = %d', ar1.NValues(iN)));
        end

        yline(ax, 10 * log10(ar1.epsilon), 'k--', LineWidth=0.9, ...
            DisplayName=sprintf('\\epsilon = %.0e', ar1.epsilon));

        hold(ax, 'off');
        title(ax, sprintf('\\rho = %.2f  (N_0^* = %d)', ar1.rhoValues(ir), ar1.N0Ideal(ir)));
        ylim(ax, [-50, 0]);
        xlim(ax, [ar1.N0Values(1), ar1.N0Values(end)]);
        grid(ax, 'on'); box(ax, 'on'); ax.GridAlpha = 0.25;
    end

    linkaxes(axes1, 'xy');
    xlabel(tl1, 'Warm-up length N_0 [samples]');
    ylabel(tl1, 'MSE [dB]');
    title(tl1, sprintf('AR(1) Covariance MSE vs Warm-up Length (L = %d)', ar1.L));

    lgd1 = legend(axes1(1), Orientation='vertical');
    lgd1.Layout.Tile = 'east';
    fontsize(fig1, 10, 'points');

    % =====================================================================
    % FIGURE 2: 1.2a PSD Estimation (Linear vs dB)
    % =====================================================================
    psd     = results.truncationEffects.PsdStudy;
    nB      = numel(psd.BValues);
    nK      = numel(psd.KValues);
    colorsK = lines(nK);

    fig2 = figure( ...
        Name='1.2a - PSD Estimation (Linear vs dB)', ...
        Color='w', Units='centimeters', Position=[4, 2, 18, 15]);

    tl2    = tiledlayout(fig2, nB, 2, TileSpacing='compact', Padding='compact');
    axLinAll = gobjects(1, nB);
    axDbAll  = gobjects(1, nB);

    for i = 1 : nB
        axLin = nexttile(tl2); axLinAll(i) = axLin; hold(axLin, 'on');
        axDb  = nexttile(tl2); axDbAll(i)  = axDb;  hold(axDb,  'on');

        psdIdeal = psd.PSD_ideal(i, :);
        plot(axLin, psd.omega, psdIdeal, 'k--', LineWidth=1.4, DisplayName='Ideal PSD');
        plot(axDb,  psd.omega, 10 * log10(psdIdeal + eps), 'k--', LineWidth=1.4, DisplayName='Ideal PSD');

        for j = 1 : nK
            psdEst = squeeze(psd.PSD_est(i, j, :)).';
            plot(axLin, psd.omega, psdEst, Color=colorsK(j, :), LineWidth=1.1, ...
                DisplayName=sprintf('K = %d', psd.KValues(j)));
            plot(axDb,  psd.omega, 10 * log10(psdEst + eps), Color=colorsK(j, :), LineWidth=1.1, ...
                DisplayName=sprintf('K = %d', psd.KValues(j)));
        end

        hold(axLin, 'off');
        hold(axDb,  'off');

        ylim(axLin, [0, psd.sigma2u(i) * 1.2 + 0.2]);
        ylim(axDb,  [-60, 15]);
        ylabel(axLin, 'PSD [linear]');
        ylabel(axDb,  'PSD [dB]');
        title(axLin, sprintf('Linear (B = %.3g\\pi)', psd.BOverPi(i)));
        title(axDb,  sprintf('dB (B = %.3g\\pi)', psd.BOverPi(i)));

        grid(axLin, 'on'); box(axLin, 'on'); axLin.GridAlpha = 0.25;
        grid(axDb,  'on'); box(axDb,  'on'); axDb.GridAlpha  = 0.25;

        if i < nB
            axLin.XTickLabel = [];
            axDb.XTickLabel  = [];
        end
    end

    linkaxes([axLinAll, axDbAll], 'x');
    linkaxes(axDbAll, 'y');
    xlim(axLinAll(1), [-pi, pi]);
    xlabel(tl2, '\omega [rad/sample]');
    title(tl2, sprintf('Truncated Ideal Low-Pass Filter PSD (N = %d, L = %d)', psd.N, psd.L));

    lgd2 = legend(axDbAll(1), Orientation='horizontal');
    lgd2.Layout.Tile = 'south';
    fontsize(fig2, 10, 'points');

    % =====================================================================
    % FIGURE 3: 1.2b Spectral Leakage (OBR [dB] vs K)
    % =====================================================================
    lk      = results.truncationEffects.SpectralLeakage;
    colorsB = lines(numel(lk.BValues));

    fig3 = figure( ...
        Name='1.2b - Spectral Leakage vs K', ...
        Color='w', Units='centimeters', Position=[6, 4, 16, 9]);

    tl3 = tiledlayout(fig3, 1, 1, Padding='compact');
    ax3 = nexttile(tl3);
    hold(ax3, 'on');

    for i = 1 : numel(lk.BValues)
        plot(ax3, lk.K_grid, lk.OBR_dB(i, :), Color=colorsB(i, :), LineWidth=1.4, ...
            DisplayName=sprintf('B = %.3g\\pi (K_{min} \\approx %d)', lk.BOverPi(i), lk.K_min(i)));
    end

    yline(ax3, lk.threshold_dB, 'k--', LineWidth=1.2, ...
        DisplayName=sprintf('Threshold (%d dB)', lk.threshold_dB));

    hold(ax3, 'off');
    ax3.XScale = 'log'; % Explicitly enforce log scale when hold('on') is used
    xlim(ax3, [lk.K_grid(1), lk.K_grid(end)]);
    xlabel(ax3, 'Filter semi-length K [samples]');
    ylabel(ax3, 'Out-of-Band / In-Band Power [dB]');
    title(ax3, 'Spectral Leakage vs Truncation Length K');
    legend(ax3, Location='southwest');
    grid(ax3, 'on'); box(ax3, 'on'); ax3.GridAlpha = 0.25;
    fontsize(fig3, 10, 'points');

    % =====================================================================
    % Optional vector graphics export
    % =====================================================================
    if strlength(options.SaveDir) > 0
        if ~isfolder(options.SaveDir)
            mkdir(options.SaveDir);
        end
        exportgraphics(fig1, fullfile(options.SaveDir, options.Prefix + "_1_1_ar1_mse." + options.Format), ContentType="vector");
        exportgraphics(fig2, fullfile(options.SaveDir, options.Prefix + "_1_2a_psd."    + options.Format), ContentType="vector");
        exportgraphics(fig3, fullfile(options.SaveDir, options.Prefix + "_1_2b_obr."    + options.Format), ContentType="vector");
    end
end