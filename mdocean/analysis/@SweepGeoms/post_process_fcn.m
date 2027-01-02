function [fig_array,...
                 tab_array_display,...
                 tab_array_latex,...
                 end_result_struct,...
                 tab_firstrows,...
                 tab_colspecs] = post_process_fcn(intermed_result_struct)
% post_process_fcn  Generate all geometry-sweep figures.
%
% Produces three original figures (parallel-coordinates, scatter,
% line-plot), six capture-width-ratio (CWR) figures — scatter and
% line variants for each of three characteristic dimensions:
%   1. a_2      – float radius
%   2. V^{1/3}  – cube root of displaced volume  (val.vol_f + val.vol_s)
%   3. SA^{1/2} – square root of wetted surface area (cylindrical approx.)
% plus a Pareto plot (CW vs surface area), a grid scatter matrix
% (6 sweep variables × 8 output quantities), and a 6×6 factor-analysis
% pcolor of main and interaction η² effects on CW/SA^{1/2}.
%
% :param intermed_result_struct: Output of analysis_fcn.
% :returns: fig_array            13-element array of figure handles
% :returns: tab_array_display    Empty (no tables)
% :returns: tab_array_latex      Empty (no tables)
% :returns: end_result_struct    Struct with completion flag
% :returns: tab_firstrows        Empty
% :returns: tab_colspecs         Empty

    % ------------------------------------------------------------------
    % Unpack intermediate results
    % ------------------------------------------------------------------
    hydro_ratio_result = intermed_result_struct.hydro_ratio_result;
    m0h_stored         = intermed_result_struct.m0h_stored;
    val                = intermed_result_struct.val;
    H                  = intermed_result_struct.H;
    A1_A2              = intermed_result_struct.A1_A2;
    A2_H               = intermed_result_struct.A2_H;
    D1_H               = intermed_result_struct.D1_H;
    D2_D1              = intermed_result_struct.D2_D1;
    A3_A1              = intermed_result_struct.A3_A1;
    A1                 = intermed_result_struct.A1;
    A2                 = intermed_result_struct.A2;
    D1                 = intermed_result_struct.D1;
    D2                 = intermed_result_struct.D2;
    h_vec              = intermed_result_struct.h_vec;
    a2_h               = intermed_result_struct.a2_h;
    T                  = intermed_result_struct.p.T;
    g                  = intermed_result_struct.p.g;

    % ------------------------------------------------------------------
    % Compute CW (capture width) and CWR for three characteristic dims
    % ------------------------------------------------------------------
    nT = length(T);

    % CW_max(T) = g*T^2/(4*pi^2), broadcast over all geometry dimensions
    CW_max_vec  = g * T(:).^2 / (4*pi^2);                         % [nT x 1]
    CW_max_grid = reshape(CW_max_vec, [nT, ones(1, ndims(H))]);    % [nT x 1 x ...]
    CW          = hydro_ratio_result .* CW_max_grid;               % [nT x size(A1)]

    % 1. charac_dim = a_2 (float radius)
    charac_dim_a2  = reshape(A2, [1, size(A2)]);                   % [1 x size(A1)]
    CWR_a2         = CW ./ charac_dim_a2;

    % 2. charac_dim = cube root of displaced volume
    vol_f          = reshape([val.vol_f], size(A1));
    vol_s          = reshape([val.vol_s], size(A1));
    charac_dim_vol = reshape((vol_f + vol_s).^(1/3), [1, size(A1)]);
    CWR_vol        = CW ./ charac_dim_vol;

    % 3. charac_dim = SA^{1/2}: square root of wetted surface area (cylindrical approx.)
    %    Float: outer lateral cylinder + top annular cap
    %    Spar:  outer lateral cylinder + bottom disk cap
    D_f_grid = 2 * A2;
    D_s_grid = 2 * A1;
    SA_float      = pi * D_f_grid .* D2 + pi * (D_f_grid/2).^2;
    SA_spar       = pi * D_s_grid .* D1 + pi * (D_s_grid/2).^2;
    SA_total      = SA_float + SA_spar;
    charac_dim_sa = reshape(sqrt(SA_total), [1, size(A1)]);
    CWR_sa        = CW ./ charac_dim_sa;

    % ------------------------------------------------------------------
    % Shared variables for scatter / line plots
    % ------------------------------------------------------------------
    num_m0h = nT * length(h_vec);
    [m0h_mat, order]  = myreshape(m0h_stored,         num_m0h);
    result_mat        = myreshape(hydro_ratio_result,  num_m0h, order(:,1));
    CWR_a2_mat        = myreshape(CWR_a2,              num_m0h, order(:,1));
    CWR_vol_mat       = myreshape(CWR_vol,             num_m0h, order(:,1));
    CWR_sa_mat        = myreshape(CWR_sa,              num_m0h, order(:,1));

    % Colors / sizes (encode geometry dims as RGB)
    red       = myresize(A1_A2, nT);
    green     = myresize(D1_H,  nT);
    blue      = myresize(D2_D1, nT);
    color     = [red, green, blue];
    size_var  = myresize(A3_A1, nT);

    red2      = A1_A2(1,:,:,:,:,:);
    green2    = D1_H(1,:,:,:,:,:);
    blue2     = D2_D1(1,:,:,:,:,:);
    color2    = [red2(:), green2(:), blue2(:)];

    size_var2     = A3_A1(1,:,:,:,:,:);
    size_mult     = 3;
    size_var_name = '$a_3/a_1$';

    marker_type_var = A2_H(1,:,:,:,:,:);
    marker_var_name = '$a_2/h$';
    marker_types    = {'o','x','v','s','+','.'};

    m0h_minmax = [min(m0h_mat(:)), max(m0h_mat(:))];

    % ------------------------------------------------------------------
    % Figure 1: Parallel-coordinates plot
    % ------------------------------------------------------------------
    m0h_tmp    = m0h_stored(1,:,:,:,:,:,:);
    result_tmp = hydro_ratio_result(1,:,:,:,:,:,:);
    result_disc = discretize(result_tmp, 10, 'categorical');
    [result_disc_sorted, idx_sort] = sort(result_disc(:));
    idx = idx_sort(~isundefined(result_disc_sorted));

    % Use tiledlayout(1,1) so an overlay axes can be placed on the same tile
    % (same strategy as multistart_postpro.m lines 155-183) to apply LaTeX
    % tick labels — parallelplot has no LabelInterpreter property.
    fig1 = figure();
    t1   = tiledlayout(fig1, 1, 1, 'Padding', 'compact');
    nexttile(t1);
    pp = parallelplot([H(idx), A1_A2(idx), A2_H(idx), D1_H(idx), D2_D1(idx), ...
                       A3_A1(idx), m0h_tmp(idx), result_tmp(idx)], ...
                      'GroupData', result_disc_sorted(~isundefined(result_disc_sorted)));
    pp.CoordinateTickLabels = '';   % suppress original labels; overlay supplies them
    pp.Color = parula(10);

    coord_labels = {'$h$','$a_1/a_2$','$a_2/h$','$d_1/h$','$d_2/d_1$', ...
                    '$a_3/a_1$','$m_0 h$','$CW/CW_{\max}$'};
    nC = numel(coord_labels);
    hOvl = axes(t1);
    hOvl.Layout.Tile = 1;
    set(hOvl, 'XLim', [0.5, nC+0.5], 'Color', 'none', 'XColor', 'black', ...
              'YColor', 'none', 'XTick', 1:nC, 'XTickLabel', coord_labels, ...
              'TickLabelInterpreter', 'latex', 'Box', 'off', 'FontSize', 9);

    % ------------------------------------------------------------------
    % Figure 2: Scatter plot  (m0h vs CW/CW_max)
    % ------------------------------------------------------------------
    fig2 = figure();
    scatter(m0h_stored(:), hydro_ratio_result(:), size_var, color)
    set(gca, 'XScale', 'log')
    xlabel('\fontname{mwa_cmr10}m_0 h')
    ylabel('\fontname{mwa_cmr10}CW/CW_{\fontname{Charis SIL}max}')
    ylim([0 1])

    % ------------------------------------------------------------------
    % Figure 3: Line plot  (m0h vs CW/CW_max)
    % ------------------------------------------------------------------
    fig3 = make_line_fig(m0h_mat, result_mat, '$CW/CW_{max}$', [0 1.05], ...
                         color2, size_var2, size_mult, size_var_name, ...
                         marker_type_var, marker_var_name, marker_types, a2_h, m0h_minmax);

    % ------------------------------------------------------------------
    % Figures 4-6: CWR scatter plots
    % ------------------------------------------------------------------
    CWR_a2_ylim = 18;
    CWR_vol_ylim = 65;
    CWR_sa_ylim = 12;
    
    fig4 = make_scatter_fig(m0h_stored, CWR_a2,  size_var, color, '$CW/a_2$', CWR_a2_ylim);
    fig5 = make_scatter_fig(m0h_stored, CWR_vol, size_var, color, '$CW/V^{1/3}$', CWR_vol_ylim);
    fig6 = make_scatter_fig(m0h_stored, CWR_sa,  size_var, color, '$CW/SA^{1/2}$', CWR_sa_ylim);

    % ------------------------------------------------------------------
    % Figures 7-9: CWR line plots
    % ------------------------------------------------------------------
    fig7 = make_line_fig(m0h_mat, CWR_a2_mat,  '$CW/a_2$',         [0 CWR_a2_ylim], ...
                         color2, size_var2, size_mult, size_var_name, ...
                         marker_type_var, marker_var_name, marker_types, a2_h, m0h_minmax);
    fig8 = make_line_fig(m0h_mat, CWR_vol_mat, '$CW/V^{1/3}$',     [0 CWR_vol_ylim], ...
                         color2, size_var2, size_mult, size_var_name, ...
                         marker_type_var, marker_var_name, marker_types, a2_h, m0h_minmax);
    fig9 = make_line_fig(m0h_mat, CWR_sa_mat,  '$CW/SA^{1/2}$',   [0 CWR_sa_ylim], ...
                         color2, size_var2, size_mult, size_var_name, ...
                         marker_type_var, marker_var_name, marker_types, a2_h, m0h_minmax);

    % ------------------------------------------------------------------
    % Figure 10: Pareto plot  (CW/CW_max vs Surface Area)
    % ------------------------------------------------------------------
    % Collapse the T dimension by taking the best CW/CW_max for each geometry.
    hydro_ratio_max_T = squeeze(max(hydro_ratio_result, [], 1));   % [size(A1)]

    % Color/size convention extended to all geometry points (incl. both h
    % levels) so every point in the 486-geometry grid is represented.
    color_pareto    = [A1_A2(:), D1_H(:), D2_D1(:)];
    size_var_pareto = A3_A1(:);
    marker_pareto = cell(size(A2_H(:)));
    for i = 1:length(a2_h)
        idx_a2_h = A2_H(:) == a2_h(i);
        marker_pareto(idx_a2_h) = marker_types(i);
    end

    fig10 = make_pareto_fig(hydro_ratio_max_T(:), SA_total(:), ...
                            color_pareto, size_var_pareto, marker_pareto, a2_h, marker_var_name, size_mult*6, ...
                            size_var_name, 'Radiation Efficiency $CW/CW_{max}$','Surface Area', 1, [.05 2]);

    % ------------------------------------------------------------------
    % Figure 11: Pareto plot  (CW/CW_max vs Nondim Surface Area)
    % ------------------------------------------------------------------
    % Collapse the T dimension by taking the best CW/CW_max for each geometry.
    hydro_ratio_max_T = squeeze(max(hydro_ratio_result, [], 1));   % [size(A1)]

    wavenumber = m0h_stored(:) ./ myresize(H,nT);
    wavelength = 2*pi ./ wavenumber;
    fig11 = make_pareto_fig(hydro_ratio_result, myresize(SA_total,nT)./wavelength.^2, ...
                            color, size_var, myresize(marker_pareto,nT), a2_h, marker_var_name, size_mult*6, ...
                            size_var_name, 'Radiation Efficiency $CW/CW_{max}$','Surface Area/Wavelength$^2$', 1, [.05 2]);
    % ------------------------------------------------------------------
    % Figure 12: Grid scatter matrix
    %   Columns = 6 sweep vars (5 geometry ratios + m0h)
    %   Rows    = 8 output quantities
    % ------------------------------------------------------------------
    a1_a2_flat = myresize(A1_A2, nT);
    a2_h_flat  = myresize(A2_H,  nT);
    d1_h_flat  = myresize(D1_H,  nT);
    d2_d1_flat = myresize(D2_D1, nT);
    a3_a1_flat = myresize(A3_A1, nT);

    x_vars   = {a1_a2_flat, a2_h_flat, d1_h_flat, d2_d1_flat, a3_a1_flat, m0h_stored(:)};
    x_labels = {'$a_1/a_2$', '$a_2/h$', '$d_1/h$', '$d_2/d_1$', '$a_3/a_1$', '$m_0h$'};

    charac_a2_flat  = myresize(A2,                       nT);
    charac_vol_flat = myresize((vol_f + vol_s).^(1/3),   nT);
    charac_sa_flat  = myresize(sqrt(SA_total),           nT);

    y_vars   = {hydro_ratio_result(:), charac_a2_flat, charac_vol_flat, charac_sa_flat, ...
                CW(:), CWR_a2(:), CWR_vol(:), CWR_sa(:)};
    y_labels = {'$CW/CW_{\max}$', '$a_2$ (m)', '$V^{1/3}$ (m)', '$SA^{1/2}$ (m)', ...
                '$CW$ (m)', '$CW/a_2$', '$CW/V^{1/3}$', '$CW/SA^{1/2}$'};

    fig12 = make_grid_scatter_fig(x_vars, x_labels, y_vars, y_labels, color, size_var);

    % ------------------------------------------------------------------
    % Figure 13: Factor analysis — 6×6 imagesc of η² effects on CW/SA^{1/2}
    %   Diagonal  (i==j): main effect of input i
    %   Off-diag  (i≠j): two-factor interaction effect between inputs i and j
    % ------------------------------------------------------------------
    Y_fa = hydro_ratio_max_T ./ sqrt(SA_total);   % [size(A1)], per-geometry CW/SA^{1/2}
    factor_labels = {'$h$', '$a_1/a_2$', '$a_2/h$', '$d_1/h$', '$d_2/d_1$', '$a_3/a_1$'};
    fig13 = make_factor_fig(Y_fa, factor_labels);

    fig_array = [fig1, fig2, fig3, fig4, fig5, fig6, fig7, fig8, fig9, fig10, fig11, fig12, fig13];

    tab_array_display = {};
    tab_array_latex   = {};
    tab_firstrows     = {};
    tab_colspecs      = {};

    end_result_struct.percent_nans = 100 * sum(~isfinite(hydro_ratio_result(:))) / numel(hydro_ratio_result);
    end_result_struct.n_combos = intermed_result_struct.n_geoms * nT;
    end_result_struct.geom_sweep_analysis_time = intermed_result_struct.elapsed_time;
    end_result_struct.percentOpenLoopUnstable = intermed_result_struct.percentOpenLoopUnstable;
    end_result_struct.percentNonFiniteAMatrix = intermed_result_struct.percentNonFiniteAMatrix;
end

% ======================================================================
% Local helper functions
% ======================================================================

function [fig,ax] = make_pareto_fig(x_to_max, y_to_min, color_pareto, size_var_pareto, ...
                            marker_pareto, marker_vals, marker_var_name, ...
                            size_mult, size_var_name, x_name, y_name, x_vert_line, x_lims)
%MAKE_PARETO_FIG  Pareto front
%   Finds the max-x / min-y Pareto front

    finite_mask = isfinite(x_to_max);
    x_clean = x_to_max(finite_mask);
    y_clean = y_to_min(finite_mask);

    [~, idxo] = paretoFront([x_clean, -y_clean]);

    fig = figure;
    ax = gca();
    uq_markers = unique(marker_pareto);
    for i=1:length(uq_markers)
        idx_marker = strcmp(marker_pareto, uq_markers{i});
        h_scatter = scatter(ax, x_to_max(idx_marker), y_to_min(idx_marker), ...
                size_mult * size_var_pareto(idx_marker), ...
                color_pareto(idx_marker,:), uq_markers{i});
        h_scatter.Annotation.LegendInformation.IconDisplayStyle = 'off';
        hold on
    end
    x_pareto = x_clean(idxo);
    y_pareto = y_clean(idxo);
    [x_pareto_sorted, sort_idx] = sort(x_pareto);
    y_pareto_sorted = y_pareto(sort_idx);
    plot(ax, x_pareto_sorted, y_pareto_sorted, 'ks--', ...
         'MarkerFaceColor', 'none', 'MarkerSize', 15, 'LineWidth', 1.5, ...
         'DisplayName', 'Pareto front')
    xlabel(ax, x_name,'Interpreter','latex')
    ylabel(ax, y_name,'Interpreter','latex')
    legend(ax, 'Location', 'best')
    
    [h_marker, ...
     h_marker_leg, ...
     h_size_leg] = make_marker_size_legends(ax, marker_vals, uq_markers, marker_var_name, ...
                                            size_mult/6, unique(size_var_pareto(:)), size_var_name);

    improvePlot

    % undo improvePlot overrides
    set(h_marker, 'MarkerFaceColor', 'none')
    h_marker_leg.Location = 'northwest';
    h_size_leg.Location   = 'northeast';

    colorAxPos    = [.67 .43];
    mini_plot_size = [.2 .22];
    red_pos   = [-1.7,   .75];
    green_pos = [ 1.18,  .75];
    blue_pos  = [  .2, -1.2];
    make_color_legend(colorAxPos, mini_plot_size, red_pos, green_pos, blue_pos)

    % improvePlot fills all markers; restore Pareto-front markers to hollow.
    ph = findobj(fig, 'DisplayName', 'Pareto front');
    if ~isempty(ph)
        set(ph, 'MarkerFaceColor', 'none')
    end
    if ~isempty(x_vert_line)
        h_line = xline(ax, x_vert_line, 'k--', 'LineWidth', 1.5);
        h_line.Annotation.LegendInformation.IconDisplayStyle = 'off';
    end
    set(ax, 'XScale', 'log', 'YScale', 'log')
    xlim(ax,x_lims)
end

function fig = make_grid_scatter_fig(x_vars, x_labels, y_vars, y_labels, color, size_var)
%MAKE_GRID_SCATTER_FIG  Grid matrix of scatter plots.
%   Rows correspond to y-axis output quantities; columns to x-axis sweep
%   variables.  Uses the same colour/size encoding as the other sweep
%   figures.
    n_x = numel(x_vars);
    n_y = numel(y_vars);

    fig = figure;
    t = tiledlayout(n_y, n_x, 'TileSpacing', 'compact', 'Padding', 'compact');

    for iy = 1:n_y
        for ix = 1:n_x
            ax = nexttile(t);
            scatter(ax, x_vars{ix}, y_vars{iy}, size_var, color)
            if iy == n_y
                xlabel(ax, x_labels{ix},'Interpreter','latex')
            else
                set(ax, 'XTickLabel', [])
            end
            if ix == 1
                ylabel(ax, y_labels{iy},'Interpreter','latex')
            else
                set(ax, 'YTickLabel', [])
            end
        end
    end

    fig.Position = [25 58 1400, 820];
    set(fig, 'PaperPositionMode', 'auto');
end

function fig = make_scatter_fig(m0h_stored, CWR, size_var, color, ylabel_str, ymax)
%MAKE_SCATTER_FIG  Semilog scatter plot of m0h vs a CWR quantity.
    fig = figure();
    scatter(m0h_stored(:), CWR(:), size_var, color)
    set(gca, 'XScale', 'log')
    xlabel('$m_0 h$','Interpreter','latex')
    ylabel(ylabel_str,'Interpreter','latex')
    if ~isempty(ymax)
        ylim([0 ymax])
    end
    improvePlot
end

function fig = make_line_fig(m0h_mat, y_mat, ylabel_str, ylim_vals, ...
                              color2, size_var2, size_mult, size_var_name, ...
                              marker_type_var, marker_var_name, marker_types, ...
                              a2_h, m0h_minmax)
%MAKE_LINE_FIG  Semilog line plot of m0h vs y_mat with colour/marker legends.
    fig = figure();
    ax  = gca();

    num_lines = size(y_mat, 2);
    h_data    = gobjects(num_lines, 1);

    for i = 1:num_lines
        idx_marker = marker_type_var(i) == a2_h;
        marker     = marker_types{idx_marker};
        h_data(i)  = semilogx(ax, m0h_mat(:,i), y_mat(:,i), ...
                               ['-' marker], 'MarkerSize', size_mult * size_var2(i));
        set(h_data(i).Annotation.LegendInformation, 'IconDisplayStyle', 'off')
        hold on
    end
    ax.ColorOrder = color2;

    xlabel('$m_0 h$','Interpreter','latex')
    ylabel(ylabel_str,'Interpreter','latex')
    if ~isempty(ylim_vals)
        ylim(ylim_vals)
    end
    % Reference line y=1; excluded from legend.
    h_ref = plot(ax, m0h_minmax, [1 1], 'k--');
    h_ref.Annotation.LegendInformation.IconDisplayStyle = 'off';

    [h_marker, h_marker_leg, h_size_leg] = make_marker_size_legends(ax, a2_h, marker_types, marker_var_name, size_mult, unique(size_var2), size_var_name);

    % -- Color legend: inset RGB cube showing R=a_1/a_2, G=d_1/h, B=d_2/d_1 --
    colorAxPos    = [.67 .43];
    mini_plot_size = [.2 .22];
    red_pos   = [-1.7,   .75];
    green_pos = [ 1.18,  .75];
    blue_pos  = [  .2,  -1.2];
    make_color_legend(colorAxPos, mini_plot_size, red_pos, green_pos, blue_pos)

    improvePlot
    % improvePlot fills all markers; restore line/legend markers to hollow.
    set([h_data; h_marker], 'MarkerFaceColor', 'none')
    % improvePlot may override legend locations; restore the intended positions.
    h_marker_leg.Location = 'northwest';
    h_size_leg.Location   = 'northeast';
    fig.Position(3:4) = [1000 600];
    xlim(ax, m0h_minmax)
end

function [h_marker, h_marker_leg, h_size_leg] = make_marker_size_legends(ax, marker_vals, marker_types, marker_var_name, ...
                                                                        size_mult, size_vals, size_var_name)
    % -- Legend 1: marker type encodes a_2/h (on main axes ax) --
    h_marker = gobjects(length(marker_vals), 1);
    for i = 1:length(marker_vals)
        h_marker(i) = plot(ax, NaN, NaN, ['k' marker_types{i}], ...
                           'DisplayName', num2str(marker_vals(i)));
    end
    h_marker_leg = legend(ax, h_marker, 'AutoUpdate', 'off', 'Location', 'northwest');
    title(h_marker_leg, marker_var_name, 'Interpreter', 'latex')

    % -- Legend 2: marker size encodes a_3/a_1 (on invisible overlay axes ah1) --
    % Create overlay axes with same Units and Position as ax so legend places correctly.
    axUnits = get(ax, 'Units');
    axPos   = get(ax, 'Position');
    ah1 = axes('Units', axUnits, 'Position', axPos, 'Color', 'none', 'Visible', 'off', 'HitTest', 'off');
    h_size = gobjects(length(size_vals), 1);
    for i = 1:length(size_vals)
        % Plot on ah1 so this legend is associated with ah1, not ax.
        h_size(i) = plot(ah1, NaN, NaN, 'ko', ...
                         'MarkerSize', size_mult * size_vals(i), ...
                         'DisplayName', num2str(size_vals(i)));
        hold(ah1, 'on')
    end
    h_size_leg = legend(ah1, 'AutoUpdate', 'off', 'Location', 'northeast');
    title(h_size_leg, size_var_name, 'Interpreter', 'latex')
    % Keep ah1 invisible but ensure legend remains visible on top.
    ah1.Visible = 'off';
    drawnow
    uistack(h_size_leg.BoxFace, 'top')  % best-effort to keep legend above other axes
end

function make_color_legend(colorAxPos, mini_plot_size, red_pos, green_pos, blue_pos)
    % Create an inset axes in normalized units and ensure it's on top.
    colorAx = axes('Units','normalized','Position', [colorAxPos mini_plot_size], 'Color','none', 'Parent', gcf);
    box on
    plotSVG(loadSVG('RGBCube_a.svg'));
    set(colorAx, 'Ydir', 'reverse')
    set(colorAx, 'XTickLabel', [], 'YTickLabel', [], 'XTick', [], 'YTick', [])
    % Label positions are in the SVG coordinate system (cube vertex locations).
    text(red_pos(1),   red_pos(2),   'a_1/a_2', 'Parent', colorAx, 'BackgroundColor', 'white')
    text(green_pos(1), green_pos(2), 'd_1/h',   'Parent', colorAx, 'BackgroundColor', 'white')
    text(blue_pos(1),  blue_pos(2),  'd_2/d_1', 'Parent', colorAx, 'BackgroundColor', 'white')
    axis(colorAx, 'image')
    axis(colorAx, 'off')
    % Bring inset to front
    uistack(colorAx, 'top')
end

function [byfreq, order] = myreshape(A, len, order)
%MYRESHAPE  Reshape A to [len, numel(A)/len] and optionally sort rows.
    reshaped = reshape(A, len, []);
    if nargin < 3
        [byfreq, order] = sort(reshaped);
    else
        byfreq = reshaped(order, :);
    end
end

function collapsed = myresize(A, len)
%MYRESIZE  Repeat A 'len' times along a new trailing dimension, then
%   collapse everything into a column vector.
%   Used to add a period dimension onto geometric meshes.
    n_repeats = [ones(1, ndims(A)), len];
    repeated  = repmat(A, n_repeats);
    shifted   = shiftdim(repeated, ndims(A));
    collapsed = shifted(:);
end

function fig = make_factor_fig(Y, factor_labels)
%MAKE_FACTOR_FIG  6×6 imagesc of η² (eta-squared) from balanced factorial ANOVA.
%   Y is an ND array where each dimension corresponds to one factor in
%   factor_labels (same order).  Diagonal cells show main-effect η²;
%   off-diagonal cells show two-factor interaction η².
%
%   Uses the standard balanced-factorial SS decomposition:
%     SS_i   = (N/n_i) * sum((marginal_mean_i - grand_mean).^2)
%     SS_ij  = (N/(n_i*n_j)) * sum((cell_mean_ij - marg_i - marg_j + grand_mean).^2)
%     eta2   = SS / SS_total
    % Treat Inf as NaN so they are excluded from all statistics.
    Y(~isfinite(Y)) = NaN;

    n_fac      = ndims(Y);
    N          = sum(isfinite(Y(:)));
    grand_mean = mean(Y(:), 'omitnan');
    SS_total   = sum((Y(:) - grand_mean).^2, 'omitnan');

    % Helper: marginal means for each factor (permute factor to dim 1, average rest)
    marg = cell(n_fac, 1);
    main_ss = zeros(n_fac, 1);
    for i = 1:n_fac
        n_i    = size(Y, i);
        perm_i = [i, setdiff(1:n_fac, i)];
        Yp     = permute(Y, perm_i);
        mi     = mean(reshape(Yp, n_i, []), 2, 'omitnan');   % [n_i x 1]
        marg{i}    = mi;
        main_ss(i) = (N / n_i) * sum((mi - grand_mean).^2, 'omitnan');
    end

    eta2 = zeros(n_fac);
    for i = 1:n_fac
        eta2(i,i) = main_ss(i) / SS_total;
    end

    for i = 1:n_fac
        for j = i+1:n_fac
            n_i    = size(Y, i);
            n_j    = size(Y, j);
            % Permute so factors i and j are dimensions 1 and 2, then average rest.
            other  = setdiff(1:n_fac, [i, j]);
            perm_ij = [i, j, other];
            Yp      = permute(Y, perm_ij);
            cell_mn = mean(reshape(Yp, n_i, n_j, []), 3, 'omitnan');   % [n_i x n_j]
            % Interaction: remove main effects
            interact = cell_mn - marg{i} - marg{j}.' + grand_mean;
            n_rep    = N / (n_i * n_j);
            SS_ij    = n_rep * sum(interact(:).^2, 'omitnan');
            eta2(i,j) = SS_ij / SS_total;
            eta2(j,i) = eta2(i,j);
        end
    end

    fig = figure;
    imagesc(eta2)
    colorbar
    colormap(parula)
    clim([0, max(max(eta2(:)), eps)])
    set(gca, 'XTick', 1:n_fac, 'XTickLabel', factor_labels, ...
             'YTick', 1:n_fac, 'YTickLabel', factor_labels, ...
             'TickLabelInterpreter','latex')
    title('\eta^2: main (diagonal) and interaction (off-diagonal) effects on CW/SA^{1/2}', ...
          'Interpreter', 'tex')
    axis square
    % Annotate each cell with its η² value.
    for i = 1:n_fac
        for j = 1:n_fac
            text(j, i, sprintf('%.3f', eta2(i,j)), ...
                 'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', 'white')
        end
    end
    fig.Position(3:4) = [540, 480];
end
