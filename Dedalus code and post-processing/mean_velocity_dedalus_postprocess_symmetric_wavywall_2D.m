%% =========================================================
%   u_mean_zt contour (single)  -- match snapshot formatting
% =========================================================
numTicks = 6;     % keep same
nYticks  = 7;     % same as snapshots

fig_uMean = figure(101);
clf(fig_uMean)
set(fig_uMean, 'Position', [100, 100, 1000, 800]);

um = u_mean_zt;
umax = max(um(:));
umin = min(um(:));

levels = unique([ ...
    linspace(umin, 0, 10), ...      % many levels in negative band
    linspace(0, umax, 40) ...       % many levels in positive band
    ]);

%contourf(X, Y, u_mean_zt, nLevels);
contourf(X, Y, u_mean_zt, levels);
hold on
shading interp
%max_u = max(abs(u_mean_zt{i}(:)));
%clim([-max_u max_u])
clim([min(u_mean_zt(:)) max(u_mean_zt(:))]);
colormap("turbo");   % good modern diverging map
%colormap(rwb1);

%% ===== solid region patch: really important =====
ymin_plot = -Ly;
ymax_plot =  Ly;

fill([x_val(:); flipud(x_val(:))], ...
     [ymin_plot*ones(size(x_val(:))); flipud(y1_vals(:))], ...
     [0.5 0.5 0.5], ...
     'EdgeColor','none');

fill([x_val(:); flipud(x_val(:))], ...
     [y2_vals(:); ymax_plot*ones(size(x_val(:)))], ...
     [0.5 0.5 0.5], ...
     'EdgeColor','none');
%% ========================================================================

% --- colorbar (same format) ---
c = colorbar;
c.FontSize = 44;
minVal = min(c.Limits);
maxVal = max(c.Limits);
ticks = linspace(minVal, maxVal, numTicks);
c.Ticks = ticks;
c.TickLabels = arrayfun(@(x) sprintf('%.2f', x), ticks, 'UniformOutput', false);

fprintf('U_MEAN Min: %.3f\n', minVal);
fprintf('U_MEAN Max: %.3f\n', maxVal);

% --- labels / fonts ---
set(gca, 'FontSize', 44);
xlabel('x', 'FontSize', 44);
ylabel('y', 'FontSize', 44);

% --- overlays (same as pcolor) ---
hold on
plot(x_val, y1_vals, 'k', 'LineWidth', 1.5)
hold on
plot(x_val, y2_vals, 'k', 'LineWidth', 1.5)
hold on
plot(x_solid, y_solid, '.k', 'Color', [0.5 0.5 0.5], 'MarkerSize', 12);
hold on

% --- FORCE contourf to match pcolor domain size ---
set(gca,'YDir','normal');
%axis tight
xlim([min(X(:)) max(X(:))])
%ylim([min(Y(:)) max(Y(:))])
ylim([-Ly Ly])
pbaspect([Lx 2*Ly 1])

% --- ticks / tick labels (keep features as-is) ---
ax = gca;
ax.XAxis.Exponent = 0;
ax.YAxis.Exponent = 0;

% X-axis
xmin = ax.XLim(1);
xmax = ax.XLim(2);
origX = ax.XTick;

if tick_enforcing == "automatic"
    newX = unique([xmin; origX(:); xmax]);
else
    ax.XLim = [0 Lx];
    ax.XTickMode = 'manual';
    newX = 0:0.8:Lx;
end

ax.XTick = newX;
ax.XTickLabel = arrayfun(@(x) sprintf('%.1f', x), newX, 'UniformOutput', false);

% --- FIXED evenly spaced Y ticks ---
nYticks = 7;   % choose how many you want (e.g. 7 or 9)
ylims = ax.YLim; % already set by axis tight
newY  = linspace(ylims(1), ylims(2), nYticks);

ax.YTick = newY;
ax.YTickLabel = arrayfun(@(y) sprintf('%.1f', y), newY, 'UniformOutput', false);
%set(gca, 'Position', [0.10 0.15 0.68 0.75]);
set(gca, 'Position', [0.12 0.20 0.68 0.70]);  % [left bottom width height]
c.Position(1) = 0.82;

saveas(fig_uMean, fullfile(contourf_folder, 'u_mean_zt_contour.png'));
close(fig_uMean);

%% =========================
%   v_mean_zt contour (single)  -- match snapshot formatting
% =========================
numTicks = 6;     % keep same
nYticks  = 7;     % same as snapshots

fig_vMean = figure(102);
clf(fig_vMean)
set(fig_vMean, 'Position', [100, 100, 1000, 800]);

contourf(X, Y, v_mean_zt, nLevelsv);
shading interp
clim([min(v_mean_zt(:)) max(v_mean_zt(:))])
colormap("turbo")   % good modern diverging map
%colormap(rwb1);

%% =========================
%   v_mean_zt contour (single)  -- match snapshot formatting
% =========================
numTicks = 6;     % keep same
nYticks  = 7;     % same as snapshots

fig_vMean = figure(102);
clf(fig_vMean)
set(fig_vMean, 'Position', [100, 100, 1000, 800]);

contourf(X, Y, v_mean_zt, nLevelsv);
shading interp
clim([min(v_mean_zt(:)) max(v_mean_zt(:))])
colormap("turbo")   % good modern diverging map
%colormap(rwb1);
hold on
%% ===== solid region patch: really important =====
ymin_plot = -Ly;
ymax_plot =  Ly;

fill([x_val(:); flipud(x_val(:))], ...
     [ymin_plot*ones(size(x_val(:))); flipud(y1_vals(:))], ...
     [0.5 0.5 0.5], ...
     'EdgeColor','none');

fill([x_val(:); flipud(x_val(:))], ...
     [y2_vals(:); ymax_plot*ones(size(x_val(:)))], ...
     [0.5 0.5 0.5], ...
     'EdgeColor','none');
%% ========================================================================

% --- colorbar (keep as-is) ---
    c = colorbar;
    c.FontSize = 44;
    minVal = min(c.Limits);
    maxVal = max(c.Limits);
    ticks = linspace(minVal, maxVal, numTicks);
    c.Ticks = ticks;
    c.TickLabels = arrayfun(@(x) sprintf('%.2f', x), ticks, 'UniformOutput', false);

    fprintf('V_MEAN Min: %.3f\n', minVal);
    fprintf('V_MEAN Max: %.3f\n', maxVal);

    % --- labels / fonts (keep as-is) ---
    set(gca, 'FontSize', 40);
    xlabel('x', 'FontSize', 40);
    ylabel('y', 'FontSize', 40);

    hold on
    plot(x_val, y1_vals, 'k', 'LineWidth', 1.5)
    hold on
    plot(x_val, y2_vals, 'k', 'LineWidth', 1.5)
    hold on
    plot(x_solid, y_solid, '.k', 'Color', [0.5 0.5 0.5], 'MarkerSize', 12);
    hold off


% --- colorbar (keep as-is) ---
    c = colorbar;
    c.FontSize = 40;
    minVal = min(c.Limits);
    maxVal = max(c.Limits);
    ticks = linspace(minVal, maxVal, numTicks);
    c.Ticks = ticks;
    c.TickLabels = arrayfun(@(x) sprintf('%.2f', x), ticks, 'UniformOutput', false);

    fprintf('V_MEAN Min: %.3f\n', minVal);
    fprintf('V_MEAN Max: %.3f\n', maxVal);

    % --- labels / fonts (keep as-is) ---
    set(gca, 'FontSize', 44);
    xlabel('x', 'FontSize', 44);
    ylabel('y', 'FontSize', 44);

    hold on
    plot(x_val, y1_vals, 'k', 'LineWidth', 1.5)
    hold on
    plot(x_val, y2_vals, 'k', 'LineWidth', 1.5)
    hold on
    plot(x_solid, y_solid, '.k', 'Color', [0.5 0.5 0.5], 'MarkerSize', 12);
    hold off

    % --- FORCE contourf to match pcolor domain size ---
    set(gca,'YDir','normal')
    %axis tight
    xlim([min(X(:)) max(X(:))])
    %ylim([min(Y(:)) max(Y(:))])
    ylim([-Ly Ly])
    pbaspect([Lx 2*Ly 1])


    % --- ticks / tick labels (keep features as-is) ---
    ax = gca;
    ax.XAxis.Exponent = 0;
    ax.YAxis.Exponent = 0;

    % X-axis
    xmin = ax.XLim(1);
    xmax = ax.XLim(2);
    origX = ax.XTick;

    if tick_enforcing == "automatic"
        newX = unique([xmin; origX(:); xmax]);
    else
        ax.XLim = [0 Lx];
        ax.XTickMode = 'manual';
        newX = 0:0.8:Lx;
    end
    ax.XTick = newX;
    ax.XTickLabel = arrayfun(@(x) sprintf('%.1f', x), newX, 'UniformOutput', false);

    % --- FIXED evenly spaced Y ticks ---
    nYticks = 7;   % choose how many you want (e.g. 7 or 9)
    ylims = ax.YLim; % already set by axis tight
    newY  = linspace(ylims(1), ylims(2), nYticks);
    
    ax.YTick = newY;
    ax.YTickLabel = arrayfun(@(y) sprintf('%.1f', y), newY, 'UniformOutput', false);
    set(gca, 'Position', [0.12 0.20 0.68 0.70]);  % [left bottom width height]
    c.Position(1) = 0.82;

    saveas(fig_vMean, fullfile(contourf_folder, 'v_mean_zt_contour.png'));
    close(fig_vMean);