function [Rxy, Rxy_rms] = reynolds_stress_inputoutput_wavywall( ...
    u, v, x, y, x_wall, y1_wall, y2_wall, Lx, solid_mask, out_dir, tag, fmt)
%REYNOLDS_STRESS_INPUTOUTPUT_WAVYWALL  Reynolds shear stress of one resolvent mode.
%
%   Rxy = real(conj(u).*v) from the unweighted complex mode (u_resp, v_resp
%   or u_forc, v_forc), plotted in the same format as the forcing and
%   response contour plots of postprocess_resolvent_wavywall.m.
%
%   Inputs
%     u, v        complex Ny x Nx fields (already divided by sqrt(w))
%     x, y        grid vectors (Nx and Ny points)
%     x_wall, y1_wall, y2_wall   wall curves
%     Lx          streamwise period
%     solid_mask  logical Ny x Nx, true inside the solid (excluded from
%                 the colour limit and the RMS)
%     out_dir     output folder
%     tag         'resp' or 'forc' (used in the file names)
%     fmt         struct with fields: axis_tick_fontsize, axis_label_fontsize,
%                 colorbar_tick_fontsize, solid_color,
%                 solid_boundary_color, solid_boundary_linewidth
%
%   Outputs
%     Rxy      Ny x Nx Reynolds shear stress (NaN in the solid)
%     Rxy_rms  RMS of Rxy over the fluid region

%% ---------- Compute Rxy ----------
Rxy = real(conj(u).*v);
Rxy(solid_mask) = NaN;

Rxy_rms = sqrt(mean(Rxy(:).^2, 'omitnan'));
fprintf('RMS Reynolds stress (%s) = %.4e\n', tag, Rxy_rms);

%% ---------- Plot (same format as forcing/response plots) ----------
fig = figure( ...
    'Visible','off', ...
    'Units','pixels', ...
    'Position',[100 100 1350 1000]);

contourf(x, y, Rxy, 40);
axis xy;
hold on;

ylim(gca, [min(y) max(y)]);

clim_val = max(abs(Rxy(:)), [], 'omitnan');
ax = gca;

clim(ax, [-clim_val, clim_val]);

cb = colorbar;
cb.Ticks = linspace(-clim_val, clim_val, 7);
cb.TickLabels = strip_zeros(compose('%.3g', cb.Ticks));  % %.3g: stresses are small

colormap(ax, bluewhitered(256));

% Cover the regions below and above the wavy walls
fill_patch_wavywall(x_wall, y1_wall, y2_wall, fmt.solid_color);

% Plot the wall boundaries
plot(x_wall, y1_wall, fmt.solid_boundary_color, ...
    'LineWidth', fmt.solid_boundary_linewidth);
plot(x_wall, y2_wall, fmt.solid_boundary_color, ...
    'LineWidth', fmt.solid_boundary_linewidth);

% Domain limits
xlim(ax, [0 Lx]);
ylim(ax, [min(y) max(y)]);

% Same tick layout as wavy-wall plots
ax.XTick = linspace(0, Lx, 4);
ax.YTick = linspace(min(y), max(y), 5);

ax.XTickLabel = strip_zeros(compose('%.1f', ax.XTick));
ax.YTickLabel = strip_zeros(compose('%.1f', ax.YTick));
ax.XTickLabelRotation = 0;

set(ax, 'FontSize', fmt.axis_tick_fontsize);
set(cb, 'FontSize', fmt.colorbar_tick_fontsize);
xlabel(ax, 'x', 'FontSize', fmt.axis_label_fontsize);
ylabel(ax, 'y', 'FontSize', fmt.axis_label_fontsize);

set(gca, 'Position', [0.22 0.28 0.46 0.50]);

daspect([1 1 1]);
set(fig, 'PaperPositionMode', 'auto');

exportgraphics(fig, ...
    fullfile(out_dir, sprintf('Rxy_%s_2D_mf_ww.png', tag)), ...
    'Resolution', 300);
close(fig);

%% ---------- Save data ----------
writematrix(Rxy, fullfile(out_dir, sprintf('Rxy_%s.csv', tag)));
save(fullfile(out_dir, sprintf('Rxy_%s.mat', tag)), 'Rxy', 'Rxy_rms', 'x', 'y');

end


%% ========================= LOCAL FUNCTIONS ==============================
function fill_patch_wavywall(x_wall, y1_wall, y2_wall, solid_color)
ax = gca;
hold(ax, 'on');

ymin = ax.YLim(1);
ymax = ax.YLim(2);

xcol = x_wall(:);
y1 = y1_wall(:);
y2 = y2_wall(:);

% Region below the bottom wall
xb = [xcol; flipud(xcol)];
yb = [y1; ymin*ones(size(xcol))];
patch(xb, yb, solid_color, 'EdgeColor','none', 'FaceAlpha',1.0, 'Parent',ax);

% Region above the top wall
xt = [xcol; flipud(xcol)];
yt = [ymax*ones(size(xcol)); flipud(y2)];
patch(xt, yt, solid_color, 'EdgeColor','none', 'FaceAlpha',1.0, 'Parent',ax);
end


function out = strip_zeros(lbls)
out = cellstr(lbls);
for k = 1:numel(out)
    s = out{k};
    if contains(s, 'e'), continue; end      % leave exponent labels alone
    s = regexprep(s, '(\.\d*?)0+$', '$1');  % drop trailing zeros
    s = regexprep(s, '\.$', '');            % drop trailing dot
    out{k} = s;
end
end