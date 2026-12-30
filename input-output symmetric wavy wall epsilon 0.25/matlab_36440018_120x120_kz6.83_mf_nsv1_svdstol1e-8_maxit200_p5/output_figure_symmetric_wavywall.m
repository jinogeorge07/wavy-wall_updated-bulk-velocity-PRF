%% postprocess_resolvent_wavywall.m
clearvars; close all; clc;

% %% ========================= USER INPUTS ==================================
%%E:\input-output matrix free results\1D resolvent preconditioner\Re 500\symmetric wavywall\epsilon 0.25\updated adjoint\matlab_35886346_12_100x100_compare
folderpath = './'
cd(folderpath)
addpath('C:/Users/jinog/Documents/MATLAB/cbrewer2-master/cbrewer2');

Nx = 120;
Ny = 120;
N = Nx*Ny;
epsilon = 0.25;

Re = 500;
Lx = 2.4
% Output folder
%out_dir = 'output_figure_Re500_matrixfree_1Dresolvent_60x60_transp';
out_dir = sprintf('output_figure_Re500_matrixfree_1Dresolvent_%dx%d_rev01', Nx, Ny);
if ~exist(out_dir,'dir')
    mkdir(out_dir);
end

%% Compute Reynolds stress
show_Reynolds_Stress = false;
% Plot controls
plot_log_scale = true;
colormap_choice = bluewhitered(256);

% Font size for the 2D plots
big_fontsize = 52;
axis_tick_fontsize = 60;
axis_label_fontsize = 64;
colorbar_tick_fontsize = 60;

% Solid-region display
solid_color = [0.30 0.30 0.30];
solid_boundary_color = 'k';
solid_boundary_linewidth = 2.0;

fname = sprintf( ...
    'mask_smooth_wavywall_Re%d_%dx%d_epsilon_%.2f.mat', ...
    Re,Ny,Nx,epsilon);

load(fullfile(fname));

solid_mask = (mask_smooth == Re);

% --- singular values ---
singvals = diag(S_mf);
nsv = numel(singvals);

% Plot singular values
fig = figure('Visible','off');
if plot_log_scale
    semilogy(1:nsv, singvals, 'o-', 'LineWidth', 1.5);
else
    plot(1:nsv, singvals, 'o-', 'LineWidth', 1.5);
end
xlabel('singular value index'); ylabel('\sigma'); grid on;
title('Singular values (matrix-free)');
saveas(fig, fullfile(out_dir,'singular_values.png'));
saveas(fig, fullfile(out_dir,'singular_values.fig'));
close(fig);


load('real_u_forc.mat');
load('real_v_forc.mat');
load('real_w_forc.mat');

load('real_u_resp.mat');
load('real_v_resp.mat');
load('real_w_resp.mat');

load('y.mat');
load('x.mat');
% %% ========================= OUTPUT FOLDER ================================
% %out_dir = fullfile(out_dir);
% 
%% ========================= COORDINATES ==================================
% y = params.cheb_y;
% x = params.x;
%x = x(:).';
%y = y(:);

Lx = 2.4;
y0 = 1;
A1 = epsilon;
A2 = epsilon;

%% ------------------------------------------------------------------------
% Wavy-wall curves on the same x-grid as the contour plots
x_wall  = x(:).';
y1_wall = -y0 - A1*sin(2*pi/Lx*x_wall);
y2_wall =  y0 + A2*sin(2*pi/Lx*x_wall);
%% ------------------------------------------------------------------------
%y_axis_limit = 1.20;
y_axis_limit = max(abs(y));

%% ========================= RESPONSE PLOTS ===============================
comp_names = {'u','v','w'};
resp_cells = {real_u_resp,real_v_resp,real_w_resp};

for k = 1:3

    field_plot = resp_cells{k};

%     fig = figure( ...
%         'Visible','off', ...
%         'Units','pixels', ...
%         'Position',[100 100 1900 1300]); % 100 100 1350 1000

fig = figure( ...
        'Visible','off', ...
        'Units','pixels', ...
        'Position',[100 100 1350 1000]); % 

    contourf(x,y,field_plot,40);
    axis xy;
    hold on;

    ylim(gca,[-y_axis_limit,y_axis_limit]);

    clim_val = max(abs(field_plot(:)));
    %clim_val = 0.115;
    ax = gca;

    clim(ax,[-clim_val,clim_val]);

    cb = colorbar;
    cb.Ticks = linspace(-clim_val,clim_val,7);
    cb.TickLabels = strip_zeros(compose('%.3f',cb.Ticks));

    colormap(ax,bluewhitered(256));

    % Cover the regions below and above the wavy walls
    fill_patch_wavywall(x_wall,y1_wall,y2_wall,solid_color);

    % Plot the wall boundaries
    plot(x_wall,y1_wall,solid_boundary_color, ...
        'LineWidth',solid_boundary_linewidth);

    plot(x_wall,y2_wall,solid_boundary_color, ...
        'LineWidth',solid_boundary_linewidth);

    % Domain limits
    xlim(ax,[0 Lx]);
    ylim(ax,[min(y) max(y)]);

    % Same tick layout as wavy-wall plots
    ax.XTick = linspace(0,Lx,4);      % 4 x-ticks including 0 and Lx
    ax.YTick = linspace(min(y),max(y),5);    % 5 y-ticks including top/bottom

    ax.XTickLabel = strip_zeros(compose('%.1f',ax.XTick));
    ax.YTickLabel = strip_zeros(compose('%.1f',ax.YTick));
    ax.XTickLabelRotation = 0;

    set(ax,'FontSize',axis_tick_fontsize);
    set(cb,'FontSize',colorbar_tick_fontsize);
    xlabel(ax,'x','FontSize',axis_label_fontsize);
    ylabel(ax,'y','FontSize',axis_label_fontsize);

    %set(gca,'Position',[0.22 0.20 0.46 0.58]);
    set(gca,'Position',[0.22 0.28 0.46 0.50]);

    daspect([1 1 1]);
    set(fig,'PaperPositionMode','auto');

    exportgraphics(fig, ...
    fullfile(out_dir,sprintf('resp_%s_2D_mf_ww.png',comp_names{k})), ...
    'Resolution',300);

%     print(fig, ...
%         fullfile(out_dir,sprintf('resp_%s_2D_mf',comp_names{k})), ...
%         '-dpng','-r300');

%     saveas(fig, ...
%         fullfile(out_dir,sprintf('resp_%s_2D_mf_ww.fig',comp_names{k})));
    close(fig);
end

%% ========================= FORCING PLOTS ================================
forc_cells = {real_u_forc,real_v_forc,real_w_forc};

for k = 1:3

    field_plot = forc_cells{k};

%     fig = figure( ...
%         'Visible','off', ...
%         'Units','pixels', ...
%         'Position',[100 100 1900 1300]);

fig = figure( ...
        'Visible','off', ...
        'Units','pixels', ...
        'Position',[100 100 1350 1000]);

    contourf(x,y,field_plot,40);
    axis xy;
    hold on;

    % Set ylim BEFORE fill_patch_wavywall runs -- same reason as the
    % response loop above.
    ylim(gca,[-y_axis_limit,y_axis_limit]);

    clim_val = max(abs(field_plot(:)));
    %clim_val = 0.159;
    ax = gca;

    % --- Same ordering/style as the response loop above. ---
    clim(ax,[-clim_val,clim_val]);

    cb = colorbar;
    cb.Ticks = linspace(-clim_val,clim_val,7);
    cb.TickLabels = strip_zeros(compose('%.3f',cb.Ticks));

    colormap(ax,bluewhitered(256));

    % Cover the regions below and above the wavy walls
    fill_patch_wavywall(x_wall,y1_wall,y2_wall,solid_color);

    % Plot the wall boundaries
    plot(x_wall,y1_wall,solid_boundary_color, ...
        'LineWidth',solid_boundary_linewidth);

    plot(x_wall,y2_wall,solid_boundary_color, ...
        'LineWidth',solid_boundary_linewidth);

    % Domain limits
    xlim(ax,[0 Lx]);
    ylim(ax,[min(y) max(y)]);

    % Same tick layout as wavy-wall plots
    ax.XTick = linspace(0,Lx,4);      % 4 x-ticks including 0 and Lx
    ax.YTick = linspace(min(y),max(y),5);    % 5 y-ticks including top/bottom

    ax.XTickLabel = strip_zeros(compose('%.1f',ax.XTick));
    ax.YTickLabel = strip_zeros(compose('%.1f',ax.YTick));
    ax.XTickLabelRotation = 0;

    set(ax,'FontSize',axis_tick_fontsize);
    set(cb,'FontSize',colorbar_tick_fontsize);

    xlabel(ax,'x','FontSize',axis_label_fontsize);
    ylabel(ax,'y','FontSize',axis_label_fontsize);

    %set(gca,'Position',[0.22 0.20 0.46 0.58]);
     set(gca,'Position',[0.22 0.28 0.46 0.50]);

    %xlabel('x');
    %ylabel('y');

    daspect([1 1 1]);
    set(fig,'PaperPositionMode','auto');

%     print(fig, ...
%         fullfile(out_dir,sprintf('forc_%s_2D_mf',comp_names{k})), ...
%         '-dpng','-r300');
    
      exportgraphics(fig, ...
          fullfile(out_dir,sprintf('forc_%s_2D_mf_ww.png',comp_names{k})), ...
            'Resolution',300);

%     saveas(fig, ...
%         fullfile(out_dir,sprintf('forc_%s_2D_mf_ww.fig',comp_names{k})));

    close(fig);
end

if show_Reynolds_Stress
    fmt.axis_tick_fontsize       = axis_tick_fontsize;
    fmt.axis_label_fontsize      = axis_label_fontsize;
    fmt.colorbar_tick_fontsize   = colorbar_tick_fontsize;
    fmt.solid_color              = solid_color;
    fmt.solid_boundary_color     = solid_boundary_color;
    fmt.solid_boundary_linewidth = solid_boundary_linewidth;

    [Rxy_resp, Rxy_rms_resp] = reynolds_stress_inputoutput_wavywall( ...
        u_resp, v_resp, x, y, x_wall, y1_wall, y2_wall, Lx, ...
        solid_mask, out_dir, 'resp', fmt);
    
        % Save the RMS Reynolds stress for this (kz, omega) run
    T_rms = table(params.kz, params.omega, Rxy_rms_resp, ...
        'VariableNames', {'kz','omega','Rxy_rms'});
    writetable(T_rms, fullfile(out_dir, ...
        sprintf('Rxy_rms_kz%.3f_omega%.3f.csv', params.kz, params.omega)));

    % Optional: same for the forcing mode
    % [Rxy_forc, Rxy_rms_forc] = reynolds_stress_inputoutput_wavywall( ...
    %     u_forc, v_forc, x, y, x_wall, y1_wall, y2_wall, Lx, ...
    %     solid_mask, out_dir, 'forc', fmt);
end


%% ========================= CSV OUTPUT ===================================
writematrix(real_u_resp,fullfile(out_dir,'real_u_resp.csv'));
writematrix(real_u_forc,fullfile(out_dir,'real_u_forc.csv'));
writematrix(real_v_resp,fullfile(out_dir,'real_v_resp.csv'));
writematrix(real_v_forc,fullfile(out_dir,'real_v_forc.csv'));
writematrix(real_w_resp,fullfile(out_dir,'real_w_resp.csv'));
writematrix(real_w_forc,fullfile(out_dir,'real_w_forc.csv'));
fprintf('Postprocessing complete. Outputs saved in "%s"\n',out_dir);

%% ========================= LOCAL FUNCTION ===============================
function fill_patch_wavywall(x_wall,y1_wall,y2_wall,solid_color)

ax = gca;
hold(ax,'on');

ymin = ax.YLim(1);
ymax = ax.YLim(2);

xcol = x_wall(:);
y1 = y1_wall(:);
y2 = y2_wall(:);

% Region below the bottom wall
xb = [xcol; flipud(xcol)];
yb = [y1; ymin*ones(size(xcol))];

patch(xb,yb,solid_color, ...
    'EdgeColor','none', ...
    'FaceAlpha',1.0, ...
    'Parent',ax);

% Region above the top wall
xt = [xcol; flipud(xcol)];
yt = [ymax*ones(size(xcol)); flipud(y2)];

patch(xt,yt,solid_color, ...
    'EdgeColor','none', ...
    'FaceAlpha',1.0, ...
    'Parent',ax);

end

%% ========================= LOCAL FUNCTION ===============================
% Copied from the input-output postprocessing script so tick labels
% look identical across all three postprocessing scripts: strips
% trailing zeros so "0.100" becomes "0.1" while multi-digit values
% keep their needed precision.
function out = strip_zeros(lbls)
out = cellstr(lbls);
for k = 1:numel(out)
    s = out{k};
    s = regexprep(s,'(\.\d*?)0+$','$1');  % drop trailing zeros
    s = regexprep(s,'\.$','');            % drop trailing dot
    out{k} = s;
end
end