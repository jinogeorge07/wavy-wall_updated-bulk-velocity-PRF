%% postprocess_resolvent_wavywall.m
clearvars; close all; clc;

% %% ========================= USER INPUTS ==================================
%%E:\input-output matrix free results\1D resolvent preconditioner\Re 500\symmetric wavywall\epsilon 0.25\updated adjoint\matlab_35886346_12_100x100_compare
%folderpath = './'
%folderpath = 'E:/dedalus/Wavy Wall/flexible signed distance function/optimum_vpm_symmetric_wavywall/input-output/epsilon_0.12/Re1500/matlab_31402108_Re1500_400x400_kz0.066_omega0.09'
%folderpath = 'E:/dedalus/Wavy Wall/flexible signed distance function/optimum_vpm_symmetric_wavywall/input-output/epsilon_0.12/Re1500/matlab_31204315_Re1500_400x400_kz0.066_omega1.0'
%folderpath = 'E:/dedalus/Wavy Wall/flexible signed distance function/optimum_vpm_symmetric_wavywall/input-output/epsilon_0.12/Re1500/matlab_31157109_Re1500_400x400_kz1.0'
%E:\input-output matrix free results\1D resolvent preconditioner\Re 500\symmetric wavywall\epsilon 0.25\omega 0.63\matlab_35195802_kz2.94
% E:\input-output matrix free results\1D resolvent preconditioner\Re 500\symmetric wavywall\epsilon 0.25\omega 0.27\matlab_35087012_Re500
%folderpath = 'E:/dedalus/Wavy Wall/flexible signed distance function/optimum_vpm_symmetric_wavywall/epsilon 0.25/Bulk velocity updated/dedalus_34906392_Re500/snapshots_channel/mean_v_Re500.00_c1.00'

folderpath = 'E:/input-output matrix free results/1D resolvent preconditioner/Re 500/matlab_35869598_Re500_140x140_exactadj'
%folderpath = 'E:/input-output matrix free results/1D resolvent preconditioner/Re 500/symmetric wavywall/epsilon 0.25/omega 0.27/matlab_35089636'
%folderpath = 'E:/input-output matrix free results/1D resolvent preconditioner/Re 500/symmetric wavywall/epsilon 0.25/omega 0.45/matlab_35131008'
%folderpath = 'E:/input-output matrix free results/1D resolvent preconditioner/Re 500/symmetric wavywall/epsilon 0.25/omega 1.0/gmres comparison\matlab_35659319_13'

% folderpath = 'E:/input-output matrix free results/1D resolvent preconditioner/Re 1500/matlab_33238314_Re1500_kz0.1_omega0.066'
% folderpath = 'E:/input-output matrix free results/1D resolvent preconditioner/Re 500/tolerance comparison/matlab_34654892_tol1e-5_svdssubspace30'
%folderpath = 'E:/input-output matrix free results/1D resolvent preconditioner/Re 500/matlab_33142564_Re500_140x140'
cd(folderpath)
addpath('C:/Users/jinog/Documents/MATLAB/cbrewer2-master/cbrewer2');

% Results file produced by the resolvent run
%results_file = 'resolvent_results_matrixfree_NxNy140.mat';
results_file = 'resolvent_results_matrixfree_NxNy140.mat';

%results_file = 'resolvent_results_matrixfree_NxNy400_Re1500.mat';
S = load(results_file);

%% Required variables check
required = {'U_mf','S_mf','V_mf','params','sigma_mf'};
for k = 1:numel(required)
    if ~isfield(S, required{k})
        error('Missing variable "%s" in %s', required{k}, results_file);
    end
end

U_mf = S.U_mf;
S_mf = S.S_mf;
V_mf = S.V_mf;
params = S.params;
sigma_mf = S.sigma_mf;

Nx = 100;
Ny = 100;
N = Nx*Ny;
epsilon = 0.12;

token = regexp(folderpath, 'Re\s*(\d+)', 'tokens', 'once');
Re = str2double(token{1});
%Re = 1500;
Lx = 2.4
% Output folder
%out_dir = 'output_figure_Re500_matrixfree_1Dresolvent_60x60_transp';
out_dir = sprintf('output_figure_Re500_matrixfree_1Dresolvent_%dx%d_transp', Nx, Ny);
if ~exist(out_dir,'dir')
    mkdir(out_dir);
end

%% Compute Reynolds stress
show_Reynolds_Stress = true;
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

% --- reshape left singular vector (response) and right singular vector (forcing) ---
% ordering in code: [u; v; w] each of length N (Ny*Nx)
Uvec = U_mf(:,1).*params.w_all.^(-1/2);
Vvec = V_mf(:,1).*params.w_all.^(-1/2);


u_resp = reshape(Uvec(1:N), Ny, Nx);
v_resp = reshape(Uvec(N+1:2*N), Ny, Nx);
w_resp = reshape(Uvec(2*N+1:3*N), Ny, Nx);

u_forc = reshape(Vvec(1:N), Ny, Nx);
v_forc = reshape(Vvec(N+1:2*N), Ny, Nx);
w_forc = reshape(Vvec(2*N+1:3*N), Ny, Nx);

% compute absolute magnitudes (kept for the wall-normal profile/slice
% plots below, and for the energy-norm summary -- magnitude is the
% right quantity there, it's only the 2D colorbar plots that needed
% signed data instead).
abs_u_resp = abs(u_resp);
abs_v_resp = abs(v_resp);
abs_w_resp = abs(w_resp);

abs_u_forc = abs(u_forc);
abs_v_forc = abs(v_forc);
abs_w_forc = abs(w_forc);


real_u_resp = real(u_resp);
real_v_resp = real(v_resp);
real_w_resp = real(w_resp);

real_u_forc = real(u_forc);
real_v_forc = real(v_forc);
real_w_forc = real(w_forc);

y = params.cheb_y;            % cheb points in [-1,1] (size Ny)
% build x vector consistent with fourdif scaling (0..Lx)
x = linspace(0, Lx, Nx+1); x = x(1:end-1);  % Nx points periodic

save('real_u_forc.mat', 'real_u_forc');
save('real_v_forc.mat', 'real_v_forc');
save('real_w_forc.mat', 'real_w_forc');
save('real_u_resp.mat', 'real_u_resp');
save('real_v_resp.mat', 'real_v_resp');
save('real_w_resp.mat', 'real_w_resp');

save('y.mat', 'y');
save('x.mat', 'x');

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