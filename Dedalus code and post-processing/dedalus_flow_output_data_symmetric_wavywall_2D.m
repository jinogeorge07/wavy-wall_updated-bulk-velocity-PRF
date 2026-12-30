clear all;
close all;
clc;

%folderpath = 'C:/Users/jinog/Documents/dedalus/channelflow/snapshots_channel'

% large channel box
%folderpath = 'E:/dedalus/Wavy Wall/dedalus_34241638_Re75/snapshots_channel'

% E:\dedalus\Wavy Wall\flexible signed distance function\optimum_vpm_symmetric_wavywall\epsilon 0.12\dedalus_45035570_Re500_NxNy_608x640\snapshots_channel
%E:\dedalus\Wavy Wall\flexible signed distance function\optimum_vpm_symmetric_wavywall\epsilon 0.12\Bulk velocity updated\dedalus_32354150_Re500
%folderpath = 'E:/dedalus/Wavy Wall/flexible signed distance function/optimum_vpm_symmetric_wavywall/epsilon 0.25/dedalus_22859770_Re500/snapshots_channel'
%folderpath = 'E:/dedalus/Wavy Wall/flexible signed distance function/optimum_vpm_symmetric_wavywall/epsilon 0.12/Bulk velocity updated/dedalus_32354150_Re500/snapshots_channel'
%folderpath = 'E:/dedalus/Wavy Wall/flexible signed distance function/optimum_vpm_symmetric_wavywall/epsilon 0.12/Bulk velocity updated/dedalus_34272835_Re2500/snapshots_channel'
%folderpath = 'E:/dedalus/Wavy Wall/flexible signed distance function/optimum_vpm_symmetric_wavywall/epsilon 0.25/Bulk velocity updated/dedalus_34273813_Re1500/snapshots_channel'
folderpath = 'E:/dedalus/Wavy Wall/flexible signed distance function/optimum_vpm_symmetric_wavywall/epsilon 0.25/Bulk velocity updated/dedalus_34906392_Re500/snapshots_channel'

% E:\dedalus\Wavy Wall\flexible signed distance function\optimum_vpm_symmetric_wavywall\epsilon 0.25\Bulk velocity updated\dedalus_34273813_Re1500\snapshots_channel

%folderpath = 'E:/dedalus/Wavy Wall/flexible signed distance function/optimum_vpm_symmetric_wavywall/epsilon 0.12/dedalus_29718390_Re1000/snapshots_channel'
cd(folderpath)

% dedalus_18522866_Re75
%folderpath = 'E:/dedalus/Wavy Wall/dedalus_33622799_Re75/snapshots_channel'
addpath('C:/Users/jinog/Documents/MATLAB/cbrewer2-master/cbrewer2');

%addpath('E:\dedalus\Wavy Wall\dedalus_32893242\snapshots_channel\cbrewer2-master');

% E:\dedalus\Wavy Wall\dedalus_34220049_Re75\snapshots_channel_stress
filePattern = fullfile(folderpath,'*.h5');
fileList = dir(filePattern);

flow = "2D" ; % flow can be 2D or 3D
%cd('C:/Users/jinog/Documents/MATLAB/snapshots') % cd into path where the file3s exist

h5disp('snapshots_channel_s1.h5'); % enter path to get to the file

% folderpath2 = 'E:/dedalus/Wavy Wall/dedalus_34220049_Re75/snapshots_channel_stress'
% cd(folderpath2)
% h5disp('snapshots_channel_stress_s1.h5'); % enter path to get to the file

% Wavy validation case Choo parameters
epsilon = 1.0*0.25
%epsilon = 0.12

h = 1;
y0 = h;
% A1 = 0.54;
% A2 = 0.54;

A1 = epsilon;
A2 = epsilon;
%Lx = 0.6 * pi;
Lx = 2.4;
Ly = 1.0 + 1.1*epsilon;


% Ny = 1152; % 48, 80
% Nx = 864; % 36, 64
% Ny = 1536; % 48, 80
% Nx = 1024; % 36, 64

%Re 2500
% Ny = 2064; % 48, 80
% Nx = 1120; % 36, 64

Ny = 672; % 48, 80
Nx = 608; % 36, 64

x_val = linspace(0, Lx, Nx);  % replaces fourdif x values for plotting only
y1_vals = -y0 - A1 * sin(2 * pi * x_val / Lx); % bottom wall
y2_vals =  y0 + A2 * sin(2 * pi * x_val / Lx); % top wall
%% ------------------------------------------------------------------------
% physical properties
% nu = 1*10^-3 ; % dynamic viscosity of water
% h = 2; % height of channel
rho = 1000; % density of water

% Detect and decide Re based on file read
tok = regexp(folderpath, 'Re(\d+(_\d+)*)', 'tokens', 'once');

if ~isempty(tok)
    re_str = strrep(tok{1}, '_', '.');   % e.g. '32.1'
    Re = str2double(re_str);
else
    warning('No Reynolds number found in folderpath: %s', folderpath);
    Re = NaN;  % or some default value
end

% Now Re = 32.1 and you can use it throughout your script
fprintf('Detected Re = %.2f\n', Re);

show_velocity = "true";
mask_axis = "false"
video = "OFF"
data_t_tot = zeros(400,1);
n= 1;

%% --- discover the x_/y_ dataset names -----------------------
firstFile = fullfile(folderpath, fileList(1).name);
scale_info = h5info(firstFile, '/scales');
names      = {scale_info.Datasets.Name};

ix = find(startsWith(names,'x_'),1);
iy = find(startsWith(names,'y_'),1);
if isempty(ix)||isempty(iy)
    error('Couldn’t find x_* or y_* under /scales');
end

x_name = names{ix};
y_name = names{iy};
%% ------------------xxxxxxxxxxxxxxxxxx------------------------

% delete(gcp("nocreate"));
% parpool(8); % EQUAL TO --NTASKS IN CLUSTER

for k = 1:1 %length(fileList)

    %filePath = fullfile(folderpath, fileList(k).name);


    filePath = [folderpath,'/snapshots_channel_s',num2str(k),'.h5']

    % fprintf('Reading file: %s\n', filePath);
    %%%--------------------------------------------------------%%%%%
    dataV{k} = h5read(filePath, '/tasks/velocity');
    %%%--------------------------------------------------------%%%%%

    %dataK{k} = h5read(filePath, '/tasks/stiffness');

    %% Velocity gradient
    dUdx{k} = h5read(filePath, '/tasks/dUdx');
    dUdy{k} = h5read(filePath, '/tasks/dUdy');
    dVdx{k} = h5read(filePath, '/tasks/dVdx');
    dVdy{k} = h5read(filePath, '/tasks/dVdy');

    %if k ==1
    %data_y = h5read(filePath, '/scales/y_hash_2c1da5940ac8593d53863fe7b647e57b44b9820f');
    %data_x = h5read(filePath, '/scales/x_hash_d0f963158a141cd8c7f416f18cfff03a6d595436');

    data_x = h5read(filePath, ['/scales/' x_name]);
    data_y = h5read(filePath, ['/scales/' y_name]);

    %end
    k;

end

data_time = h5read(filePath, '/scales/sim_time');
data_mask{k} = h5read(filePath, '/tasks/mask');

% folderpath = 'C:/Users/jinog/Documents/MATLAB'
% cd(folderpath)
%% Call function to create mask
addpath('C:/Users/jinog/Documents/MATLAB');
main_signed_dist_functn_1a;

size(dataV)
%load(dataV)

% dataV_all = cat(4, dataV{:});
% dUdx_all = cat(3, dUdx{:});
% dUdy_all = cat(3, dUdy{:});
% dVdx_all = cat(3, dVdx{:});
% dVdy_all = cat(3, dVdy{:});

dataV_all = dataV{end};
dUdx_all = dUdx{end};
dUdy_all = dUdy{end};
dVdx_all = dVdx{end};
dVdy_all = dVdy{end};

% dataV_all = cat(4, dataV{1}(:,:,:,end-99:end), dataV{2});
% dUdx_all = cat(3, dUdx{1}(:,:,end-99:end), dUdx{2});
% dUdy_all = cat(3, dUdy{1}(:,:,end-99:end), dUdy{2});
% dVdx_all = cat(3, dVdx{1}(:,:,end-99:end), dVdx{2});
% dVdy_all = cat(3, dVdy{1}(:,:,end-99:end), dVdy{2});

clear dataV dUdx dUdy dVdx dVdy

v1 = squeeze(dataV_all(:,:,1,:));
v2 = squeeze(dataV_all(:,:,2,:));
Nt = 101;

v1_avg = mean(v1,3);
v2_avg = mean(v2,3);
u_mean_zt = v1_avg;
v_mean_zt = v2_avg;

v1_avg(mask_smooth_solid) = NaN;
v2_avg(mask_smooth_solid) = NaN;
magnitude_mean = sqrt(v1_avg.^2 + v2_avg.^2);

dUdx_all = dUdx_all(:,:,:);
dUdy_all = dUdy_all(:,:,:);
dVdx_all = dVdx_all(:,:,:);
dVdy_all = dVdy_all(:,:,:);

dUdx_mean_zt = mean(dUdx_all,3);
dUdy_mean_zt = mean(dUdy_all,3);
dVdx_mean_zt = mean(dVdx_all,3);
dVdy_mean_zt = mean(dVdy_all,3);
mask_smooth = squeeze(data_mask{k}(:,:,1));
ntime = size(dataV_all, 4);   % total number of time steps

%% Find TKE over time
v1_x = squeeze(mean(dataV_all(:,:,1,:),2));
U_max = max(v1_x,[],1);

v2_x = squeeze(mean(dataV_all(:,:,2,:),2));
V_max = max(abs(v2_x),[],1);

% u(y) mean over time 
time = linspace(1,ntime,ntime);
figure(110)
plot(time, U_max, 'LineWidth', 1.5); 
xlabel('time')
ylabel('U(y)')
hold on

% Velocity fluctuations
v1_prime = v1 - u_mean_zt;
v2_prime = v2 - v_mean_zt;

% Spatially averaged TKE at each time step
TKE = squeeze(0.5*mean(mean(v1_prime.^2 + v2_prime.^2,1),2));
time2 = linspace(1,length(TKE),length(TKE));
figure(111)
plot(time2,TKE);
ylabel('TKE');
xlabel('time')
hold on
saveas(figure(110),'U_max_time_history.png');
saveas(figure(111),'TKE_time_history.png');


% %% ------- Mean velocity over z and time for input-output -----------------
% %% ------------------------------------------------------------------------
% u_mean_zt = mean(v1_avg,3);
% v_mean_zt = mean(v2_avg,3);
% w_mean_zt = mean(v3_avg,3);
%
% dUdx_mean_zt = mean(dUdx_avg,3);
% dUdy_mean_zt = mean(dUdy_avg,3);
% dVdx_mean_zt = mean(dVdx_avg,3);
% dVdy_mean_zt = mean(dVdy_avg,3);

% make output folder with Re in the name, e.g. mean_Re75.30
outdir = fullfile(pwd, sprintf('mean_v_Re%.2f_c%.2f', Re,c));
if ~exist(outdir,'dir'), mkdir(outdir); end

% save each to its own .mat
save(fullfile(outdir,'u_mean_zt.mat'),'u_mean_zt');       % add '-v7.3' if >2GB
save(fullfile(outdir,'v_mean_zt.mat'),'v_mean_zt');

save(fullfile(outdir,'dUdx_mean_zt.mat'),'dUdx_mean_zt');       % add '-v7.3' if >2GB
save(fullfile(outdir,'dUdy_mean_zt.mat'),'dUdy_mean_zt');
save(fullfile(outdir,'dVdx_mean_zt.mat'),'dVdx_mean_zt');
save(fullfile(outdir,'dVdy_mean_zt.mat'),'dVdy_mean_zt');

save(fullfile(outdir,'data_x.mat'),'data_x');
save(fullfile(outdir,'data_y.mat'),'data_y');
save(fullfile(outdir,'mask_smooth.mat'),'mask_smooth');
%% ------------------------------------------------------------------------
%% -----------------------------END ---------------------------------------

Nx = size(dataV_all, 2)
Ny = size(dataV_all, 1)
nsnaps = 30;               % number of snapshots you want

% Time indices to extract (evenly spaced)
snap_idx = round(linspace(2, ntime, nsnaps));

% Preallocate cell arrays
u_xy = cell(1, nsnaps);
v_xy = cell(1, nsnaps);
u_yz = cell(1, nsnaps);
v_yz = cell(1, nsnaps);

for i = 1:nsnaps
    % Extract and permute velocity components
    u = squeeze(dataV_all(:,:,1,snap_idx(i)));
    v = squeeze(dataV_all(:,:,2,snap_idx(i)));

    % Extract xy and yz slices
    u_xy{i} = squeeze(u(:,:));
    v_xy{i} = squeeze(v(:,:));

end

[X, Y] = meshgrid(data_x, data_y);
u_xy_final = squeeze(v1(:,:,end));

save(fullfile(outdir,'u_xy.mat'),'u_xy_final');

writematrix(data_x,'data_x.csv');
writematrix(data_y,'data_y.csv');
writematrix(X,'X.csv');
writematrix(Y,'Y.csv');
writematrix(mask_smooth,'mask_smooth.csv');
writematrix(u_xy_final,'u_xy.csv');

nLevels = 40;
nLevelsv = 40;
tick_enforcing = "manual";

if show_velocity == "true"

    % Create subfolders
    pcolor_folder = fullfile("figures_snapshots", "pcolor");
    contour_folder = fullfile("figures_snapshots", "contour");
    contourf_folder = fullfile("figures_snapshots", "contourf");

    if ~exist(pcolor_folder, 'dir')
        mkdir(pcolor_folder);
    end
    if ~exist(contour_folder, 'dir')
        mkdir(contour_folder);
    end
    if ~exist(contourf_folder, 'dir')
        mkdir(contourf_folder);
    end
    rwb1 = bluewhitered;

    % Find global limits first
    global_u_abs = max(abs([cellfun(@(x) min(x(:)), u_xy), cellfun(@(x) max(x(:)), u_xy)]));
    global_v_abs = max(abs([cellfun(@(x) min(x(:)), v_xy), cellfun(@(x) max(x(:)), v_xy)]));


%     %% === PCOLOR FIGURE LOOP ===
%     for i = 1:nsnaps
%         % --- u_xy pcolor ---
%         fig1 = figure(2*(i-1) + 1);
%         set(fig1, 'Position', [100, 100, 1000, 800]);
%         pcolor(X, Y, u_xy{i});
%         shading interp
%         max_u = max(abs(u_xy{i}(:)));
%         clim([-max_u max_u])
%         %clim([-global_u_abs global_u_abs])  % Symmetric around 0
%         colormap(rwb1);
% 
% 
%         c = colorbar;
%         existingTicks = c.Ticks;
%         minVal = min(c.Limits);
%         maxVal = max(c.Limits);
%         % Add min and max if not already present
%         numTicks = 6;
%         newTicks = unique([existingTicks, minVal, maxVal]);
%         ticks = linspace(minVal, maxVal, numTicks);
%         c.Ticks = ticks; % or newticks if you want max value
%         % Update labels to show actual values
%         c.TickLabels = arrayfun(@(x) num2str(x), ticks, 'UniformOutput', false);
%         c.FontSize = 32;
% 
%         %title(sprintf("U Velocity (pcolor) - Snapshot %d (t = %d)", i, snap_idx(i)))
%         hold on
%         plot(x_val, y1_vals, 'k', 'LineWidth', 1.5);
%         hold on
%         plot(x_val, y2_vals, 'k', 'LineWidth', 1.5);
%         hold on
%         plot(x_solid,y_solid,'.');
%         hold on
%         set(gca, 'FontSize', 32);
%         xlabel('X', 'FontSize', 24);
%         ylabel('Y', 'FontSize', 24);
%         saveas(fig1, fullfile(pcolor_folder, sprintf('u_pcolor_snapshot_%d.png', i)));
%         close(fig1); 
% 
%         % --- v_xy pcolor ---
%         fig2 = figure(2*(i-1) + 2);
%         set(fig2, 'Position', [100, 100, 1000, 800]);
%         pcolor(X, Y, v_xy{i});
%         shading interp
%         max_v = max(abs(v_xy{i}(:)));
%         clim([-max_v max_v])
%         %clim([min(v_xy{i}(:)) max(v_xy{i}(:))])
%         colormap(rwb1);
% 
%         c = colorbar;
%         existingTicks = c.Ticks;
%         minVal = min(c.Limits);
%         maxVal = max(c.Limits);
%         % Add min and max if not already present
%         newTicks = unique([existingTicks, minVal, maxVal]);
%         ticks = linspace(minVal, maxVal, numTicks);
%         c.Ticks = ticks;
%         % Update labels to show actual values
%         c.TickLabels = arrayfun(@(x) num2str(x), ticks, 'UniformOutput', false);
%         c.FontSize = 32;
% 
%         %title(sprintf("V Velocity (pcolor) - Snapshot %d (t = %d)", i, snap_idx(i)))
%         hold on
%         plot(x_val, y1_vals, 'k', 'LineWidth', 1.5)
%         hold on
%         plot(x_val, y1_vals, 'k', 'LineWidth', 1.5)
%         hold on
%         plot(x_solid,y_solid,'.');
%         hold on
%         set(gca, 'FontSize', 32);
%         xlabel('X', 'FontSize', 24);
%         ylabel('Y', 'FontSize', 24);
%         saveas(fig2, fullfile(pcolor_folder, sprintf('v_pcolor_snapshot_%d.png', i)));
%         close(fig2); 
%     end


    % % Define u video file
    % videoFile = fullfile(contourf_folder, 'u-velocity_contours.mp4');
    % v1 = VideoWriter(videoFile, 'MPEG-4');   % or 'Motion JPEG AVI'
    % v1.FrameRate = 4;                       % frames per second
    % open(v1);
    %
    %
    % % Define u video file
    % videoFile = fullfile(contourf_folder, 'v-velocity_contours.mp4');
    % v2 = VideoWriter(videoFile, 'MPEG-4');   % or 'Motion JPEG AVI'
    % v2.FrameRate = 4;                       % frames per second
    % open(v2);
    %

    %% === CONTOURF FIGURE LOOP ===
    for i = 1:nsnaps
        %======================================================================
        % Common settings
        %======================================================================
        numTicks = 6;

        %======================================================================
        % --- u_xy contour ---
        %======================================================================
        fig5 = figure(2*(i-1) + 1);
        clf(fig5)
        set(fig5, 'Position', [100, 100, 1000, 800]);

        ul = u_xy{i};
        umax = max(ul(:));
        umin = min(ul(:));

        levels = unique([ ...
            linspace(umin, 0, 10), ...      % many levels in negative band
            linspace(0, umax, 40) ...       % many levels in positive band
            ]);

        %contourf(X, Y, u_xy{i}, nLevels);
        contourf(X, Y, u_xy{i}, levels);
        hold on
        %     contour(X,Y,u_xy{i}, [0 0], 'k', 'LineWidth', 3);    % recirculation boundary
        %     hold on
        shading interp
        %max_u = max(abs(u_xy{i}(:)));
        %clim([-max_u max_u])
        clim([min(u_xy{i}(:)) max(u_xy{i}(:))])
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
        c.FontSize = 40;
        minVal = min(c.Limits);
        maxVal = max(c.Limits);
        ticks = linspace(minVal, maxVal, numTicks);
        c.Ticks = ticks;
        c.TickLabels = arrayfun(@(x) sprintf('%.2f', x), ticks, 'UniformOutput', false);

        fprintf('U Velocity Snapshot %d Min: %.3f\n', i, minVal);
        fprintf('U Velocity Snapshot %d Max: %.3f\n', i, maxVal);

        % --- labels / fonts (keep as-is) ---
        set(gca, 'FontSize', 40);
        xlabel('x', 'FontSize', 40);
        ylabel('y', 'FontSize', 40);

        % --- overlays (same as pcolor) ---
        hold on
        plot(x_val, y1_vals, 'k', 'LineWidth', 1.5)
        hold on
        plot(x_val, y2_vals, 'k', 'LineWidth', 1.5)
        hold on
        plot(x_solid, y_solid, '.k', 'Color', [0.5 0.5 0.5], 'MarkerSize', 12);
        hold on

        % --- FORCE contourf to match pcolor domain size ---
        set(gca,'YDir','normal')
        xlim([min(X(:)) max(X(:))])
        ylim([min(Y(:)) max(Y(:))])
        axis tight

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
            ax.XTick = newX;
        end


        ax.XTickLabel = arrayfun(@(x) sprintf('%.1f', x), newX, 'UniformOutput', false);

        % --- FIXED evenly spaced Y ticks ---
        nYticks = 7;   % choose how many you want (e.g. 7 or 9)
        ylims = ax.YLim; % already set by axis tight
        newY  = linspace(ylims(1), ylims(2), nYticks);

        ax.YTick = newY;
        ax.YTickLabel = arrayfun(@(y) sprintf('%.1f', y), newY, 'UniformOutput', false);

        saveas(fig5, fullfile(contourf_folder, sprintf('u_contour_snapshot_%d.png', i)));
        close(fig5); 
        %
        %     % Capture frame for video
        %     frame1 = getframe(fig5);
        %     writeVideo(v1, frame1);


        %======================================================================
        % --- v_xy contour ---
        %======================================================================
        fig6 = figure(2*(i-1) + 2);
        clf(fig6)
        set(fig6, 'Position', [100, 100, 1000, 800]);

        contourf(X, Y, v_xy{i}, nLevelsv);
        shading interp
        %max_v = max(abs(v_xy{i}(:)));
        %clim([-max_v max_v])
        clim([min(v_xy{i}(:)) max(v_xy{i}(:))])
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
        c.FontSize = 32;
        minVal = min(c.Limits);
        maxVal = max(c.Limits);
        ticks = linspace(minVal, maxVal, numTicks);
        c.Ticks = ticks;
        c.TickLabels = arrayfun(@(x) sprintf('%.2f', x), ticks, 'UniformOutput', false);

        fprintf('V Velocity Snapshot %d Min: %.3f\n', i, minVal);
        fprintf('V Velocity Snapshot %d Max: %.3f\n', i, maxVal);

        % --- labels / fonts (keep as-is) ---
        set(gca, 'FontSize', 32);
        xlabel('x', 'FontSize', 40);
        ylabel('y', 'FontSize', 40);

        hold on
        plot(x_val, y1_vals, 'k', 'LineWidth', 1.5)
        hold on
        plot(x_val, y2_vals, 'k', 'LineWidth', 1.5)
        hold on
        plot(x_solid, y_solid, '.k', 'Color', [0.5 0.5 0.5], 'MarkerSize', 12);
        hold off

        % --- FORCE contourf to match pcolor domain size ---
        set(gca,'YDir','normal')
        xlim([min(X(:)) max(X(:))])
        ylim([min(Y(:)) max(Y(:))])
        axis tight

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
            ax.XTick = newX;
        end
        ax.XTickLabel = arrayfun(@(x) sprintf('%.1f', x), newX, 'UniformOutput', false);

        % --- FIXED evenly spaced Y ticks ---
        nYticks = 7;   % choose how many you want (e.g. 7 or 9)
        ylims = ax.YLim; % already set by axis tight
        newY  = linspace(ylims(1), ylims(2), nYticks);

        ax.YTick = newY;
        ax.YTickLabel = arrayfun(@(y) sprintf('%.1f', y), newY, 'UniformOutput', false);

        saveas(fig6, fullfile(contourf_folder, sprintf('v_contour_snapshot_%d.png', i)));
        close(fig6); 
    end

    %close(v1); close(v2);

    mean_velocity_dedalus_postprocess_symmetric_wavywall_2D;

end

u_dedalus = u_xy{12};
v_dedalus = v_xy{12};

save('u_dedalus.mat','u_xy')
save('v_dedalus.mat','v_xy')

save('dedalus_x.mat','data_x')
save('dedalus_y.mat','data_y')

%% ------------------------xxxxxxxxxxxxxxxxxxxxxxxxxx----------------------
%% Find u velocity slices at given x to understand no-slip location
%% ------------------------xxxxxxxxxxxxxxxxxxxxxxxxxx----------------------
% Create output directory for plots
output_dir = sprintf('plots_Re_%g_mask_%.1f', Re, mask_const);
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

% Pick centerline slices
n = Nx;
x_idx_vec = linspace(1,n,n);  % <-- EDIT THIS VECTOR
z_idx = 1;          % center in z
t_idx = snap_idx(end);        % last snapshot
t_idx = t_idx/2;
u_thresh = 1e-3;              % velocity threshold
x_tol = 1e-6;                 % tolerance for wall match
%mask_smooth = squeeze(mask_smooth(:,:,t_idx));

v1 = permute(v1, [2, 1, 3]);  % reorder to (x, y, z, t)
v2 = permute(v2, [2, 1, 3]);  % reorder to (x, y, z, t)
%mask_smooth = mask_smooth';     % transpose if needed
l_star_grid = nan(length(x_idx_vec), 2);  % preallocate (2 l* per x)
%mask_midline;
writematrix(snap_idx,'snap_idx.csv');
mask_smooth = permute(mask_smooth,[2,1]);

%ywall_values;
for k = 1:length(x_idx_vec)
    x_idx = x_idx_vec(k);

    % Extract velocity and mask
    u_y = squeeze(v1(x_idx, :, t_idx));
    v_y = squeeze(v2(x_idx, :, t_idx));
    mask_y = squeeze(mask_smooth(x_idx, :));

    % Match x to wavy wall location
    %x_match = abs(x_wall2 - data_x(x_idx)) < x_tol;
    x_match = data_x(x_idx);
    y_wall_here1 = y_wall2a(x_idx);
    y_wall_here2 = y_wall2b(x_idx);
    y_wall_here = [y_wall_here1 y_wall_here2];

    [~, iy1] = min(abs(data_y - y_wall_here(1)));
    [~, iy2] = min(abs(data_y - y_wall_here(2)));

    y_wall_here1_cheb = data_y(iy1);   % scalar (closest y-grid point to bottom wall)
    y_wall_here2_cheb = data_y(iy2);   % scalar (closest y-grid point to top wall)

    if mod(x_idx,40) == 0
        %% ----------------Plot velocity(u,v) and mask ------------------------
        %% --------------------u velocity vs mask------------------------------
        figure;
        yyaxis left
        plot(data_y, u_y, 'b', 'LineWidth', 2);
        ylabel('Velocity U','FontSize', 22);
        ylim([min(u_y)-0.25, 2.00])

        %         yyaxis right
        %         %plot(data_y, mask_y, 'ko', 'LineStyle','none', 'MarkerFaceColor','k', 'MarkerSize',6);
        %         ylabel('Mask(y)','FontSize', 22);
        %         ylim([0, max(mask_y)*1.1])

        %     for i = 1:length(y_wall_here)
        %         xline(y_wall_here(i), 'r--', sprintf('y_{wall} #%d', i));
        %     end

        xline(y_wall_here1_cheb, 'r--', 'LineWidth', 1.5);
        xline(y_wall_here2_cheb, 'r--', 'LineWidth', 1.5);

        xlabel('y (wall normal)','FontSize', 22);
        %title(sprintf('U Velocity Profile vs. Mask at x = %.3f, t = %d, mask = %.1f', data_x(x_idx), t_idx, mask_const));
        lgd = legend('u(y)', 'mask(y)', 'Location', 'northwest');
        lgd.FontSize = 22;   % increase as needed
        lgd.Box = 'off';          % remove legend box
        grid off;

        ytick_range = min(data_y):0.5:max(data_y);
        xticks(ytick_range);
        xticklabels(arrayfun(@(x) sprintf('%.2f', x), ytick_range, 'UniformOutput', false));
        xlim([-Ly Ly])

        % ----- Custom Y ticks for velocity (left axis) -----
        u_min = min(u_y);
        u_max = 2.00;

        % choose spacing (adjust if needed)
        dy = (u_max - u_min)/6;   % 5 intervals
        %yticks_left = u_min-0.25:dy:u_max;
        yticks_left = unique([linspace(u_min-0.25, u_max, 5), 0]);
        %yticks_left = linspace(u_min-0.25, u_max, 5);  % 7 ticks exactly
        ylim([u_min-0.25, u_max])     % <<< IMPORTANT

        yyaxis left
        yticks(yticks_left)
        yticklabels(arrayfun(@(y) sprintf('%.2f', y), yticks_left, 'UniformOutput', false));

        % --- MAKE TICKS LARGER (THE ONLY CHANGE YOU WANTED) ---
        ax = gca;
        ax.XAxis.FontSize = 24;          % x ticks
        ax.YAxis(1).FontSize = 24;       % left y ticks
        ax.YAxis(2).TickValues = [];    % remove ticks
        ax.YAxis(2).TickLabels = {};    % remove tick labels


        filename_safe = sprintf('u velocity_mask_x_%.3f_t_%d_mask_%.1f.png', data_x(x_idx), t_idx, mask_const);
        saveas(gcf, fullfile(output_dir, filename_safe));


        %% end of plot --------------xxxxxxxxxxxxxxxxxx------------------------
    end

    %% --------------Displacement length calculation-----------------------
    %     crossing_idx_up   = find((u_y(1:end-1) < u_thresh) & (u_y(2:end) > u_thresh));
    %     crossing_idx_down = find((u_y(1:end-1) > u_thresh) & (u_y(2:end) < u_thresh));
    %     crossing_idx = sort([crossing_idx_up; crossing_idx_down]);


    crossing_idx_up = [];
    crossing_idx_down = [];

    % Search for crossings with early exit
    for i = 1:length(u_y)-1
        if isempty(crossing_idx_up) && u_y(i) <= u_thresh && u_y(i+1) >= u_thresh
            crossing_idx_up = i;
        end
        if isempty(crossing_idx_down) && u_y(i) >= u_thresh && u_y(i+1) <= u_thresh
            crossing_idx_down = i;
        end
        if ~isempty(crossing_idx_up) && ~isempty(crossing_idx_down)
            break;
        end
    end

    % Combine in order (bottom wall first)
    crossing_idx = sort([crossing_idx_up, crossing_idx_down]);


    l_star = zeros(1, length(crossing_idx));
    y_start = zeros(1, length(crossing_idx));

    for j = 1:length(crossing_idx)
        i = crossing_idx(j);
        y1 = data_y(i); y2 = data_y(i+1);
        u1 = u_y(i);    u2 = u_y(i+1);
        y_start(j) = y1 + (u_thresh - u1) * (y2 - y1) / (u2 - u1);
        l_star(j) = y_start(j) - y_wall_here(j);
    end

    %     fprintf('ℓ* at x = %.3f: ', data_x(x_idx));
    %     disp(l_star);

    if length(l_star) == 2
        l_star_grid(k, :) = l_star;
    else
        warning('At x = %.3f: expected 2 crossings, got %d', data_x(x_idx), length(l_star));
        l_star_grid(k, :) = nan;  % mark failure
    end

    % Summary stats
    l_star_bottom = min(l_star);
    l_star_top = max(l_star);
    y_wall_bottom = min(y_wall_here);
    y_wall_top = max(y_wall_here);


    if mod(x_idx,40) == 0

        % Plot l_star visualization
        figure;
        plot(u_y, data_y, 'b', 'LineWidth', 2); hold on;
        for i = 1:length(y_start)
            yline(y_start(i), 'k--', sprintf('y_{start} #%d', i));
        end
        for i = 1:length(y_wall_here)
            yline(y_wall_here(i), 'r--', sprintf('y_{wall} #%d', i));
        end

        xlabel('u'); ylabel('y');
        title(sprintf('Velocity vs y with y_{start} and y_{wall} at x = %.3f, Re = %g, mask = %.1f', ...
            data_x(x_idx), Re, mask_const));
        legend('u(y)', 'y_{start}', 'y_{wall}');
        grid on;

        saveas(gcf, fullfile(output_dir, ...
            sprintf('velocity_vs_y_x_%.3f_Re_%g_mask_%.1f.png', data_x(x_idx), Re, mask_const)));
    end

end



%     T = table(data_x, l_star_grid(:,1), l_star_grid(:,2), ...
%     'VariableNames', {'x', 'l_star_lower', 'l_star_upper'});
%     writetable(T, fullfile(output_dir, 'l_star_grid.csv'));

T = table(l_star_grid(:,1), l_star_grid(:,2), ...
    'VariableNames', {'l_star_lower', 'l_star_upper'});
writetable(T, fullfile(output_dir, 'l_star_grid.csv'));