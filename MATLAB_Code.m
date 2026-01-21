%% ========================================================================
%  Master Script: Transient shallow water wave interactions with a partially fragmented ice shelf
%  Author: Faraj Alshahrani  |  The University of Newcastle, Australia
%  ========================================================================
clear; clc; close all;

%% Output folders
base_path   = '/Users/f16/Library/CloudStorage/OneDrive-TheUniversityOfNewcastle/MDPI Paper/';
fig_path    = fullfile(base_path,'Figures');
movies_path = fullfile(base_path,'Movies');

if ~exist(fig_path,'dir'),    mkdir(fig_path);    end
if ~exist(movies_path,'dir'), mkdir(movies_path); end

%% Parameters (match published runs)
NMx = 1e4;
omega_values = linspace(1e-7, 0.1, 5000);  % avoid w=0 exactly
x = linspace(-50e3,250e3,NMx);
H_1 = 300;
h_values   = [20,50,100,150];   % → Figures 6–9
E_values   = [1e9,10e9,11e9];   % 1,10,11 GPa
N_shelves  = [1,2,3];           % semi-infinite vs multiple
gap        = 2e4*ones(1, max(N_shelves)-1);   % gaps between shelves
L          = 4e4*ones(1, 3);                   % lengths for up to 3 shelves
p_i = 922.5; p_w = 1025; 

%% Wave packet (as paper)
omega_centre = 0.05; scale = 5000; amplitude = 1/(2*pi);
f_hat = omega_values(2)*(amplitude*2*sqrt(pi*scale) .* ...
        exp(-scale*(omega_values.'-omega_centre).^2));

%% Time grids
% Snapshots used in Figs. 6–9
time_snap = [-500, 1000, 1500, 2500];

% Movie time: long enough for the wave to go across all shelves (actual time behaviour)
g = 9.81;
c = sqrt(g*H_1);                    % shallow-water speed
domain_len = max(x) - min(x);       % ~300 km = 3e5 m
T_travel = domain_len / c;          % characteristic travel time

% Run movie from slightly before arrival to well after passage
time_values_movie = linspace(-0.2*T_travel, 1.2*T_travel, 200);

%% Storage for energy curves for Figs. 10–12
nH = numel(h_values);
ReEn_fig10 = cell(nH,1);   % N=3, E=10 GPa
TrEn_fig10 = cell(nH,1);

ReEn_fig11_E1  = cell(nH,1);   % N=3, E=1 GPa
ReEn_fig11_E11 = cell(nH,1);   % N=3, E=11 GPa

ReEn_fig12_N1 = cell(nH,1);    % N=1, E=10 GPa
ReEn_fig12_N3 = cell(nH,1);    % N=3, E=10 GPa

%% ------------------------------------------------------------------------
%  MAIN PARAMETER LOOPS
% -------------------------------------------------------------------------
for hi = 1:numel(h_values)
    h = h_values(hi);
    H_2 = H_1 - h;

    for Ei = 1:numel(E_values)
        E = E_values(Ei);

        for Ns = 1:numel(N_shelves)
            N = N_shelves(Ns);

            % Frequency domain storage (vectors over ω)
            u_store   = ones(NMx,numel(omega_values));
            phi_store = ones(NMx,numel(omega_values));
            ReEn_store = zeros(numel(omega_values),1);
            TrEn_store = zeros(numel(omega_values),1);

            % -------- Frequency loop --------
            for k = 1:numel(omega_values)
                w = omega_values(k);

                if N == 0
                    phi = Function1_F1(w,H_1,x); 
                elseif N == 1
                    [u, phi, ~, ReEn, TrEn] = Function2_F1(H_1,H_2,h,w,x,E);
                    u_store(:,k)   = u;
                    phi_store(:,k) = phi;
                    ReEn_store(k)  = ReEn;
                    TrEn_store(k)  = TrEn;
                else
                    % Use only as many shelf lengths/gaps as N requires
                    L_eff   = L(1:N);
                    gap_eff = gap(1:max(N-1,0));
                    [u, phi, ~, ReEn, TrEn] = Function3_F1(L_eff, H_1, H_2, h, w, gap_eff, N, x, E);
                    u_store(:,k)   = u;
                    phi_store(:,k) = phi;
                    ReEn_store(k)  = ReEn;
                    TrEn_store(k)  = TrEn;
                end
            end

            % ------------------------------------------------------------------
            % Store energy curves for later plotting (Figs. 10–12)
            % ------------------------------------------------------------------
            % Fig. 10: N = 3, E = 10 GPa
            if (N == 3) && (abs(E - 10e9) < 1)
                ReEn_fig10{hi} = ReEn_store;
                TrEn_fig10{hi} = TrEn_store;
            end

            % Fig. 11: N = 3, E = 1 and 11 GPa
            if (N == 3) && (abs(E - 1e9) < 1)
                ReEn_fig11_E1{hi} = ReEn_store;
            end
            if (N == 3) && (abs(E - 11e9) < 1)
                ReEn_fig11_E11{hi} = ReEn_store;
            end

            % Fig. 12: N = 1 vs N = 3 for E = 10 GPa
            if abs(E - 10e9) < 1
                if N == 1
                    ReEn_fig12_N1{hi} = ReEn_store;
                elseif N == 3
                    ReEn_fig12_N3{hi} = ReEn_store;
                end
            end

            % ------------------------------------------------------------------
            % Time-domain snapshots (Figs. 6–9): ONLY N=3, E=10 GPa
            % (kept in the style you liked for Fig6)
            % ------------------------------------------------------------------
            if (N == 3) && (abs(E - 10e9) < 1)

                % column vectors (ensure shapes are Nω×1)
                omega_col = omega_values(:);     % Nω×1
                fhat_col  = f_hat(:);            % Nω×1

                % helper: NMx×Nω  *  (Nω×1)  ->  NMx×1
                compute_time_u = @(t) real( u_store * ( fhat_col .* exp(-1i*omega_col*t) ) );

                % Use first N lengths/gaps (safe if arrays are longer)
                L_eff   = L(1:N);
                gap_eff = gap(1:max(N-1,0));

                % ---- Build ice mask; last shelf forced to reach x = max(x) ----
                ice_mask = false(size(x));
                left = 0;                                  % first shelf starts at x = 0
                for j = 1:N
                    if j < N
                        right = left + L_eff(j);
                    else
                        right = max(x);                    % last shelf goes to domain end (250 km)
                    end
                    ice_mask = ice_mask | (x >= left & x <= right);
                    if j < N
                        left = right + gap_eff(j);         % hop across water gap to next shelf
                    end
                end
                % water is ~ice_mask (includes x<0 and all gaps)

                % Map hi → figure number (6–9)
                fig_number = 5 + hi;      % hi=1→6, hi=2→7, hi=3→8, hi=4→9
                panel_letters = 'abcd';   % (a),(b),(c),(d)

                % ---- Make the four PNG snapshots (same as before) ----
                for s = 1:numel(time_snap)
                    t = time_snap(s);
                    time_u = compute_time_u(t);

                    % split with NaNs so lines don't connect across boundaries
                    y_ice   = time_u; y_ice(~ice_mask)  = NaN;   % ice (red)
                    y_water = time_u; y_water(ice_mask) = NaN;   % water (blue)

                    fig = figure('Visible','off');
                    hold on;
                    box on;
                    plot(x/1000, y_water, 'b', 'LineWidth', 2);  % water = blue
                    plot(x/1000, y_ice,   'r', 'LineWidth', 2);  % ice   = red
                    hold off; grid on;
                    xlabel('$x$ (km)','FontSize',25,'Interpreter','latex');
                    ylabel('$U(x,t)$ (m)','FontSize',25,'Interpreter','latex');
                    set(gca,'FontSize',22,'LineWidth',1.5)
                    ylim([-2 2]); yticks(-2:1:2); 
                    xlim([-50 250]);xticks(-50:50:250);% U-axis from -2 to 2
                    % (No xlim here – full domain, as in your good Fig6)

                    fname = fullfile(fig_path, ...
                    sprintf('fig%d%c.png', fig_number, panel_letters(s)));
                    exportgraphics(fig, fname, 'Resolution', 300);
                    close(fig);
                end

                % ------------------------------------------------------------------
                %  Movies: Movie1–Movie4 for Fig6–Fig9
                %  Actual time behaviour over a long interval
                % ------------------------------------------------------------------
                x_km = x/1000;
                % Larger off-screen figure only for the movie (does NOT affect other figures)
                fig = figure('Units','normalized','Position',[0.1 0.1 0.8 0.6]);
                set(fig,'PaperPositionMode','auto');  % higher-resolution canvas for the video
                nT = numel(time_values_movie);
                frames(nT) = struct('cdata',[],'colormap',[]);


                for ti = 1:nT
                    t = time_values_movie(ti);
                    time_u = compute_time_u(t);

                    % use same mask: water = blue, ice = red
                    y_ice   = time_u; y_ice(~ice_mask)  = NaN;
                    y_water = time_u; y_water(ice_mask) = NaN;
                    box on;
                    plot(x_km, y_water, 'b','LineWidth',2.0); hold on;
                    plot(x_km, y_ice,   'r','LineWidth',2.0); hold off;
                    grid on;
                    xlabel('$x$ (km)','FontSize',25,'Interpreter','latex');
                    ylabel('$U(x,t)$ (m)','FontSize',25,'Interpreter','latex');
                    set(gca,'FontSize',22,'LineWidth',1.5)
                    ylim([-2 2]); yticks(-2:1:2);
                    xlim([-50 250]);xticks(-50:50:250);
                    % full domain in x, so you see wave travelling along all shelves
                    drawnow;
                    frames(ti) = getframe(fig);
                end

                % Map hi to Movie1–Movie4
                movie_index = hi;   % hi=1→Movie1 (Fig6), hi=2→Movie2 (Fig7), etc.
                moviefile = fullfile(movies_path, sprintf('Movie%d.mp4', movie_index));
                v = VideoWriter(moviefile, 'MPEG-4');
                v.FrameRate = 15;
                open(v); writeVideo(v, frames); close(v);
                close(fig);
            end

        end % Ns
    end % Ei
end % hi

%% ------------------------------------------------------------------------
%  POST-PROCESS: ENERGY FIGURES (10, 11, 12) AS PNG
% -------------------------------------------------------------------------

% ---------------------- Figure 10: Transmitted & Reflected ----------------
letters10 = 'abcdefgh';  % a–h
for hi = 1:nH
    if ~isempty(TrEn_fig10{hi}) && ~isempty(ReEn_fig10{hi})
        % hi mapping: 1→(a,b), 2→(c,d), 3→(e,f), 4→(g,h)
        idxT = 2*(hi-1) + 1;   % transmitted
        idxR = 2*(hi-1) + 2;   % reflected

        % Transmitted
        fig = figure('Visible','off');
        box on;
        plot(omega_values, TrEn_fig10{hi}, 'r','LineWidth',1); grid on;
        xlabel('$\omega$','FontSize',25,'Interpreter','latex'); 
        ylabel('$\varepsilon_t$','FontSize',25,'Interpreter','latex');
        title('Transmitted Energy','FontSize',25,'Interpreter','latex');

        xlim([0 0.1]);
        fname = fullfile(fig_path, sprintf('fig10%c.png', letters10(idxT)));
        exportgraphics(fig, fname, 'Resolution', 300);
        close(fig);

        % Reflected
        fig = figure('Visible','off');
        box on;
        plot(omega_values, ReEn_fig10{hi}, 'b','LineWidth',1); grid on;
        xlabel('$\omega$','FontSize',25,'Interpreter','latex');
        ylabel('$\varepsilon_r$','FontSize',25,'Interpreter','latex');
        title('Reflected Energy','FontSize',25,'Interpreter','latex');
        set(gca,'FontSize',25);
        xlim([0 0.1]);
        fname = fullfile(fig_path, sprintf('fig10%c.png', letters10(idxR)));
        exportgraphics(fig, fname, 'Resolution', 300);
        close(fig);
    end
end

% ---------------------- Figure 11: Reflected, E=1 vs 11 GPa ---------------
letters11 = 'abcdefgh';  % a–h
for hi = 1:nH
    % (a,c,e,g) → E=1 GPa; (b,d,f,h) → E=11 GPa
    idxE1  = 2*(hi-1) + 1;
    idxE11 = 2*(hi-1) + 2;

    % E = 1 GPa
    if ~isempty(ReEn_fig11_E1{hi})
        fig = figure('Visible','off');
        box on;
        plot(omega_values, ReEn_fig11_E1{hi}, 'b','LineWidth',0.9); grid on;
        xlabel('$\omega$','FontSize',25,'Interpreter','latex');
        ylabel('$\varepsilon_r$','FontSize',25,'Interpreter','latex');
        title('E = 1 GPa','FontSize',25,'Interpreter','latex');
        set(gca,'FontSize',25);
        xlim([0 0.1]);
        fname = fullfile(fig_path, sprintf('fig11%c.png', letters11(idxE1)));
        exportgraphics(fig, fname, 'Resolution', 300);
        close(fig);
    end

    % E = 11 GPa
    if ~isempty(ReEn_fig11_E11{hi})
        fig = figure('Visible','off');
        box on;
        plot(omega_values, ReEn_fig11_E11{hi}, 'b','LineWidth',0.9); grid on;
        xlabel('$\omega$','FontSize',25,'Interpreter','latex');
        ylabel('$\varepsilon_r$','FontSize',25,'Interpreter','latex');
        title('E = 11 GPa','FontSize',25,'Interpreter','latex');
        xlim([0 0.1]);
        set(gca,'FontSize',25);
        fname = fullfile(fig_path, sprintf('fig11%c.png', letters11(idxE11)));
        exportgraphics(fig, fname, 'Resolution', 300);
        close(fig);
    end
end

% ---------------------- Figure 12: Reflected, N=1 vs N=3 ------------------
letters12 = 'abcdefgh';  % a–h
for hi = 1:nH
    % (a,c,e,g) → N=1; (b,d,f,h) → N=3  (E=10 GPa in both)
    idxN1 = 2*(hi-1) + 1;
    idxN3 = 2*(hi-1) + 2;

    % N = 1
    if ~isempty(ReEn_fig12_N1{hi})
        fig = figure('Visible','off');
        plot(omega_values, ReEn_fig12_N1{hi}, 'k--','LineWidth',1); grid on;
        xlabel('$\omega$','FontSize',25,'Interpreter','latex');
        ylabel('$\varepsilon_r$','FontSize',25,'Interpreter','latex');
        title('Semi-Infinite Ice','FontSize',25,'Interpreter','latex');
        set(gca,'FontSize',25);
        xlim([0 0.1]);
        fname = fullfile(fig_path, sprintf('fig12%c.png', letters12(idxN1)));
        exportgraphics(fig, fname, 'Resolution', 300);
        close(fig);
    end

    % N = 3
    if ~isempty(ReEn_fig12_N3{hi})
        fig = figure('Visible','off');
        plot(omega_values, ReEn_fig12_N3{hi}, 'b','LineWidth',1); grid on;
        xlabel('$\omega$','FontSize',25,'Interpreter','latex');
        ylabel('$\varepsilon_r$','FontSize',25,'Interpreter','latex');
        title('Multiple Ice Shelf','FontSize',25,'Interpreter','latex');
        xlim([0 0.1]);
        set(gca,'FontSize',25);
        fname = fullfile(fig_path, sprintf('fig12%c.png', letters12(idxN3)));
        exportgraphics(fig, fname, 'Resolution', 300);
        close(fig);
    end
end

%% =============================== FUNCTIONS ===============================
% (Technical parts unchanged from your code)
% -------------------------------------------------------------------------
function T = TransferMatrix_F1(w,h,L,H_1,H_2,E)
v = 0.33; g = 9.81; p_w = 1025; p_i = 922.5; 
R = (w^2)/(g*H_1); k = abs(roots([1 0 R])); k = k(1);
FR = (E*h^3)/(12*(1-v^2));
A = (H_2*FR)/p_w;
B = (H_2*g) - ((H_2*w^2*922.5*h)/p_w);
C1 = w^2;
r = roots([A 0 0 0 B 0 C1]);
pr=10;
for i=1:length(r)
    if real(round(r(i),pr))==0 && imag(round(r(i),pr))>0, r(3)=r(i);
    elseif real(round(r(i),pr))<0 && imag(round(r(i),pr))>0, r(1)=r(i);
    elseif real(round(r(i),pr))<0 && imag(round(r(i),pr))<0, r(2)=r(i); 
    end
end
A = [1,1,-exp(r(1)*L),-exp(r(2)*L),-exp(r(3)*L),-1,-1,-1;
     H_1*1i*k,-H_1*1i*k,H_2*r(1)*exp(r(1)*L),H_2*r(2)*exp(r(2)*L),H_2*r(3)*exp(r(3)*L),-H_2*r(1),-H_2*r(2),-H_2*r(3);
     0,0,r(1)^4*exp(r(1)*L),r(2)^4*exp(r(2)*L),r(3)^4*exp(r(3)*L),r(1)^4,r(2)^4,r(3)^4;
     0,0,-r(1)^5*exp(r(1)*L),-r(2)^5*exp(r(2)*L),-r(3)^5*exp(r(3)*L),r(1)^5,r(2)^5,r(3)^5;
     0,0,1,1,1,exp(r(1)*L),exp(r(2)*L),exp(r(3)*L);
     0,0,-H_2*r(1),-H_2*r(2),-H_2*r(3),H_2*r(1)*exp(r(1)*L),H_2*r(2)*exp(r(2)*L),H_2*r(3)*exp(r(3)*L);
     0,0,r(1)^4,r(2)^4,r(3)^4,r(1)^4*exp(r(1)*L),r(2)^4*exp(r(2)*L),r(3)^4*exp(r(3)*L);
     0,0,-r(1)^5,-r(2)^5,-r(3)^5,r(1)^5*exp(r(1)*L),r(2)^5*exp(r(2)*L),r(3)^5*exp(r(3)*L)];
B = [0,0;0,0;0,0;0,0;exp(1i*k*L),exp(-1i*k*L);
     H_1*1i*k*exp(1i*k*L),-H_1*1i*k*exp(-1i*k*L);0,0;0,0];
T = A\B;
end

function TF = LastTransferMatrix_F1(w,h,H_1,H_2,E)
v = 0.33; g = 9.81; p_w = 1025; p_i = 922.5; 
R = (w^2)/(g*H_1); k = abs(roots([1 0 R])); k = k(1);
FR = (E*h^3)/(12*(1-v^2));
A = (H_2*FR)/p_w;
B = (H_2*g) - ((H_2*w^2*922.5*h)/p_w);
C1 = w^2;
r = roots([A 0 0 0 B 0 C1]);
pr=10;
for i=1:length(r)
    if real(round(r(i),pr))==0 && imag(round(r(i),pr))>0, r(3)=r(i);
    elseif real(round(r(i),pr))<0 && imag(round(r(i),pr))>0, r(1)=r(i);
    elseif real(round(r(i),pr))<0 && imag(round(r(i),pr))<0, r(2)=r(i);
    end
end
A = [1,1,-1,-1;
     H_1*1i*k,-H_1*1i*k,-H_2*r(1),-H_2*r(2);
     0,0,-r(1)^4,-r(2)^4;
     0,0,-r(1)^5,-r(2)^5];
B = [1,0;H_2*r(3),0;r(3)^4,0;r(3)^5,0];
TF = A\B;
end

function r_roots = Rroots_F1(w,h,H_2,E)
v = 0.33; g = 9.81; p_w = 1025; p_i = 922.5; 
FR = (E*h^3)/(12*(1-v^2));
A = (H_2*FR)/p_w;
B = (H_2*g) - ((H_2*w^2*922.5*h)/p_w);
C1 = w^2;
r = roots([A 0 0 0 B 0 C1]);
pr=10;
for i=1:length(r)
    if real(round(r(i),pr))==0 && imag(round(r(i),pr))>0, r(3)=r(i);
    elseif real(round(r(i),pr))<0 && imag(round(r(i),pr))>0, r(1)=r(i);
    elseif real(round(r(i),pr))<0 && imag(round(r(i),pr))<0, r(2)=r(i); 
    end
end
r_roots = [r(1); r(2); r(3)];
end

function k_roots = Kroots_F1(w,H_1)
g = 9.81;
R = (w^2)/(g*H_1);
k = roots([1 0 R]);
k_roots = abs(k(1));
end

function phi = Function1_F1(w,H_1,x)
k = Kroots_F1(w,H_1);
phi = exp(1i*k*x) + exp(-1i*k*x);
end

function [u,phi,En,ReEn,TrEn] = Function2_F1(H_1,H_2,h,w,x,E)
Vel=zeros(size(x)); Dis=zeros(size(x));
TF = LastTransferMatrix_F1(w,h,H_1,H_2,E);
alpha = cell(1,1); R = cell(1,1);
alpha{1}(3:4,:)=[1/TF(1);0];
R{1}=TF(1:2,:)*alpha{1}(3:4,:);
alpha{1}(1:2,:)=TF(3:4,:)*alpha{1}(3:4,:);
k=Kroots_F1(w,H_1); r=Rroots_F1(w,h,H_2,E);
for i=1:length(x)
    if x(i)<=0
        Vel(i)=R{1}(1)*exp(1i*k*x(i))+R{1}(2)*exp(-1i*k*x(i));
        Dis(i)=(H_1/-1i/w)*(-k^2*R{1}(1)*exp(1i*k*x(i))-k^2*R{1}(2)*exp(-1i*k*x(i)));
    else
        Vel(i)=alpha{1}(1)*exp(r(1)*x(i))+alpha{1}(2)*exp(r(2)*x(i))+alpha{1}(3)*exp(r(3)*x(i));
        Dis(i)=(H_2/-1i/w)*(r(1)^2*alpha{1}(1)*exp(r(1)*x(i))+r(2)^2*alpha{1}(2)*exp(r(2)*x(i))+r(3)^2*alpha{1}(3)*exp(r(3)*x(i)));
    end
end
Dis = Dis * (-1i*w)/(k^2*H_1);
v = 0.33; p_w = 1025; 
TrEn = abs(alpha{1}(3))^2 * H_2/H_1/abs(k) * ...
       ((2*H_2*(E*h^3)/(12*(1-v^2))*abs(r(3))^7/w^2/1025)+abs(r(3)));
ReEn = abs(R{1}(2))^2;
En = TrEn + ReEn;
u = Dis; phi = Vel;
end

function [u,phi,En,ReEn,TrEn] = Function3_F1(L,H_1,H_2,h,w,gap,N,x,E)
% Fixed (R2024a): consistent array sizes and safe accumulation
X = zeros(1,2*N-1);
for i = 1:2*N-1
    if mod(i,2)==1
        X(i) = sum(L(1:(i-1)/2)) + sum(gap(1:(i-1)/2));
    else
        X(i) = X(i-1) + L(i/2);
    end
end

T=cell(length(L),1); P=cell(length(L),1);
R=cell(length(L),1); r=cell(length(L),1);
alpha=cell(length(L),1); beta=cell(length(L),1);
M=eye(2);

nx = length(x); nL = length(L);
phi = zeros(nx,nL); u = zeros(nx,nL);
Vel=zeros(nx,1); Dis=zeros(nx,1);

k=Kroots_F1(w,H_1);
for i=1:nL, r{i}=Rroots_F1(w,h,H_2,E); end
for i=2:N
    P{i}=[exp(-1i*k*(X(2*i-1)-X(2*i-3))),0;0,exp(1i*k*(X(2*i-1)-X(2*i-3)))];
end
for i=1:nL-1
    T{i}=TransferMatrix_F1(w,h,L(i),H_1,H_2,E);
    M=M*T{i}(1:2,:)*P{i+1};
end
TF=LastTransferMatrix_F1(w,h,H_1,H_2,E);
Total=M*TF(1:2,:);
alpha{nL}(3:4,:)=[1/Total(1);0];
R{nL}=P{nL}*TF(1:2,:)*alpha{nL}(3:4,:);
alpha{nL}(1:2,:)=TF(3:4,:)*alpha{nL}(3:4,:);
for i=nL-1:-1:2
    R{i}=P{i}*T{i}(1:2,:)*R{i+1}(1:2,:);
    beta{i}=T{i}(3:5,:)*R{i+1}(1:2,:);
    alpha{i}=T{i}(6:8,:)*R{i+1}(1:2,:);
end
R{1}=Total*alpha{nL}(3:4,:);
beta{1}=T{1}(3:5,:)*R{2}(1:2,:);
alpha{1}=T{1}(6:8,:)*R{2}(1:2,:);
m=0;
for j=1:nL
    v=j+m;
    for i=1:nx
        if j==1
            if x(i)<=0
                phi(i,j)=R{j}(1)*exp(1i*k*x(i))+R{j}(2)*exp(-1i*k*x(i));
                u(i,j)=(H_1/-1i/w)*(-k^2*R{j}(1)*exp(1i*k*x(i))-k^2*R{j}(2)*exp(-1i*k*x(i)));
            elseif (0<=x(i) && x(i)<=X(v+1))
                phi(i,j)=beta{j}(1)*exp(-r{j}(1)*(x(i)-X(v+1)))+beta{j}(2)*exp(-r{j}(2)*(x(i)-X(v+1)))+...
                         beta{j}(3)*exp(-r{j}(3)*(x(i)-X(v+1)))+alpha{j}(1)*exp(r{j}(1)*x(i))+...
                         alpha{j}(2)*exp(r{j}(2)*x(i))+alpha{j}(3)*exp(r{j}(3)*x(i));
                u(i,j)=(H_2/-1i/w)*(r{j}(1)^2*beta{j}(1)*exp(-r{j}(1)*(x(i)-X(v+1)))+...
                         r{j}(2)^2*beta{j}(2)*exp(-r{j}(2)*(x(i)-X(v+1)))+r{j}(3)^2*beta{j}(3)*exp(-r{j}(3)*(x(i)-X(v+1)))+...
                         r{j}(1)^2*alpha{j}(1)*exp(r{j}(1)*x(i))+r{j}(2)^2*alpha{j}(2)*exp(r{j}(2)*x(i))+...
                         r{j}(3)^2*alpha{j}(3)*exp(r{j}(3)*x(i)));
            end
        end
        if j>1 && j<nL
            if (X(v-1)<=x(i) && x(i)<=X(v))
                phi(i,j)=R{j}(1)*exp(1i*k*(x(i)-X(v-2)))+R{j}(2)*exp(-1i*k*(x(i)-X(v-2)));
                u(i,j)=(H_1/-1i/w)*(-k^2*R{j}(1)*exp(1i*k*(x(i)-X(v-2)))-k^2*R{j}(2)*exp(-1i*k*(x(i)-X(v-2))));
            elseif (X(v)<=x(i) && x(i)<=X(v+1))
                phi(i,j)=beta{j}(1)*exp(-r{j}(1)*(x(i)-X(v+1)))+beta{j}(2)*exp(-r{j}(2)*(x(i)-X(v+1)))+...
                         beta{j}(3)*exp(-r{j}(3)*(x(i)-X(v+1)))+alpha{j}(1)*exp(r{j}(1)*(x(i)-X(v)))+...
                         alpha{j}(2)*exp(r{j}(2)*(x(i)-X(v)))+alpha{j}(3)*exp(r{j}(3)*(x(i)-X(v)));
                u(i,j)=(H_2/-1i/w)*(r{j}(1)^2*beta{j}(1)*exp(-r{j}(1)*(x(i)-X(v+1)))+...
                         r{j}(2)^2*beta{j}(2)*exp(-r{j}(2)*(x(i)-X(v+1)))+r{j}(3)^2*beta{j}(3)*exp(-r{j}(3)*(x(i)-X(v+1)))+...
                         r{j}(1)^2*alpha{j}(1)*exp(r{j}(1)*(x(i)-X(v)))+r{j}(2)^2*alpha{j}(2)*exp(r{j}(2)*(x(i)-X(v)))+...
                         r{j}(3)^2*alpha{j}(3)*exp(r{j}(3)*(x(i)-X(v))));
            end
        end
        if j==nL
            if (X(v-1)<=x(i) && x(i)<=X(v))
                phi(i,j)=R{j}(1)*exp(1i*k*(x(i)-X(v-2)))+R{j}(2)*exp(-1i*k*(x(i)-X(v-2)));
                u(i,j)=(H_1/-1i/w)*(-k^2*R{j}(1)*exp(1i*k*(x(i)-X(v-2)))-k^2*R{j}(2)*exp(-1i*k*(x(i)-X(v-2))));
            elseif (X(v)<=x(i))
                phi(i,j)=alpha{j}(1)*exp(r{j}(1)*(x(i)-X(v)))+alpha{j}(2)*exp(r{j}(2)*(x(i)-X(v)))+...
                         alpha{j}(3)*exp(r{j}(3)*(x(i)-X(v)));
                u(i,j)=(H_2/-1i/w)*(r{j}(1)^2*alpha{j}(1)*exp(r{j}(1)*(x(i)-X(v)))+...
                         r{j}(2)^2*alpha{j}(2)*exp(r{j}(2)*(x(i)-X(v)))+...
                         r{j}(3)^2*alpha{j}(3)*exp(r{j}(3)*(x(i)-X(v))));
            end
        end
        if isnan(phi(i,j)), phi(i,j)=0; end
        if isnan(u(i,j)),   u(i,j)=0;   end
    end
    u(:,j)=u(:,j)*(-1i*w)/(k^2*H_1);
    Vel=Vel+phi(:,j); Dis=Dis+u(:,j);
    m=m+1;
end
v = 0.33; p_w = 1025; 
TrEn=abs(alpha{nL}(3))^2*H_2/H_1/abs(k)* ...
     ((2*H_2*(E*h^3)/(12*(1-v^2))*abs(r{nL}(3))^7/w^2/1025)+abs(r{nL}(3)));
ReEn=abs(R{1}(2))^2;
En=TrEn+ReEn;
u=Dis; phi=Vel;
end
