clear; clc; close all;

if \~exist('data', 'dir'), mkdir('data'); end
if \~exist('figures', 'dir'), mkdir('figures'); end

% ==============================================================================
% 1. PARAMETER FISIS & NUMERIK (SATUAN SI)
% ==============================================================================
D        = 0.27;       % Diameter tangki silinder (m)
h0       = 0.35;       % Ketinggian awal air (m)
d_main   = 0.005;      % Diameter lubang utama (m)
Cd_ideal = 1.0;        % Koefisien debit fluida ideal (-)
Cd_real  = 0.60;       % Koefisien debit realistis (-)
g        = 9.81;       % Percepatan gravitasi (m/s^2)
rho      = 998.0;      % Massa jenis air pada 20 C (kg/m^3)
mu       = 1.002e-3;   % Viskositas dinamik air pada 20 C (Pa.s)
dt_main  = 0.1;        % Langkah waktu utama (s)
A        = pi \* D^2 / 4.0;

% ==============================================================================
% 2. SIMULASI UTAMA (d = 5 mm, dt = 0,1 s)
% ==============================================================================
\[t_e, h_e, \~, \~, tk_e\]     = simulasi_numerik(dt_main, 'euler', d_main, Cd_real, D, h0, g);
\[t_r, h_r, v_r, Q_r, tk_r\] = simulasi_numerik(dt_main, 'rk4',   d_main, Cd_real, D, h0, g);

a_main      = pi \* d_main^2 / 4.0;
tk_ideal    = t_analitik(D, d_main, h0, Cd_ideal, g);
tk_real     = t_analitik(D, d_main, h0, Cd_real, g);
h_ana_real  = max(0.0, (sqrt(h0) - Cd_real  \* (a_main / A) \* sqrt(g / 2.0) .\* t_r).^2);
h_ana_ideal = max(0.0, (sqrt(h0) - Cd_ideal \* (a_main / A) \* sqrt(g / 2.0) .\* t_r).^2);

v0  = sqrt(2 \* g \* h0);
Q0  = Cd_real \* a_main \* v0 \* 1e6;
Re0 = (rho \* v0 \* d_main) / mu;

fprintf('=== HASIL SIMULASI UTAMA (d = 5 mm, h0 = 35 cm) ===\\n');
fprintf('Kecepatan awal semburan v(0) : %.3f m/s\\n', v0);
fprintf('Debit awal aktual Q(0)       : %.2f mL/s\\n', Q0);
fprintf('Bilangan Reynolds awal Re(0) : %.0f (Turbulen)\\n', Re0);
fprintf('t_kosong Analitik Ideal      : %.2f s\\n', tk_ideal);
fprintf('t_kosong Analitik Realistis  : %.2f s (%.2f min)\\n', tk_real, tk_real/60);
fprintf('t_kosong Numerik Euler       : %.2f s (Galat: %.4f%%)\\n', tk_e, abs(tk_e-tk_real)/tk_real*100);
fprintf('t_kosong Numerik RK4         : %.2f s (Galat: %.6f%%)\\n\\n', tk_r, abs(tk_r-tk_real)/tk_real*100);

% ==============================================================================
% 3. VARIASI DIAMETER LUBANG
% ==============================================================================
fprintf('=== VARIASI DIAMETER LUBANG (D = 27 cm, h0 = 35 cm) ===\\n');
d_list = \[0.003, 0.005, 0.008\];
for i = 1:length(d_list)
di = d_list(i);
t_id = t_analitik(D, di, h0, Cd_ideal, g);
t_rl = t_analitik(D, di, h0, Cd_real, g);
fprintf('d = %.1f mm | (D/d)^2 = %7.1f | t_ideal = %7.2f s | t_real = %7.2f s (%.2f min)\\n', ...
di\*1000, (D/di)^2, t_id, t_rl, t_rl/60);
end
fprintf('\\n');

% ==============================================================================
% 4. UJI KONVERGENSI GALAT PADA t = 600 s
% ==============================================================================
t_eval    = 600.0;
h_ex_600  = (sqrt(h0) - Cd_real \* (a_main / A) \* sqrt(g / 2.0) \* t_eval)^2;
dt_vals   = \[0.05, 0.1, 0.2, 0.5, 1.0, 2.0\];
konv_data = zeros(length(dt_vals), 3);

fprintf('=== UJI KONVERGENSI GALAT MUTLAK PADA t = 600 s ===\\n');
for i = 1:length(dt_vals)
dt    = dt_vals(i);
steps = round(t_eval / dt);
he = h0;
hr = h0;
for s = 1:steps
he = he + dt \* rhs(he, Cd_real, a_main, A, g);
k1 = rhs(hr, Cd_real, a_main, A, g);
k2 = rhs(hr + 0.5 \* dt \* k1, Cd_real, a_main, A, g);
k3 = rhs(hr + 0.5 \* dt \* k2, Cd_real, a_main, A, g);
k4 = rhs(hr + dt \* k3, Cd_real, a_main, A, g);
hr = hr + (dt / 6.0) \* (k1 + 2*k2 + 2*k3 + k4);
end
err_e = abs(he - h_ex_600);
err_r = max(abs(hr - h_ex_600), 1e-17);
konv_data(i, :) = \[dt, err_e, err_r\];
fprintf('dt = %4.2f s | Galat Euler = %.2e m | Galat RK4 = %.2e m\\n', dt, err_e, err_r);
end
fprintf('\\n');

% ==============================================================================
% 5. PROPAGASI KETIDAKPASTIAN & SIMULASI MONTE CARLO (N = 10.000)
% ==============================================================================
dD  = 0.001;
dd  = 0.00005;
dh0 = 0.001;
dCd = 0.02;

rel_unc_ana = sqrt((2*dD/D)^2 + (2*dd/d_main)^2 + (dCd/Cd_real)^2 + (dh0/(2\*h0))^2);
dt_prop     = tk_real \* rel_unc_ana;

rng(42);
N     = 10000;
D_mc  = D + dD .\* randn(N, 1);
d_mc  = d_main + dd .\* randn(N, 1);
h0_mc = h0 + dh0 .\* randn(N, 1);
Cd_mc = Cd_real + dCd .\* randn(N, 1);

t_mc   = t_analitik(D_mc, d_mc, h0_mc, Cd_mc, g);
mu_mc  = mean(t_mc);
std_mc = std(t_mc);

fprintf('=== ANALISIS KETIDAKPASTIAN ===\\n');
fprintf('Propagasi Analitik : %.2f +/- %.2f s (%.2f%%)\\n', tk_real, dt_prop, rel_unc_ana\*100);
fprintf('Monte Carlo (10k)  : %.2f +/- %.2f s (%.2f%%)\\n\\n', mu_mc, std_mc, (std_mc/mu_mc)\*100);

% ==============================================================================
% 6. VISUALISASI GRAFIK (4 FIGURE)
% ==============================================================================
fig1 = figure('Color', 'w', 'Position', \[100, 100, 720, 460\]);
plot(t_r, h_ana_ideal*100, '--', 'Color', \[0.5 0.5 0.5\], 'LineWidth', 1.8); hold on;
plot(t_r, h_ana_real*100,  '-',  'Color', \[0.0 0.35 0.75\], 'LineWidth', 2.2);
idx_mark = round(linspace(1, length(t_e)-1, 16));
plot(t_e(idx_mark), h_e(idx_mark)\*100, 'ro', 'MarkerSize', 6, 'LineWidth', 1.2);
plot(t_r(idx_mark), h_r(idx_mark)\*100, 'gs', 'MarkerSize', 6, 'LineWidth', 1.2);
grid on; box on; xlim(\[0 1350\]); ylim(\[0 37\]);
xlabel('Waktu, t (s)'); ylabel('Tinggi Permukaan Air, h (cm)');
title('Profil Penurunan Tinggi Permukaan Air h(t) (d = 5 mm)');
legend({'Analitik Ideal (C_d = 1,0)', 'Analitik Realistis (C_d = 0,60)', ...
'Numerik Euler (\\Deltat = 0,1 s)', 'Numerik RK4 (\\Deltat = 0,1 s)'}, 'Location', 'northeast');

fig2 = figure('Color', 'w', 'Position', \[140, 140, 720, 460\]);
yyaxis left
plot(t_r, v_r, '-', 'Color', \[0.0 0.35 0.75\], 'LineWidth', 2.2);
ylabel('Kecepatan Semburan, v (m/s)'); ylim(\[0 2.8\]);
yyaxis right
plot(t_r, Q_r\*1e6, '--', 'Color', \[0.85 0.45 0.0\], 'LineWidth', 2.2);
ylabel('Debit Aliran, Q (mL/s)'); ylim(\[0 33\]);
grid on; box on; xlim(\[0 1320\]);
xlabel('Waktu, t (s)');
title('Penurunan Linear Kecepatan Semburan v(t) dan Debit Q(t)');
legend({'Kecepatan Semburan v(t)', 'Debit Aktual Q(t)'}, 'Location', 'northeast');

fig3 = figure('Color', 'w', 'Position', \[180, 180, 720, 460\]);
loglog(konv_data(:,1), konv_data(:,2), '-o', 'Color', \[0.8 0.1 0.1\], 'LineWidth', 1.8); hold on;
loglog(konv_data(:,1), konv_data(:,3), '-s', 'Color', \[0.1 0.6 0.2\], 'LineWidth', 1.8);
grid on; box on;
xlabel('Langkah Waktu, \\Deltat (s)'); ylabel('Galat Mutlak pada t = 600 s (m)');
title('Konvergensi Galat Mutlak Metode Euler dan RK4 (Skala Log-Log)');
legend({'Euler (Orde 1, slope = 1,00)', 'RK4 (Orde 4, batas presisi mesin)'}, 'Location', 'southeast');

fig4 = figure('Color', 'w', 'Position', \[220, 220, 720, 460\]);
histogram(t_mc, 'BinWidth', 14, 'Normalization', 'pdf', ...
'FaceColor', \[0.35 0.65 0.95\], 'EdgeColor', \[0.1 0.3 0.7\]); hold on;
x_pdf = linspace(1120, 1480, 200);
y_pdf = (1 / (std_mc \* sqrt(2\*pi))) \* exp(-0.5 \* ((x_pdf - mu_mc) / std_mc).^2);
plot(x_pdf, y_pdf, 'r-', 'LineWidth', 2.2);
grid on; box on; xlim(\[1120 1480\]); ylim(\[0 0.0085\]);
xlabel('Waktu Pengosongan, t\_{kosong} (s)'); ylabel('Densitas Probabilitas');
title('Distribusi Waktu Pengosongan Simulasi Monte Carlo (N = 10.000)');
legend({'Histogram Monte Carlo (N = 10.000)', ...
sprintf('Kurva Normal (\\mu = %.1f s, \\sigma = %.1f s)', mu_mc, std_mc)}, 'Location', 'northeast');

% ==============================================================================
% 7. FUNGSI PENDUKUNG
% ==============================================================================
function dhdt = rhs(h, Cd, a, A, g)
if h <= 0.0
dhdt = 0.0;
else
dhdt = -Cd \* (a / A) \* sqrt(2.0 \* g \* h);
end
end

function tk = t_analitik(D_val, d_val, h0_val, Cd_val, g)
tk = (1.0 ./ Cd_val) .\* (D_val ./ d_val).^2 .\* sqrt(2.0 .\* h0_val ./ g);
end

function \[t_arr, h_arr, v_arr, Q_arr, t_kosong\] = simulasi_numerik(dt, metode, d_val, Cd_val, D, h0, g)
A = pi \* D^2 / 4.0;
a = pi \* d_val^2 / 4.0;
max_steps = ceil(t_analitik(D, d_val, h0, Cd_val, g) / dt) + 10;
t_arr = zeros(1, max_steps);
h_arr = zeros(1, max_steps);
v_arr = zeros(1, max_steps);
Q_arr = zeros(1, max_steps);

```
t = 0.0;
h = h0;
idx = 1;
t_arr(idx) = t;
h_arr(idx) = h;
v_arr(idx) = sqrt(2.0 * g * h);
Q_arr(idx) = Cd_val * a * v_arr(idx);

while h > 0.0
    if strcmpi(metode, 'euler')
        h_next = h + dt * rhs(h, Cd_val, a, A, g);
    else
        k1 = rhs(h, Cd_val, a, A, g);
        k2 = rhs(h + 0.5 * dt * k1, Cd_val, a, A, g);
        k3 = rhs(h + 0.5 * dt * k2, Cd_val, a, A, g);
        k4 = rhs(h + dt * k3, Cd_val, a, A, g);
        h_next = h + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4);
    end

    idx = idx + 1;
    if h_next <= 0.0
        frac = h / (h - h_next);
        t = t + frac * dt;
        t_arr(idx) = t; h_arr(idx) = 0.0; v_arr(idx) = 0.0; Q_arr(idx) = 0.0;
        break;
    end

    t = t + dt;
    h = h_next;
    v = sqrt(2.0 * g * h);
    t_arr(idx) = t; h_arr(idx) = h; v_arr(idx) = v; Q_arr(idx) = Cd_val * a * v;
end

t_arr = t_arr(1:idx);
h_arr = h_arr(1:idx);
v_arr = v_arr(1:idx);
Q_arr = Q_arr(1:idx);
t_kosong = t;

```

end