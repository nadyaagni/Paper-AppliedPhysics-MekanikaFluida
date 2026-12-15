clear; clc;

% ==============================================================================
% SKRIP VERIFIKASI & VALIDASI OTOMATIS SIMULASI HUKUM TORRICELLI (MATLAB)
% ==============================================================================
fprintf('\n');
fprintf('LAPORAN VERIFIKASI & VALIDASI OTOMATIS SIMULASI HUKUM TORRICELLI\n');
fprintf('\n');

% 1. Parameter Fisis & Numerik (Satuan SI)
D        = 0.27;       % Diameter tangki silinder (m)
h0       = 0.35;       % Ketinggian awal permukaan air (m)
d_main   = 0.005;      % Diameter lubang utama (m)
Cd_ideal = 1.0;        % Koefisien debit ideal (-)
Cd_real  = 0.60;       % Koefisien debit realistis (-)
g        = 9.81;       % Percepatan gravitasi (m/s^2)
rho      = 998.0;      % Massa jenis air pada 20 C (kg/m^3)
mu       = 1.002e-3;   % Viskositas dinamik air pada 20 C (Pa.s)
dt_main  = 0.1;        % Langkah waktu utama (s)

A      = pi * (D^2) / 4.0;
a_main = pi * (d_main^2) / 4.0;
status_semua_uji = true;

% ------------------------------------------------------------------------------
% UJI 1: Verifikasi Waktu Pengosongan Analitik vs Numerik (Euler & RK4)
% ------------------------------------------------------------------------------
tk_ideal = t_analitik(D, d_main, h0, Cd_ideal, g);
tk_real  = t_analitik(D, d_main, h0, Cd_real, g);
tk_euler = simulasi_tkosong(dt_main, 'euler', d_main, Cd_real, D, h0, g);
tk_rk4   = simulasi_tkosong(dt_main, 'rk4',   d_main, Cd_real, D, h0, g);

galat_euler_persen = abs(tk_euler - tk_real) / tk_real * 100.0;
galat_rk4_persen   = abs(tk_rk4 - tk_real) / tk_real * 100.0;

lulus_uji_1 = (galat_rk4_persen < 1e-3) && (galat_euler_persen < 0.1);
status_semua_uji = status_semua_uji && lulus_uji_1;

fprintf('\n[1] VERIFIKASI WAKTU PENGOSONGAN TOTAL (d = 5 mm, h0 = 35 cm)\n');
fprintf('    - Solusi Analitik Ideal (Cd = 1,00) : %8.2f s\n', tk_ideal);
fprintf('    - Solusi Analitik Real  (Cd = 0,60) : %8.2f s (Acuan)\n', tk_real);
fprintf('    - Simulasi Euler (dt = 0,1 s)       : %8.2f s | Galat = %.4f%%\n', tk_euler, galat_euler_persen);
fprintf('    - Simulasi RK4   (dt = 0,1 s)       : %8.2f s | Galat = %.6f%%\n', tk_rk4, galat_rk4_persen);
if lulus_uji_1
fprintf('    -> STATUS UJI 1: LULUS (PASS)\n');
else
fprintf('    -> STATUS UJI 1: GAGAL (FAIL)\n');
end

% ------------------------------------------------------------------------------
% UJI 2: Verifikasi Orde Konvergensi Numerik (Regresi Log-Log pada t = 600 s)
% ------------------------------------------------------------------------------
t_eval      = 600.0;
h_eksak_600 = (sqrt(h0) - Cd_real * (a_main / A) * sqrt(g / 2.0) * t_eval)^2;
dt_vals     = [0.05, 0.1, 0.2, 0.5, 1.0, 2.0];
err_euler   = zeros(size(dt_vals));
err_rk4     = zeros(size(dt_vals));

for i = 1:length(dt_vals)
dt    = dt_vals(i);
steps = round(t_eval / dt);
he = h0;
hr = h0;
for s = 1:steps
he = he + dt * rhs(he, Cd_real, a_main, A, g);
k1 = rhs(hr, Cd_real, a_main, A, g);
k2 = rhs(hr + 0.5 * dt * k1, Cd_real, a_main, A, g);
k3 = rhs(hr + 0.5 * dt * k2, Cd_real, a_main, A, g);
k4 = rhs(hr + dt * k3, Cd_real, a_main, A, g);
hr = hr + (dt / 6.0) * (k1 + k2 + k2 + k3 + k3 + k4);
end
err_euler(i) = abs(he - h_eksak_600);
err_rk4(i)   = abs(hr - h_eksak_600);
end

p_euler     = polyfit(log10(dt_vals), log10(err_euler), 1);
slope_euler = p_euler(1);

p_rk4     = polyfit(log10(dt_vals(4:end)), log10(err_rk4(4:end)), 1);
slope_rk4 = p_rk4(1);

lulus_uji_2 = (abs(slope_euler - 1.0) < 0.05) && (abs(slope_rk4 - 4.0) < 0.3);
status_semua_uji = status_semua_uji && lulus_uji_2;

fprintf('\n[2] VERIFIKASI ORDE KONVERGENSI SKEMA INTEGRASI (t = 600 s)\n');
fprintf('    - Slope Log-Log Euler (Teori = 1,00) : %.4f\n', slope_euler);
fprintf('    - Slope Log-Log RK4   (Teori = 4,00) : %.4f\n', slope_rk4);
fprintf('    - Galat RK4 pada dt = 0,1 s          : %.2e m (Batas presisi mesin)\n', err_rk4(2));
if lulus_uji_2
fprintf('    -> STATUS UJI 2: LULUS (PASS)\n');
else
fprintf('    -> STATUS UJI 2: GAGAL (FAIL)\n');
end

% ------------------------------------------------------------------------------
% UJI 3: Validasi Rezim Aliran Turbulen (Re > 4000)
% ------------------------------------------------------------------------------
v_awal           = sqrt(2.0 * g * h0);
Re_awal          = (rho * v_awal * d_main) / mu;
v_batas_turbulen = (4000.0 * mu) / (rho * d_main);
h_batas_turbulen = (v_batas_turbulen^2) / (2.0 * g);

t_transisi = (sqrt(h0) - sqrt(h_batas_turbulen)) / (Cd_real * (a_main / A) * sqrt(g / 2.0));
persen_durasi_turbulen = (t_transisi / tk_real) * 100.0;

lulus_uji_3 = (Re_awal > 4000.0) && (persen_durasi_turbulen > 90.0);
status_semua_uji = status_semua_uji && lulus_uji_3;

fprintf('\n[3] VALIDASI BATAS FISIS REZIM TURBULEN (Re > 4000)\n');
fprintf('    - Bilangan Reynolds Awal Re(0)       : %.0f\n', Re_awal);
fprintf('    - Tinggi Air Ambang Re = 4000        : %.2f cm\n', h_batas_turbulen * 100.0);
fprintf('    - Proporsi Durasi Rezim Turbulen     : %.2f%% dari waktu total\n', persen_durasi_turbulen);
if lulus_uji_3
fprintf('    -> STATUS UJI 3: LULUS (PASS)\n');
else
fprintf('    -> STATUS UJI 3: GAGAL (FAIL)\n');
end

% ------------------------------------------------------------------------------
% UJI 4: Verifikasi Silang Ketidakpastian Analitik vs Monte Carlo (N = 10.000)
% ------------------------------------------------------------------------------
dD  = 0.001;
dd  = 0.00005;
dh0 = 0.001;
dCd = 0.02;

term_D   = (2.0 * dD / D)^2;
term_d   = (2.0 * dd / d_main)^2;
term_Cd  = (dCd / Cd_real)^2;
term_h0  = (dh0 / (2.0 * h0))^2;
rel_unc_ana = sqrt(term_D + term_d + term_Cd + term_h0);
sigma_ana   = tk_real * rel_unc_ana;

rng(42);
N     = 10000;
D_mc  = D + dD .* randn(N, 1);
d_mc  = d_main + dd .* randn(N, 1);
h0_mc = h0 + dh0 .* randn(N, 1);
Cd_mc = Cd_real + dCd .* randn(N, 1);

t_mc     = t_analitik(D_mc, d_mc, h0_mc, Cd_mc, g);
mu_mc    = mean(t_mc);
sigma_mc = std(t_mc);

selisih_rerata_persen = abs(mu_mc - tk_real) / tk_real * 100.0;
selisih_sigma_s       = abs(sigma_mc - sigma_ana);

lulus_uji_4 = (selisih_rerata_persen < 0.5) && (selisih_sigma_s < 1.5);
status_semua_uji = status_semua_uji && lulus_uji_4;

fprintf('\n[4] VERIFIKASI SILANG KETIDAKPASTIAN (ANALITIK VS MONTE CARLO)\n');
fprintf('    - Propagasi Analitik  : (%.2f +/- %.2f) s (%.2f%%)\n', tk_real, sigma_ana, rel_unc_ana * 100.0);
fprintf('    - Monte Carlo (10k)   : (%.2f +/- %.2f) s (%.2f%%)\n', mu_mc, sigma_mc, (sigma_mc / mu_mc) * 100.0);
fprintf('    - Selisih Simp. Baku  : %.2f s (< 1,5 s)\n', selisih_sigma_s);
if lulus_uji_4
fprintf('    -> STATUS UJI 4: LULUS (PASS)\n');
else
fprintf('    -> STATUS UJI 4: GAGAL (FAIL)\n');
end

fprintf('\n========================================================================\n');
if status_semua_uji
fprintf('KESIMPULAN VERIFIKASI: SEMUA 4 PENGUJIAN DINYATAKAN LULUS (VALID)\n');
else
fprintf('KESIMPULAN VERIFIKASI: TERDAPAT PENGUJIAN YANG PERLU DIPERIKSA ULANG\n');
end
fprintf('========================================================================\n');

% ==============================================================================
% FUNGSI PENDUKUNG LOKAL
% ==============================================================================
function dhdt = rhs(h, Cd, a, A, g)
if h <= 0.0
dhdt = 0.0;
else
dhdt = -Cd * (a / A) * sqrt(2.0 * g * h);
end
end

function tk = t_analitik(D_val, d_val, h0_val, Cd_val, g)
tk = (1.0 ./ Cd_val) .* ((D_val ./ d_val).^2) .* sqrt(2.0 .* h0_val ./ g);
end

function t_kosong = simulasi_tkosong(dt, metode, d_val, Cd_val, D, h0, g)
A = pi * (D^2) / 4.0;
a = pi * (d_val^2) / 4.0;
t = 0.0;
h = h0;
while h > 0.0
if strcmpi(metode, 'euler')
h_next = h + dt * rhs(h, Cd_val, a, A, g);
else
k1 = rhs(h, Cd_val, a, A, g);
k2 = rhs(h + 0.5 * dt * k1, Cd_val, a, A, g);
k3 = rhs(h + 0.5 * dt * k2, Cd_val, a, A, g);
k4 = rhs(h + dt * k3, Cd_val, a, A, g);
h_next = h + (dt / 6.0) * (k1 + k2 + k2 + k3 + k3 + k4);
end

    if h_next <= 0.0
        frac = h / (h - h_next);
        t = t + frac * dt;
        break;
    end
    t = t + dt;
    h = h_next;
end
t_kosong = t;


end