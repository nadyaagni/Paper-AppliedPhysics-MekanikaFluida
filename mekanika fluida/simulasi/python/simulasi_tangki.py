import os
import numpy as np

# Membuat direktori keluaran secara otomatis apabila belum tersedia
os.makedirs("data", exist_ok=True)
os.makedirs("figures", exist_ok=True)

# ==============================================================================
# 1. PARAMETER FISIS & NUMERIK (SATUAN SI)
# ==============================================================================
D        = 0.27        # Diameter tangki silinder (m)
h0       = 0.35        # Ketinggian awal permukaan air (m)
d_main   = 0.005       # Diameter lubang keluaran utama (m)
Cd_ideal = 1.0         # Koefisien debit fluida ideal tanpa viskositas (-)
Cd_real  = 0.60        # Koefisien debit realistis lubang bertepi tajam (-)
g        = 9.81        # Percepatan gravitasi bumi (m/s^2)
rho      = 998.0       # Massa jenis air pada 20 derajat Celcius (kg/m^3)
mu       = 1.002e-3    # Viskositas dinamik air pada 20 derajat Celcius (Pa.s)
dt_main  = 0.1         # Langkah waktu integrasi numerik utama (s)

A = np.pi * D**2 / 4.0 # Luas penampang tangki silinder (m^2)

# ==============================================================================
# 2. DEFINISI FUNGSI MODEL FISIS & METODE NUMERIK
# ==============================================================================
def rhs(h, Cd, a):
    """Mengevaluasi laju perubahan tinggi air dh/dt sesuai Hukum Torricelli."""
    if h <= 0.0:
        return 0.0
    return -Cd * (a / A) * np.sqrt(2.0 * g * h)

def t_analitik(D_val, d_val, h0_val, Cd_val):
    """Menghitung waktu pengosongan total secara analitik eksak (s)."""
    return (1.0 / Cd_val) * (D_val / d_val)**2 * np.sqrt(2.0 * h0_val / g)

def simulasi_numerik(dt, metode="rk4", d_val=d_main, Cd_val=Cd_real):
    """Menjalankan integrasi waktu ODE menggunakan skema Euler atau RK4."""
    a = np.pi * d_val**2 / 4.0
    t, h = 0.0, h0
    v0_inst = np.sqrt(2.0 * g * h)
    t_list = [t]
    h_list = [h]
    v_list = [v0_inst]
    Q_list = [Cd_val * a * v0_inst]

    while h > 0.0:
        if metode == "euler":
            h_next = h + dt * rhs(h, Cd_val, a)
        elif metode == "rk4":
            k1 = rhs(h, Cd_val, a)
            k2 = rhs(h + 0.5 * dt * k1, Cd_val, a)
            k3 = rhs(h + 0.5 * dt * k2, Cd_val, a)
            k4 = rhs(h + dt * k3, Cd_val, a)
            h_next = h + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        else:
            raise ValueError("Metode harus 'euler' atau 'rk4'.")

        # Deteksi titik kosong h = 0 menggunakan interpolasi linear
        if h_next <= 0.0:
            frac = h / (h - h_next) if (h - h_next) != 0.0 else 1.0
            t += frac * dt
            h = 0.0
            t_list.append(t)
            h_list.append(0.0)
            v_list.append(0.0)
            Q_list.append(0.0)
            break

        t += dt
        h = h_next
        v = np.sqrt(2.0 * g * h)
        t_list.append(t)
        h_list.append(h)
        v_list.append(v)
        Q_list.append(Cd_val * a * v)

    return np.array(t_list), np.array(h_list), np.array(v_list), np.array(Q_list), t

# ==============================================================================
# 3. EKSPOR DERET WAKTU UTAMA (d = 5 mm, dt = 0,1 s)
# ==============================================================================
t_e, h_e, _, _, tk_e = simulasi_numerik(dt_main, "euler", d_main, Cd_real)
t_r, h_r, v_r, Q_r, tk_r = simulasi_numerik(dt_main, "rk4", d_main, Cd_real)

a_main = np.pi * d_main**2 / 4.0
tk_ideal = t_analitik(D, d_main, h0, Cd_ideal)
tk_real = t_analitik(D, d_main, h0, Cd_real)

h_ana_real = np.maximum(0.0, (np.sqrt(h0) - Cd_real * (a_main / A) * np.sqrt(g / 2.0) * t_r)**2)
h_ana_ideal = np.maximum(0.0, (np.sqrt(h0) - Cd_ideal * (a_main / A) * np.sqrt(g / 2.0) * t_r)**2)

# Samakan panjang array Euler agar sejajar dengan t_r saat dicuplik setiap 50 langkah
h_e_pad = np.zeros_like(t_r)
n_copy = min(len(h_e), len(t_r))
h_e_pad[:n_copy] = h_e[:n_copy]

np.savetxt(
    "data/profil_utama.dat",
    np.column_stack([
        t_r[::50],
        h_ana_ideal[::50] * 100.0,
        h_ana_real[::50] * 100.0,
        h_e_pad[::50] * 100.0,
        h_r[::50] * 100.0,
        v_r[::50],
        Q_r[::50] * 1e6
    ]),
    header="t(s) h_ideal(cm) h_real(cm) h_euler(cm) h_rk4(cm) v(m/s) Q(mL/s)"
)

# ==============================================================================
# 4. UJI KONVERGENSI GALAT PADA t = 600 s
# ==============================================================================
t_eval = 600.0
h_ex_600 = (np.sqrt(h0) - Cd_real * (a_main / A) * np.sqrt(g / 2.0) * t_eval)**2
dt_vals = [0.05, 0.1, 0.2, 0.5, 1.0, 2.0]
konv_data = []

for dt in dt_vals:
    steps = int(round(t_eval / dt))
    he, hr = h0, h0
    for _ in range(steps):
        he += dt * rhs(he, Cd_real, a_main)
        k1 = rhs(hr, Cd_real, a_main)
        k2 = rhs(hr + 0.5 * dt * k1, Cd_real, a_main)
        k3 = rhs(hr + 0.5 * dt * k2, Cd_real, a_main)
        k4 = rhs(hr + dt * k3, Cd_real, a_main)
        hr += (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    konv_data.append([dt, abs(he - h_ex_600), max(abs(hr - h_ex_600), 1e-17)])

np.savetxt("data/konvergensi.dat", konv_data, header="dt(s) err_euler(m) err_rk4(m)")

# ==============================================================================
# 5. SIMULASI MONTE CARLO (N = 10.000) & PROPAGASI KETIDAKPASTIAN
# ==============================================================================
np.random.seed(42)
N = 10000
D_mc = np.random.normal(0.27, 0.001, N)
d_mc = np.random.normal(0.005, 0.00005, N)
h0_mc = np.random.normal(0.35, 0.001, N)
Cd_mc = np.random.normal(0.60, 0.02, N)

t_mc = t_analitik(D_mc, d_mc, h0_mc, Cd_mc)
np.savetxt("data/monte_carlo.dat", t_mc, header="t_kosong_mc(s)")

# Cetak ringkasan hasil komputasi ke terminal
v0 = np.sqrt(2.0 * g * h0)
Q0 = Cd_real * a_main * v0 * 1e6
Re0 = (rho * v0 * d_main) / mu

print("=== RINGKASAN HASIL SIMULASI HUKUM TORRICELLI ===")
print(f"Kecepatan awal v(0)          : {v0:.3f} m/s")
print(f"Debit aktual awal Q(0)       : {Q0:.2f} mL/s")
print(f"Bilangan Reynolds awal Re(0) : {Re0:.0f}")
print(f"t_kosong Analitik Ideal      : {tk_ideal:.2f} s")
print(f"t_kosong Analitik Realistis  : {tk_real:.2f} s ({tk_real/60.0:.2f} min)")
print(f"t_kosong Numerik Euler       : {tk_e:.2f} s (Galat: {abs(tk_e - tk_real)/tk_real*100:.4f}%)")
print(f"t_kosong Numerik RK4         : {tk_r:.2f} s (Galat: {abs(tk_r - tk_real)/tk_real*100:.6f}%)")
print(f"Monte Carlo (N = 10.000)     : {np.mean(t_mc):.2f} +/- {np.std(t_mc, ddof=1):.2f} s")
print("Semua berkas .dat berhasil diekspor ke folder data/.")