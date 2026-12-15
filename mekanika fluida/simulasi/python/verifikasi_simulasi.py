import os
import numpy as np

# Memastikan fungsi dan parameter diimpor atau didefinisikan ulang secara mandiri
from simulasi_tangki import (
    D, h0, d_main, Cd_ideal, Cd_real, g, rho, mu, dt_main, A,
    rhs, t_analitik, simulasi_numerik
)

def jalankan_verifikasi():
    print("=" * 72)
    print("LAPORAN VERIFIKASI & VALIDASI OTOMATIS SIMULASI HUKUM TORRICELLI")
    print("=" * 72)

    a_main = np.pi * d_main**2 / 4.0
    status_semua_uji = True

    # --------------------------------------------------------------------------
    # UJI 1: Verifikasi Solusi Analitik vs Numerik (Euler & RK4) pada Kasus Utama
    # --------------------------------------------------------------------------
    tk_ideal = t_analitik(D, d_main, h0, Cd_ideal)
    tk_real  = t_analitik(D, d_main, h0, Cd_real)
    _, _, _, _, tk_euler = simulasi_numerik(dt_main, "euler", d_main, Cd_real)
    _, _, _, _, tk_rk4   = simulasi_numerik(dt_main, "rk4",   d_main, Cd_real)

    galat_euler_persen = abs(tk_euler - tk_real) / tk_real * 100.0
    galat_rk4_persen   = abs(tk_rk4 - tk_real) / tk_real * 100.0

    # Toleransi ketat: RK4 < 0.001% dan Euler < 0.1%
    lulus_uji_1 = (galat_rk4_persen < 1e-3) and (galat_euler_persen < 0.1)
    status_semua_uji &= lulus_uji_1

    print("\n[1] VERIFIKASI WAKTU PENGOSONGAN TOTAL (d = 5 mm, h0 = 35 cm)")
    print(f"    - Solusi Analitik Ideal (Cd = 1,00) : {tk_ideal:8.2f} s")
    print(f"    - Solusi Analitik Real  (Cd = 0,60) : {tk_real:8.2f} s (Acuan)")
    print(f"    - Simulasi Euler (dt = 0,1 s)       : {tk_euler:8.2f} s | Galat = {galat_euler_persen:.4f}%")
    print(f"    - Simulasi RK4   (dt = 0,1 s)       : {tk_rk4:8.2f} s | Galat = {galat_rk4_persen:.6f}%")
    print(f"    -> STATUS UJI 1: {'LULUS (PASS)' if lulus_uji_1 else 'GAGAL (FAIL)'}")

    # --------------------------------------------------------------------------
    # UJI 2: Verifikasi Orde Konvergensi Numerik (Regresi Log-Log)
    # --------------------------------------------------------------------------
    t_eval = 600.0
    h_eksak_600 = (np.sqrt(h0) - Cd_real * (a_main / A) * np.sqrt(g / 2.0) * t_eval)**2
    dt_vals = np.array([0.05, 0.1, 0.2, 0.5, 1.0, 2.0])
    err_euler = []
    err_rk4   = []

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
        err_euler.append(abs(he - h_eksak_600))
        err_rk4.append(abs(hr - h_eksak_600))

    err_euler = np.array(err_euler)
    err_rk4   = np.array(err_rk4)

    # Regresi linear log10(error) vs log10(dt)
    slope_euler = np.polyfit(np.log10(dt_vals), np.log10(err_euler), 1)[0]
    # Untuk RK4 ambil rentang sebelum batas presisi mesin 64-bit (dt >= 0.5 s)
    slope_rk4   = np.polyfit(np.log10(dt_vals[3:]), np.log10(err_rk4[3:]), 1)[0]

    lulus_uji_2 = (abs(slope_euler - 1.0) < 0.05) and (abs(slope_rk4 - 4.0) < 0.3)
    status_semua_uji &= lulus_uji_2

    print("\n[2] VERIFIKASI ORDE KONVERGENSI SKEMA INTEGRASI (t = 600 s)")
    print(f"    - Slope Log-Log Euler (Teori = 1,00) : {slope_euler:.4f}")
    print(f"    - Slope Log-Log RK4   (Teori = 4,00) : {slope_rk4:.4f}")
    print(f"    - Galat RK4 pada dt = 0,1 s          : {err_rk4[1]:.2e} m (Batas presisi mesin)")
    print(f"    -> STATUS UJI 2: {'LULUS (PASS)' if lulus_uji_2 else 'GAGAL (FAIL)'}")

    # --------------------------------------------------------------------------
    # UJI 3: Validasi Rezim Aliran Turbulen & Batas Operasional Cd Konstan
    # --------------------------------------------------------------------------
    v_awal = np.sqrt(2.0 * g * h0)
    Re_awal = (rho * v_awal * d_main) / mu
    # Batas bawah ketinggian saat Re = 4000
    v_batas_turbulen = (4000.0 * mu) / (rho * d_main)
    h_batas_turbulen = (v_batas_turbulen**2) / (2.0 * g)

    t_transisi = (np.sqrt(h0) - np.sqrt(h_batas_turbulen)) / (Cd_real * (a_main / A) * np.sqrt(g / 2.0))
    persen_durasi_turbulen = (t_transisi / tk_real) * 100.0

    lulus_uji_3 = (Re_awal > 4000.0) and (persen_durasi_turbulen > 90.0)
    status_semua_uji &= lulus_uji_3

    print("\n[3] VALIDASI BATAS FISIS REZIM TURBULEN (Re > 4000)")
    print(f"    - Bilangan Reynolds Awal Re(0)       : {Re_awal:,.0f}")
    print(f"    - Tinggi Air Ambang Re = 4000        : {h_batas_turbulen*100:.2f} cm")
    print(f"    - Proporsi Durasi Rezim Turbulen     : {persen_durasi_turbulen:.2f}% dari waktu total")
    print(f"    -> STATUS UJI 3: {'LULUS (PASS)' if lulus_uji_3 else 'GAGAL (FAIL)'}")

    # --------------------------------------------------------------------------
    # UJI 4: Verifikasi Silang Propagasi Ketidakpastian Analitik vs Monte Carlo
    # --------------------------------------------------------------------------
    dD, dd, dh0, dCd = 0.001, 0.00005, 0.001, 0.02
    rel_unc_ana = np.sqrt((2*dD/D)**2 + (2*dd/d_main)**2 + (dCd/Cd_real)**2 + (dh0/(2*h0))**2)
    sigma_ana = tk_real * rel_unc_ana

    np.random.seed(42)
    N = 10000
    t_mc = t_analitik(
        np.random.normal(D, dD, N),
        np.random.normal(d_main, dd, N),
        np.random.normal(h0, dh0, N),
        np.random.normal(Cd_real, dCd, N)
    )
    mu_mc    = np.mean(t_mc)
    sigma_mc = np.std(t_mc, ddof=1)

    selisih_rerata_persen = abs(mu_mc - tk_real) / tk_real * 100.0
    selisih_sigma_s       = abs(sigma_mc - sigma_ana)

    lulus_uji_4 = (selisih_rerata_persen < 0.5) and (selisih_sigma_s < 1.5)
    status_semua_uji &= lulus_uji_4

    print("\n[4] VERIFIKASI SILANG KETIDAKPASTIAN (ANALITIK VS MONTE CARLO)")
    print(f"    - Propagasi Analitik  : ({tk_real:.2f} +/- {sigma_ana:.2f}) s ({rel_unc_ana*100:.2f}%)")
    print(f"    - Monte Carlo (10k)   : ({mu_mc:.2f} +/- {sigma_mc:.2f}) s ({sigma_mc/mu_mc*100:.2f}%)")
    print(f"    - Selisih Simp. Baku  : {selisih_sigma_s:.2f} s (< 1,5 s)")
    print(f"    -> STATUS UJI 4: {'LULUS (PASS)' if lulus_uji_4 else 'GAGAL (FAIL)'}")

    print("\n" + "=" * 72)
    if status_semua_uji:
        print("KESIMPULAN VERIFIKASI: SEMUA 4 PENGUJIAN DINYATAKAN LULUS (VALID)")
    else:
        print("KESIMPULAN VERIFIKASI: TERDAPAT PENGUJIAN YANG PERLU DIPERIKSA ULANG")
    print("=" * 72)

if __name__ == "__main__":
    jalankan_verifikasi()