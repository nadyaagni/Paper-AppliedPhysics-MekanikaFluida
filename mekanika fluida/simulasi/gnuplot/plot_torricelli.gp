reset
set encoding utf8
set decimalsign ','

set terminal pngcairo enhanced color font "Arial,11" size 820,560 lw 1.6 background rgb "#ffffff"
set border 15 lw 1.0 lc rgb "#333333"
set tics in nomirror textcolor rgb "#222222"
set grid back lw 0.6 lt 1 lc rgb "#e0e0e0"

# ==============================================================================
# GRAFIK 1: Profil Penurunan Tinggi Permukaan Air h(t) (d = 5 mm)
# ==============================================================================
set output "grafik1_putih.png"
set title "Profil Penurunan Tinggi Permukaan Air h(t) (d = 5 mm)" font "Arial Bold,13" tc rgb "#111111"
set xlabel "Waktu, t (s)" tc rgb "#222222"
set ylabel "Tinggi Permukaan Air, h (cm)" tc rgb "#222222"
set xrange [0:1350]
set yrange [-0.5:36.5]
set xtics 0, 200, 1200
set ytics 0, 5, 35
set key top right box opaque lc rgb "#333333" tc rgb "#111111" samplen 3.0 spacing 1.2 font "Arial,10.5"

plot "data/profil_utama.dat" using 1:2 with lines lw 2.2 dt 2 lc rgb "#7f8c8d" title "Analitik Ideal (C_d = 1,0)", \
     "data/profil_utama.dat" using 1:3 with lines lw 2.6 lc rgb "#0059bf" title "Analitik Realistis (C_d = 0,60)", \
     "data/profil_utama.dat" every 17 using 1:4 with points pt 6 ps 1.0 lw 1.6 lc rgb "#d62728" title "Numerik Euler ({/Symbol D}t = 0,1 s)", \
     "data/profil_utama.dat" every 17 using 1:5 with points pt 4 ps 0.95 lw 1.6 lc rgb "#1a9933" title "Numerik RK4 ({/Symbol D}t = 0,1 s)"

# ==============================================================================
# GRAFIK 2: Penurunan Linear Kecepatan Semburan v(t) dan Debit Q(t)
# ==============================================================================
set output "grafik2_putih.png"
set title "Penurunan Linear Kecepatan Semburan v(t) dan Debit Q(t)" font "Arial Bold,13" tc rgb "#111111"
set xlabel "Waktu, t (s)" tc rgb "#222222"
set ylabel "Kecepatan Semburan, v (m/s)" tc rgb "#0059bf"
set y2label "Debit Aliran, Q (mL/s)" tc rgb "#d95f02"
set ytics 0, 0.5, 2.5 tc rgb "#0059bf" nomirror in
set y2tics 0, 5, 30 tc rgb "#d95f02" nomirror in
set xrange [0:1320]
set yrange [0:2.8]
set y2range [0:33]
set xtics 0, 200, 1200 tc rgb "#222222"
set key top right box opaque lc rgb "#333333" tc rgb "#111111" samplen 3.0 spacing 1.2 font "Arial,10.5"

plot "data/profil_utama.dat" using 1:6 axes x1y1 with lines lw 2.6 lc rgb "#0059bf" title "Kecepatan Semburan v(t)", \
     "data/profil_utama.dat" using 1:7 axes x1y2 with lines lw 2.6 dt 2 lc rgb "#d95f02" title "Debit Aktual Q(t)"

unset y2tics
unset y2label
set ytics autofreq tc rgb "#222222" nomirror in
set ylabel "Nilai" tc rgb "#222222"

# ==============================================================================
# GRAFIK 3: Konvergensi Galat Mutlak Metode Euler dan RK4 (Skala Log-Log)
# ==============================================================================
set output "grafik3_putih.png"
set title "Konvergensi Galat Mutlak Metode Euler dan RK4 (Skala Log-Log)" font "Arial Bold,13" tc rgb "#111111"
set logscale xy
set format xy "10^{%L}"
set xlabel "Langkah Waktu, {/Symbol D}t (s)" tc rgb "#222222"
set ylabel "Galat Mutlak pada t = 600 s (m)" tc rgb "#222222"
set xrange [0.05:2.0]
set yrange [1e-18:1e-2]
set xtics (1e-1, 1e0)
set ytics 1e-18, 100, 1e-2
set mxtics 10
set mytics 10
set grid xtics ytics mxtics mytics back lw 0.6 lt 1 lc rgb "#dcdcdc", lw 0.4 lt 0 lc rgb "#ececec"
set key bottom right box opaque lc rgb "#333333" tc rgb "#111111" samplen 3.0 spacing 1.2 font "Arial,10.5"

plot "data/konvergensi.dat" using 1:2 with linespoints pt 6 ps 1.0 lw 2.0 lc rgb "#d62728" title "Euler (Orde 1, slope = 1,00)", \
     "data/konvergensi.dat" using 1:3 with linespoints pt 4 ps 1.0 lw 2.0 lc rgb "#1a9933" title "RK4 (Orde 4, batas presisi mesin)"

unset logscale xy
set format xy "%g"
set xtics autofreq
set ytics autofreq
unset mxtics
unset mytics
set grid xtics ytics back lw 0.6 lt 1 lc rgb "#e0e0e0"

# ==============================================================================
# GRAFIK 4: Distribusi Waktu Pengosongan Simulasi Monte Carlo (N = 10.000)
# ==============================================================================
unset xrange
unset yrange
stats "data/monte_carlo.dat" using 1 nooutput
N_mc = STATS_records
mu_mc = STATS_mean
std_mc = STATS_stddev

set output "grafik4_putih.png"
set title "Distribusi Waktu Pengosongan Simulasi Monte Carlo (N = 10.000)" font "Arial Bold,13" tc rgb "#111111"
set xlabel "Waktu Pengosongan, t_{kosong} (s)" tc rgb "#222222"
set ylabel "Densitas Probabilitas ({/Symbol \264} 10^{-3})" tc rgb "#222222"
set xrange [1120:1480]
set yrange [0:8.5]
set xtics 1150, 50, 1450
set ytics 0, 1, 8
set key top right box opaque lc rgb "#333333" tc rgb "#111111" samplen 3.0 spacing 1.2 font "Arial,10.5"

binwidth = 14.0
bin(x, width) = width * floor(x / width) + width / 2.0
set boxwidth binwidth
set style fill solid 0.72 border lc rgb "#1a4db3"

z(x) = (x - mu_mc) / std_mc
gauss(x) = ((1.0 / (std_mc * sqrt(2.0 * pi))) * exp(-0.5 * z(x) * z(x))) * 1000.0

plot "data/monte_carlo.dat" using (bin($1, binwidth)):((1.0 / (N_mc * binwidth)) * 1000.0) smooth frequency with boxes lc rgb "#59a6f2" title "Histogram Monte Carlo (N = 10.000)", \
     gauss(x) with lines lw 2.6 lc rgb "#d62728" title sprintf("Kurva Normal ({/Symbol m} = %.1f s, {/Symbol s} = %.1f s)", mu_mc, std_mc)

unset output
print "Selesai! Keempat grafik latar putih bersih (grafik1_putih.png s.d. grafik4_putih.png) berhasil dibuat."