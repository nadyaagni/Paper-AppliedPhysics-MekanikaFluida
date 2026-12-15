reset
set encoding utf8
system("if not exist figures mkdir figures")
set terminal pdfcairo enhanced color font "Times New Roman,12" size 6.5,4.2 rounded lw 1.5
set border 3 lw 1.2
set tics nomirror out
set grid back lw 0.6 lt 0 lc rgb "#b0b0b0"

set output "figures/h_vs_t.pdf"
set title "Profil Penurunan Tinggi Permukaan Air h(t) (d = 5 mm)" font ",13"
set xlabel "Waktu, t (s)"
set ylabel "Tinggi Permukaan Air, h (cm)"
set xrange [0:1350]
set yrange [0:37]
set key top right box opaque width 1
plot "data/profil_utama.dat" using 1:2 with lines lw 2.2 dt 2 lc rgb "#7f8c8d" title "Analitik Ideal (C_d = 1,0)", "data/profil_utama.dat" using 1:3 with lines lw 2.5 lc rgb "#1f77b4" title "Analitik Realistis (C_d = 0,60)", "data/profil_utama.dat" every 10 using 1:4 with points pt 6 ps 0.9 lw 1.4 lc rgb "#d62728" title "Numerik Euler ({/Symbol D}t = 0,1 s)", "data/profil_utama.dat" every 10 using 1:5 with points pt 4 ps 0.8 lw 1.4 lc rgb "#2ca02c" title "Numerik RK4 ({/Symbol D}t = 0,1 s)"

set output "figures/v_Q_vs_t.pdf"
set title "Dinamika Kecepatan Semburan v(t) dan Debit Aliran Q(t)" font ",13"
set xlabel "Waktu, t (s)"
set ylabel "Kecepatan Semburan, v (m/s)" tc rgb "#1f77b4"
set y2label "Debit Aliran, Q (mL/s)" tc rgb "#d95f02"
set border 11 lw 1.2
set y2tics nomirror out
set xrange [0:1350]
set yrange [0:2.8]
set y2range [0:33]
set key top right box opaque
plot "data/profil_utama.dat" using 1:6 axes x1y1 with lines lw 2.5 lc rgb "#1f77b4" title "Kecepatan Semburan v(t)", "data/profil_utama.dat" using 1:7 axes x1y2 with lines lw 2.5 dt 2 lc rgb "#d95f02" title "Debit Aktual Q(t)"

unset y2tics
unset y2label
set border 3 lw 1.2
set ylabel "Nilai" tc rgb "#000000"

set output "figures/galat_loglog.pdf"
set title "Konvergensi Galat Mutlak Metode Euler dan RK4 pada t = 600 s" font ",13"
set logscale xy
set format xy "10^{%L}"
set xlabel "Langkah Waktu, {/Symbol D}t (s)"
set ylabel "Galat Mutlak |h_{num} - h_{eksak}| (m)"
set xrange [0.03:3.0]
set yrange [1e-18:1e-3]
set key bottom right box opaque

f_euler(x) = a1 * x + b1
fit f_euler(x) "data/konvergensi.dat" using (log10($1)):(log10($2)) via a1, b1
f_rk4(x) = a4 * x + b4
fit [log10(0.4):log10(2.5)] f_rk4(x) "data/konvergensi.dat" using (log10($1)):(log10($3)) via a4, b4

plot "data/konvergensi.dat" using 1:2 with points pt 7 ps 1.2 lc rgb "#d62728" title "Data Galat Euler", 10(f_euler(log10(x))) with lines lw 1.8 dt 2 lc rgb "#d62728" title sprintf("Fit Euler (Orde = %.2f)", a1), "data/konvergensi.dat" using 1:3 with points pt 5 ps 1.1 lc rgb "#2ca02c" title "Data Galat RK4", [0.4:2.2] 10(f_rk4(log10(x))) with lines lw 1.8 dt 2 lc rgb "#2ca02c" title sprintf("Fit RK4 (Orde = %.2f)", a4)

unset logscale xy
set format xy "%g"
unset xrange
unset yrange

set output "figures/mc_histogram.pdf"
set title "Distribusi Ketidakpastian Waktu Pengosongan (Monte Carlo, N = 10.000)" font ",13"
set xlabel "Waktu Pengosongan Total, t_{kosong} (s)"
set ylabel "Densitas Probabilitas"
set xrange [1100:1500]
set yrange [0:0.009]
set key top right box opaque

stats "data/monte_carlo.dat" using 1 nooutput
N_sampel = STATS_records
mu = STATS_mean
sigma = STATS_stddev

binwidth = 14.0
bin(x, width) = width * floor(x / width) + width / 2.0
set boxwidth binwidth * 0.9
set style fill solid 0.55 border lc rgb "#1f77b4"

gauss(x) = (1.0 / (sigma * sqrt(2.0 * pi))) * exp(-0.5 * ((x - mu) / sigma)2)

set label 1 sprintf("Rata-rata ({/Symbol m}) = %.2f s\nSimpangan Baku ({/Symbol s}) = %.2f s\nKetidakpastian Relatif = %.2f%%", mu, sigma, (sigma/mu)*100.0) at graph 0.04, 0.88 font ",10" front

plot "data/monte_carlo.dat" using (bin($1, binwidth)):(1.0 / (N_sampel * binwidth)) smooth frequency with boxes lc rgb "#3498db" title "Histogram Simulasi Monte Carlo", gauss(x) with lines lw 2.5 lc rgb "#d62728" title sprintf("Kurva Normal N(%.1f; %.1f^2)", mu, sigma)

unset label 1
unset output
print "Selesai! Semua grafik PDF berhasil disimpan di folder figures/."