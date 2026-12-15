reset
set encoding utf8
set decimalsign ','

set terminal pngcairo enhanced color font "Arial,11" size 820,560 lw 1.6 background rgb "#ffffff"
set border 15 lw 1.0 lc rgb "#333333"
set tics in nomirror textcolor rgb "#222222"
set grid back lw 0.6 lt 1 lc rgb "#e0e0e0"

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
print "Selesai! grafik4_putih.png berhasil dibuat."