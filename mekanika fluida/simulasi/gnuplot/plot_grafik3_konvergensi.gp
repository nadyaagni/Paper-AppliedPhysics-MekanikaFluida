reset
set encoding utf8
set decimalsign ','

set terminal pngcairo enhanced color font "Arial,11" size 820,560 lw 1.6 background rgb "#ffffff"
set border 15 lw 1.0 lc rgb "#333333"
set tics in nomirror textcolor rgb "#222222"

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

unset output
print "Selesai! grafik3_putih.png berhasil dibuat."