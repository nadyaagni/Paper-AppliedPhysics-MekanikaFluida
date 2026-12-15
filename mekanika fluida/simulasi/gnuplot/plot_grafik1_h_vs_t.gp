reset
set encoding utf8
set decimalsign ','

set terminal pngcairo enhanced color font "Arial,11" size 820,560 lw 1.6 background rgb "#ffffff"
set border 15 lw 1.0 lc rgb "#333333"
set tics in nomirror textcolor rgb "#222222"
set grid back lw 0.6 lt 1 lc rgb "#e0e0e0"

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

unset output
print "Selesai! grafik1_putih.png berhasil dibuat."