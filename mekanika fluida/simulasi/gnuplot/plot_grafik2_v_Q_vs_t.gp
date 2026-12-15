reset
set encoding utf8
set decimalsign ','

set terminal pngcairo enhanced color font "Arial,11" size 820,560 lw 1.6 background rgb "#ffffff"
set border 15 lw 1.0 lc rgb "#333333"
set tics in nomirror textcolor rgb "#222222"
set grid back lw 0.6 lt 1 lc rgb "#e0e0e0"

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

unset output
print "Selesai! grafik2_putih.png berhasil dibuat."