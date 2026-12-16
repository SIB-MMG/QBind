set xtic auto
set ytic auto
set title "Cartesian fluctuations by position"
set xr [1:353]
set yr [0:7.392]
set xlabel 'Alignment position'
set ylabel 'Standard deviation ({\305})'
set terminal png transparent enhanced size 800,600
set out './pss/fig/png/r_stdev_sc_bypos.png'
plot './pss/cartesian/cartstat.dat' u 1:4 not w lp lc rgb '#00FF00' lw 2
reset
