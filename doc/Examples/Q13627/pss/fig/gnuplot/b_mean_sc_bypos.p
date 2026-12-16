set xtic auto
set ytic auto
set title "Cartesian fluctuations by position"
set xr [1:353]
set yr [0:7.392]
set xlabel 'Alignment position'
set ylabel 'Standard deviation ({\305})'
set terminal png transparent enhanced size 800,600
set out './pss/fig/png/b_mean_sc_bypos.png'
plot './pss/cartesian/cartstat.dat' u 1:6 not w lp lc rgb '#FF00FF' lw 2
reset
