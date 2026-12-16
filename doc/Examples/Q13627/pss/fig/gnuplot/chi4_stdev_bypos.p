set xtic auto
set ytic auto
set title "Dihedral fluctuations by position"
set xr [1:353]
set yr [0:174.127]
set xlabel 'Alignment position'
set ylabel 'Standard deviation ({\260})'
set terminal png transparent enhanced size 800,600
set out './pss/fig/png/chi4_stdev_bypos.png'
plot './pss/dihedrals/dihestat.dat' u 1:16 not w lp lc rgb '#FF7F00' lw 2
reset
