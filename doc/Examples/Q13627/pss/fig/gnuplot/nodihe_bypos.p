set xtic auto
set ytic auto
set title "Dihedral fluctuations by position"
set xr [1:353]
set yr [0:174.127]
set xlabel 'Alignment position'
set ylabel 'Standard deviation ({\260})'
set terminal png enhanced size 800,600
set out './pss/fig/png/nodihe_bypos.png'
plot NaN not
reset
