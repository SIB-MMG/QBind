set xtic auto
set ytic auto
set title "Cartesian fluctuations by position"
set xr [1:353]
set yr [0:7.392]
set xlabel 'Alignment position'
set ylabel 'Standard deviation ({\305})'
set terminal png enhanced size 800,600
set out './pss/fig/png/nocart_bypos.png'
plot NaN not
reset
