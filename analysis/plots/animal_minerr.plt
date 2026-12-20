# Supplementary: progress of the ten searches of the per-animal fits, one line per animal: the
# lowest error found so far over the whole budget, the global DIRECT search followed by the five
# local searches. Points: the refined optimum of each animal, at the end of its line.
# Logarithmic error axis: the ten optima span more than one decade.
load "common.gp"
eval term(6, 4.4)
set output out("animal_minerr")
NAMES = system("cat ".D."animal_fit_names.txt")
array AC[10] = ["#0072bd", "#d95319", "#edb120", "#7e2f8e", "#77ac30", "#4dbeee", "#a2142f", \
                "#999999", "#000080", "#007F7F"]
C(i) = D."minerr/fitA_".word(NAMES, i)."_chain.dat"
RF(i) = D."minerr/fitA_".word(NAMES, i)."_refined.dat"
XGLOB = 5030           # end of the global searches (5003 to 5059 evaluations)
XMAX = 7900

set multiplot
# legend strip at the top, so no curve overlaps it
set origin 0, 0.86
set size 1, 0.14
set xrange [0:1]
set yrange [0:1]
unset xtics; unset ytics; unset border
set key at screen 0.5, 0.97 center horizontal maxcols 5 box font ",11" samplen 2 spacing 1.2
plot for [i=1:10] NaN w l lw 4 lc rgb AC[i] title word(NAMES, i)
unset key
set border

set origin 0, 0
set size 1, 0.86
set grid xtics ytics lc rgb "#cccccc" lw 1
set logscale y
set yrange [0.15:12]
set ytics ("0.2" 0.2, "0.5" 0.5, "1" 1, "2" 2, "5" 5, "10" 10)
set xrange [0:XMAX]
set xtics 1000
set xlabel "Function evaluations"
set ylabel "Minimum error (unitless)" offset 1,0
set arrow 1 from XGLOB, graph 0 to XGLOB, graph 1 nohead dt 2 lw 2 lc rgb "#444444"
set label 1 "global" at XGLOB - 120, graph 0.95 right font ",11" tc rgb "#444444"
set label 2 "local searches" at XGLOB + 120, graph 0.95 left font ",11" tc rgb "#444444"
plot for [i=1:10] C(i) u 1:3 w l lw 4 lc rgb AC[i] notitle, \
     for [i=1:10] RF(i) u (XMAX - 150):1 w p pt 7 ps 1.2 lc rgb AC[i] notitle
unset multiplot
