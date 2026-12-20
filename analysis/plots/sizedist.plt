# Supplementary: distribution of the cluster main axis at six days of the fit-A optimum (run
# `sizedist`, 10^4 simulated animals), each bar coloured by the class the fixed classification
# gives it: below 1 mm undetected, 1 to 4.5 mm micronodule, above 4.5 mm consolidation. The
# initial foci cross both limits between days 8 and 10, which is the early rise of NM and NC;
# from day 10 on the smallest bin is refilled by new lesions. Summing the bars of a class
# returns NM and NC exactly (analysis/tables/sizedist.txt).
load "common.gp"
load D."sizedist_days.gp"      # SD_DAY, SD_NM, SD_NC
eval term(6, 3.6)
set output out("sizedist")

MICRO = 1.0
CONS = 4.5
XMAX = 8.0
YMAX = 12.0            # a taller bar (newly formed lesions, days 21 and 53) is marked with its value
C_SMALL = "#AFAFAF"     # bars below the micronodule limit
C_SMALLT = "#7A7A7A"    # the same class in text, darker to stay legible
cls(x) = (x < MICRO ? 0xafafaf : (x < CONS ? 0xd95319 : 0x0072bd))

set key off
unset grid
set boxwidth 0.25 absolute
set style fill solid 1.0 noborder
set xrange [0:XMAX]
set yrange [0:YMAX]
set xtics 0,2,8 out nomirror
set ytics 0,5,10 out nomirror
set multiplot
# 3 x 2 grid of panels (screen coordinates)
L0 = 0.085
PW = 0.277
PG = 0.035
array PTOP[2] = [0.93, 0.44]
PH = 0.30
do for [k=1:6] {
    col = (k - 1) % 3
    row = (k - 1) / 3 + 1
    set lmargin at screen L0 + col * (PW + PG)
    set rmargin at screen L0 + col * (PW + PG) + PW
    set tmargin at screen PTOP[row]
    set bmargin at screen PTOP[row] - PH
    set title sprintf("Day %d", SD_DAY[k]) font TFONT
    if (col == 0) { set ylabel "Clusters per animal" offset 0.6,0; set format y "%g" } \
    else { unset ylabel; set format y "" }
    set xlabel (row == 2 ? "Main axis (mm)" : "")
    set arrow 1 from first MICRO, 0 to first MICRO, YMAX nohead lw 1 dt 3 lc rgb "black"
    set arrow 2 from first CONS, 0 to first CONS, YMAX nohead lw 1.5 dt 2 lc rgb "black"
    set label 1 sprintf("NM = %.1f", SD_NM[k]) at graph 0.96, graph 0.90 right font ",11" tc rgb C_ORANGE
    set label 2 sprintf("NC = %.1f", SD_NC[k]) at graph 0.96, graph 0.80 right font ",11" tc rgb C_BLUE
    if (k == 1) { \
        set label 3 "below 1 mm" at graph 0.96, graph 0.62 right font ",10" tc rgb C_SMALLT; \
        set label 4 "micronodule" at graph 0.96, graph 0.52 right font ",10" tc rgb C_ORANGE; \
        set label 5 "consolidation" at graph 0.96, graph 0.42 right font ",10" tc rgb C_BLUE } \
    else { unset label 3; unset label 4; unset label 5 }
    if (SD_TOPY[k] > YMAX) { \
        set label 6 sprintf("%.1f", SD_TOPY[k]) at graph 0.13, graph 0.93 left \
            font ",10" tc rgb "black" } \
    else { unset label 6 }
    plot D."sizedist_days.dat" u 1:(column(k + 1)):(cls($1)) w boxes lc rgb variable
}
unset multiplot
unset output
