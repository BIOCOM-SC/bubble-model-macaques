# 2 x 3 panels (NC, NM, VFC / NMD, NMI, MAC): model curves (mean, ± SD error bars every SKIPEB
# days) and data.
# Set before `load "panels6.gp"` (after common.gp and the terminal/output):
#   NMOD                      number of model curves
#   array MF[NMOD]            curve files (relative to D)
#   array MT[NMOD]            legend titles
#   array MC[NMOD]            colours
#   array MDT[NMOD]           dashtypes (1 = solid)
#   array MB[NMOD]            1 = draw ± SD error bars, 0 = mean only
#   optional: SHOWDATA (0/1), array YMAX[6], EXPF (data file in D, default exp.dat),
#             KEYBELOW (0/1): legend in one strip under the panels instead of inside the first one

if (!exists("SHOWDATA")) { SHOWDATA = 1 }
if (!exists("EXPF")) { EXPF = "exp.dat" }
if (!exists("YMAX")) { array YMAX[6]; do for [k=1:6] { YMAX[k] = PYMAX[k] } }
if (!exists("KEYFIRST")) { KEYFIRST = 0 }   # 1 = legend only in the first panel
if (!exists("KEYTITLE")) { KEYTITLE = "" }  # optional legend title
if (!exists("KEYBELOW")) { KEYBELOW = 0 }   # 1 = legend under the panels (needs a taller terminal)

set title font TFONT
set key top left Left reverse
set style line 1 lw 3 lc 7 pt 0     # data error bars (black)
if (KEYBELOW) { set multiplot layout 2,3 columns rowsfirst margins screen 0.07,0.99,0.26,0.955 spacing screen 0.085,0.12 } \
else { set multiplot layout 2,3 columns rowsfirst }
set grid lc rgb "gray" lw 1
set xrange [0:80]
set xlabel XLAB
do for [k=1:6] {
    c = PCOL[k]
    set title PTITLE[k]
    set ylabel PYLAB[k] offset 1,0
    set yrange [0:YMAX[k]]
    eval panel_label(PLAB[k])
    if (KEYBELOW || (KEYFIRST && k > 1)) { unset key } \
    else { set key top left Left reverse title KEYTITLE left }
    plot for [j=1:NMOD] D.MF[j] u 1:c w l lw 4 lc rgb MC[j] dt MDT[j] title MT[j], \
         for [j=1:NMOD] D.MF[j] every SKIPEB u 1:(MB[j] ? column(c) : NaN):(column(c+1)) \
             w errorbars lw 2 lt -1 pt 0 lc rgb MC[j] notitle, \
         D.EXPF u 1:(SHOWDATA ? column(c) : NaN):(column(c+1)) w p pt 5 lc -1 title DATAT, \
         D.EXPF u 1:(SHOWDATA ? column(c) : NaN):(column(c+1)) w errorbars ls 1 notitle
}
# legend strip under the panels: a region without axes, so that the key wraps into columns
if (KEYBELOW) {
    set lmargin at screen 0.07; set rmargin at screen 0.99
    set tmargin at screen 0.19; set bmargin at screen 0.015
    unset border; unset tics; unset xlabel; unset ylabel; unset title; unset label 1; unset grid
    set xrange [0:1]; set yrange [0:1]
    set key center center horizontal maxcols 3 samplen 3 spacing 1.5 Left reverse title KEYTITLE left
    plot for [j=1:NMOD] NaN w l lw 4 lc rgb MC[j] dt MDT[j] title MT[j], \
         NaN w p pt 5 lc -1 title DATAT
}
unset multiplot
