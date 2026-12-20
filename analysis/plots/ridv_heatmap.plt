# Suppl. Fig. 12: E_A over the two grids around fit A. A and B: the t_imm x f_imm grid (immgrid,
# the grid of Fig. 4) against the unvaccinated (A) and the intradermal-BCG-vaccinated (B) targets.
# C: the t_imm x v_0 grid (v0grid, f_imm at fit A) against the vaccinated targets, on the colour
# scale of B, since both are errors against the same data (data/vaccinated_err.dat,
# data/vaccinated_v0_err.dat, collect.py vaccinated). Star = fit A; open circle = cell with the
# lowest error of its own panel. Log colour scale; colour bar in NCB steps (the cells keep the
# continuous palette).
load "common.gp"
load D."fit_values.gp"
load D."vaccinated.gp"
eval term(6, 2.4)
set output out("ridv_heatmap")
array FILE[3] = ["vaccinated_err.dat", "vaccinated_err.dat", "vaccinated_v0_err.dat"]
array EC[3] = [3, 4, 4]          # columns of the error files
array PT[3] = ["Unvaccinated (n=10)", "Intradermal BCG (n=5)", "Intradermal BCG (n=5)"]
array YLAB[3] = ["f_{imm}", "f_{imm}", "v_0 (day^{-1})"]
array YLO[3] = [0.07, 0.07, 0.16]; array YHI[3] = [1.03, 1.03, 1.74]
array YT0[3] = [0.2, 0.2, 0.4]; array YTD[3] = [0.2, 0.2, 0.4]
array DY[3] = [0.025, 0.025, 0.0417]       # half a cell of the vertical axis
array YFIT[3] = [FFIT, FFIT, V0F]
# colour scale: each panel on its own range, except C, which shares the range of B
array EM[3] = [EMIN_RUV, EMIN_RIDV, EMIN_RIDV]; array EX[3] = [EMAX_RUV, EMAX_RIDV, EMAX_RIDV]
array EMARK[3] = [EMIN_RUV, EMIN_RIDV, EMIN_RIDV_V0]     # the cell circled in each panel
DX = 0.5
NCB = 20      # colour bar drawn as NCB discrete (log) steps; the cells keep the continuous palette
set palette defined (0 "#0033AA", 1 "#3377FF", 2 "#99AAFF", 3 "#C4C4C4", 4 "#F09A5C", 5 "#FF4415", 6 "#BB0007")
set title font TFONT
set logscale cb
set xlabel "t_{imm} (days)"
set key off
unset grid
PLX = -0.3
PANW = 0.333
set multiplot
do for [k=1:3] {
    F = D.FILE[k]
    OX = (k - 1) * PANW
    set lmargin at screen OX + 0.068
    set rmargin at screen OX + 0.245
    set tmargin at screen 0.86
    set bmargin at screen 0.2
    unset colorbox
    set xrange [-1:46]; set yrange [YLO[k]:YHI[k]]; unset logscale y
    set xtics 0,10,40 out nomirror; set ytics YT0[k],YTD[k] out nomirror; unset y2tics
    set xlabel "t_{imm} (days)"; set ylabel YLAB[k] offset 1,0
    set title PT[k] font TFONT
    eval panel_label(PLAB[k])
    set cbrange [EM[k]:EX[k]]
    plot F u 1:2:(DX):(DY[k]):(column(EC[k])) w boxxyerror fs solid 1.0 noborder lc palette, \
         F u 1:(column(EC[k]) == EMARK[k] ? $2 : 1/0) w p pt 6 ps 2 lw 3 lc rgb "black", \
         "+" u (TFIT):(YFIT[k]) every ::0::0 w p pt 3 ps 2.6 lw 3 lc rgb "black"
    # colour bar: NCB log steps between the colour-axis limits of the panel
    CB0 = EM[k]; CB1 = EX[k]
    set lmargin at screen OX + 0.252
    set rmargin at screen OX + 0.264
    unset title; unset label 1; unset xlabel; unset ylabel; unset xtics; unset ytics
    set xrange [0:1]
    set logscale y; set logscale y2
    set yrange [CB0:CB1]; set y2range [CB0:CB1]
    set y2tics out nomirror (0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)
    lo(i) = CB0 * (CB1 / CB0) ** (i / NCB)
    plot sample [i=0:NCB-1:1] "+" u (0.5):(lo(i)):(0):(1):(lo(i)):(lo(i + 1)):(sqrt(lo(i) * lo(i + 1))) \
         w boxxyerror fs solid 1.0 noborder lc palette
    unset logscale y; unset logscale y2
}
unset multiplot
