# Supplementary, alternative layout of animal_fits.plt: one row per animal, one column per output
# entering the error functions. Blue: mean over 10^4 simulations at that animal's optimum; black
# squares: that animal's three CT measurements. Common scale down each column, on both pages, so
# the animals can be compared. Two pages of five animals: animal_fits_grid_a, _b.
load "common.gp"
NAMES = system("cat ".D."animal_fit_names.txt")
array YM[5] = [30, 160, 0.15, 120, 100]
array YT[5] = [10, 50, 0.05, 40, 40]
F(i) = D."curves/animal_fits/".word(NAMES, i).".dat"
NROW = 5                                             # animals per page
L = 0.065; R = 0.995; B = 0.06; T = 0.94           # drawing area
W = (R - L) / 5.0; H = (T - B) / NROW
PAD = 0.036

set grid xtics ytics lc rgb "#cccccc" lw 1
set xrange [0:80]
unset key
do for [page=1:2] {
    eval term(6.9, 7.1)
    set output out(page == 1 ? "animal_fits_grid_a" : "animal_fits_grid_b")
    set multiplot
    do for [row=1:NROW] {
        i = (page - 1) * NROW + row
        do for [k=1:5] {
            c = PCOL[k]
            set lmargin at screen L + (k - 1) * W + PAD
            set rmargin at screen L + k * W
            set tmargin at screen T - (row - 1) * H - PAD
            set bmargin at screen T - row * H
            set yrange [0:YM[k]]
            set ytics YT[k] font ",10" offset 0.3,0
            if (row == NROW) { set xtics (0, 21, 53, 77) font ",10"; set xlabel XLAB font ",11" offset 0,0.7 } \
            else { unset xtics; unset xlabel }
            if (row == 1) { set title PTITLE[k] font "Helvetica Bold,11" offset 0,0.25 } else { unset title }
            if (k == 1) { set label 1 word(NAMES, i) at screen 0.048, screen T - (row - 0.5) * H \
                          center rotate by 90 font "Helvetica Bold,12" } else { unset label 1 }
            plot F(i) u 1:c w l lw 4 lc rgb C_BLUE, \
                 D."per_animal.dat" index (i-1) u 1:c w p pt 5 ps 0.9 lc -1
        }
    }
    unset multiplot
}
