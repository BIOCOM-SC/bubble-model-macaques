# Fig. 1D: one simulated animal (seed 16) at the fit-A optimum, on the days of the three CT scans
# (21, 53, 77). One panel per day (2 x 2 in), lung_lesions_day<N>.pdf; Fig. 1 places the three
# side by side. Data: ../data/lesions_day<N>/seed16.txt, from
#   mpirun -n 1 bubble-model -noplot -dlobe -N 1 -seed 16 -snapshot <N>   (params: fit-A optimum)
# PDF (cairo) instead of EPS: the lobes are drawn with transparency.
# Another snapshot: gnuplot -e "F='file'; OUTF='out.pdf'" lung_lesions.plt
load "common.gp"
set terminal pdfcairo enhanced font "Helvetica,12" size 2,2
# F, OUTF: space-separated lists of input files and of the PDFs written from them
if (!exists("F")) {
    F = ""; OUTF = ""
    do for [day in "21 53 77"] {
        F = F.D."lesions_day".day."/seed16.txt "
        OUTF = OUTF.O."lung_lesions_day".day.".pdf "
    }
}
LOBES = "../../lung/macaque/lobes/"
# colours of L1 ... L7 as in Fig. 1
array LCOL[7] = ["#90ff70", "#ff7000", "#ffee00", "#0fffee", "#0090ff", "#000090", "#000fff"]

unset tics; unset border; unset key; unset colorbox
set xyplane relative 0
set xrange [-80:85]; set yrange [-105:65]; set zrange [-120:90]
set view 60, 30, 2.8
set pm3d depthorder
set urange [-pi/2:pi/2]        # latitude
set vrange [0:2*pi]            # longitude
set samples 40; set isosamples 20

do for [k=1:words(F)] {
    FK = word(F, k)
    set output word(OUTF, k)
    # lesions -> arrays R, X, Y, Z (stats needs parametric mode off)
    unset parametric
    stats FK using 1 nooutput
    NLES = STATS_records
    array R[NLES]; array X[NLES]; array Y[NLES]; array Z[NLES]
    stats FK using (i = int($0) + 1, R[i] = $1, X[i] = $2, Y[i] = $3, Z[i] = $4) nooutput
    set parametric
    splot for [j=1:7] LOBES.sprintf("L%d.txt", j) skip 1 with polygons \
              fs transparent solid 0.15 noborder fc rgb LCOL[j], \
          for [i=1:NLES] X[i] + R[i]*cos(u)*cos(v), Y[i] + R[i]*cos(u)*sin(v), Z[i] + R[i]*sin(u) \
              with polygons fs solid noborder fc "black"
}
unset output
