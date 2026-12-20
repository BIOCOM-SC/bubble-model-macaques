# Suppl. Fig. 13: best fits to the intradermal-BCG-vaccinated macaques (data/exp_ridv.dat) under the
# five hypotheses about how the vaccine acts, the other parameters at fit A: the lowest-E_A cells of
# the t_imm x f_imm grid (immgrid; only f_imm, only t_imm, or both free) and of the t_imm x v_0 grid
# (v0grid; only v_0, or t_imm and v_0 free), from data/vaccinated.gp (collect.py vaccinated).
# Same layout and style as Fig. 2 (panels6.gp).
load "common.gp"
load D."vaccinated.gp"
eval term(6, 4.7)
set output out("ridv_fits")
NMOD = 5
array MF[5]  = [RIDV_F_FILE, RIDV_T_FILE, RIDV_B_FILE, RIDV_V_FILE, RIDV_TV_FILE]
array MT[5]  = [sprintf("f_{imm} only (t=%g, f=%.2f)", RIDV_F_T, RIDV_F_F), \
                sprintf("t_{imm} only (t=%g)", RIDV_T_T), \
                sprintf("t_{imm} + f_{imm} (t=%g, f=%.2f)", RIDV_B_T, RIDV_B_F), \
                sprintf("v_0 only (t=%g, v_0=%.2f)", RIDV_V_T, RIDV_V_V), \
                sprintf("t_{imm} + v_0 (t=%g, v_0=%.2f)", RIDV_TV_T, RIDV_TV_V)]
array MC[5]  = [C_GREEN, C_ORANGE, C_BLUE, C_PURPLE, C_RED]
array MDT[5] = [1, 1, 1, 1, 1]
array MB[5]  = [0, 0, 1, 0, 1]
KEYFIRST = 1
KEYBELOW = 1
KEYTITLE = ""
DATAT = "Intradermal BCG (n=5)"
EXPF = "exp_ridv.dat"
load "panels6.gp"
