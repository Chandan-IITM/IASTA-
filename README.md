OFFLINE-PHASE VALIDATION for Iasta-4/5 (matrix family iasta4, r = 3 Theta-transforms)
 *
 *  Goal: validate ONE claim of the paper's offline phase (Subsec. 3.1 / 3.3.1):
 *
 *      A target final-affine-layer matrix  M_d  taken from the FAVOURABLE set
 *      (its Theta-part consists of r DISTINCT Theta-transformations) is induced by
 *      a random nonce with probability
 *
 *          Pr[M_d] = 2^{-tau_eff},     2^{tau_eff} = (9^r / r!) * |R^{(r-1)}|,
 *
 *      so the expected number of XOF evaluations to find ONE weak nonce is 2^{tau_eff},
 *      and to find the N_E = N_M nonces the online phase needs, N_E * 2^{tau_eff}.
 *
 *  Experiment: NRUNS independent runs.  Each run samples nonces from a random start,
 *  derives the round-d matrix M_{d,nc} from the toy XOF, and counts XOF evaluations until
 *  M_{d,nc} == M_d (one weak nonce).  We average the NRUNS counts and compare with 2^{tau_eff}.
 *
 *  Representation (as in the paper): every factor P_Theta and R is a 2x2 matrix over the
 *  ring R_p = F_p[X]/(X^n + 1) of the symmetric form [[a, b], [b, a]].  Such matrices are
 *  closed under multiplication, so the whole product M_{d,nc} is again [[a, b], [b, a]] and
 *  is stored as just its two ring elements (a, b).  Two matrices are equal iff (a, b) match.
 *
