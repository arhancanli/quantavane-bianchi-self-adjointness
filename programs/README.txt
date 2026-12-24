Programs for "Essential self-adjointness of the Bianchi I evolution operator in loop quantum cosmology" (Arhan Canli, Quantavane), version 1.0

Python 3.9 or newer. Run everything inside this folder. The proofs are in the paper and do not depend on these programs.

1. ./run_and_check.sh python3 check_exact.py      about 2 seconds, standard library only
   Exact rational arithmetic. A: equation (3.35) of arXiv:0903.3397. B: equation (3.21) on R^3. C: the fibre formula. D: transfer matrices,
   trace formula, formula for Delta. E: Green function of cut matrices. A3, C2 and D2 are controls with a wrong formula.
2. ./control.sh                                   about 2 seconds
   Runs a copy of check_exact.py with a wrong coefficient. It must not pass.
3. python3 illustration.py                        about 1 second, needs numpy
   Numerical illustration, not a proof.
