# Programs for "A binary stationary process that is rho-mixing and bilaterally deterministic"

All programs use only the Python 3 standard library (tested with Python 3.8) and run
single-threaded. Run each with `python3 -I <script>` from this directory; outputs are in `../data/`.

| script | paper | output | time |
|---|---|---|---|
| `check_identities.py` | Remarks 3.1 and 5.2: identities (G1)-(G4), F(Az)=F(z), S G1^{-1} = A^{-1}, translation-difference formula, parity facts, distinct affine maps for all words of length <= 14, the constants e = 4381/22500, e + 20 delta = 4531/22500 < 1/2, and c | `check_identities.txt` | ~1 s |
| `finite_level_norms.py 729 1000` | Remark 3.7: lower bounds for the norm of P^2 on centred functions of (Z/q)^2, q = 3,...,729 | `finite_level_norms.txt` | ~6 min (q=729 dominates; `python3 -I finite_level_norms.py 243 400` takes seconds) |
| `entropy_rate.py` | Remark 6.1: closed form of h_eps, quadrature cross-check, coefficient -4/15 | `entropy_rate.txt` | ~1 s |
| `check_quaternions.py 10` | Remark 7.2: reduction mod 5, the six projective lines, u and v, distinct products for all 88,572 words of length 1..10 | `check_quaternions.txt` | <1 s |

The finite-level norms are Rayleigh quotients of power iteration (seed 20261208) and are lower bounds;
they are not used in any proof.
