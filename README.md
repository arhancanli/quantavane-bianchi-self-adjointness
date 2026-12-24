# Essential self-adjointness of the Bianchi I evolution operator in loop quantum cosmology

**Arhan Canli** (Quantavane). Preprint, version 1.0, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed. Not checked in Lean.

In loop quantum cosmology a homogeneous universe evolves by ∂²Ψ/∂T² = −ΘΨ, where Θ is a difference operator and the internal time T is a scalar field. If Θ is essentially self-adjoint, this evolution is unique. For the anisotropic Bianchi I model Ashtekar and Wilson-Ewing ([arXiv:0903.3397](https://arxiv.org/abs/0903.3397)) assumed it. Ashtekar and Singh ([arXiv:1108.0893](https://arxiv.org/abs/1108.0893)) listed the question as open.

## Results
Θ is the operator of arXiv:0903.3397, equation (3.35). It acts on functions of λ₁, λ₂ (the anisotropies) and v (proportional to the volume). For 0 ≤ ε ≤ 2 the sector ε contains the positive values v = ±ε + 4n.

- **Theorem 1.** With the discrete norm of that paper, Θ is essentially self-adjoint on finitely supported states in the sectors ε = 0 and ε = 2. For 0 < ε < 2 the printed operator is not symmetric at one link, between v = ε and v = 4 − ε, across v = 0. With any bounded Hermitian coupling at that link it is essentially self-adjoint too.
- **Theorem 2.** The same holds for the continuous scale-invariant measure on λ₁, λ₂. There every single fibre operator is essentially self-adjoint.
- **Theorem 3** (discrete norm, ε = 0 or 2). For every state, the probability of a volume larger than R, outside a fixed set of exceptional volumes with only X^o(1) members up to X, tends to zero as R grows, uniformly in internal time.
- **Theorem 4** (discrete norm, ε = 0 or 2). Almost every fibre operator has no absolutely continuous spectrum.

The idea: a Fourier transform in the anisotropies gives one-dimensional chains in v whose phases are χ(m), m = v/2, for a random multiplicative function χ. Most integers in a short interval have private prime factors, so most neighbouring phases are independent, and the products of the transfer matrices grow exponentially. So not all solutions of the difference equation are square-summable. For the continuous measure the fibre operator is, up to a bounded operator, 24 times the square of a symmetric operator with entries O(v).

## An earlier statement
Corichi and Karami ([arXiv:1307.7189](https://arxiv.org/abs/1307.7189), Section IV) stated that a general argument gives essential self-adjointness for Bianchi I, II and IX too. The argument uses only that the matrix is Hermitian and has finitely many entries in each row. These two properties are not sufficient. The flat isotropic model with a positive cosmological constant below a critical value has both, and it is not essentially self-adjoint (Kamiński and Pawłowski, [arXiv:0912.0162](https://arxiv.org/abs/0912.0162)). So a proof was still needed. We know of no earlier complete proof for the operator of arXiv:0903.3397. Details are in Section 1.2 of the paper.

## What is not covered
- Bianchi II and Bianchi IX.
- Other factor orderings of the Bianchi I operator, unless they differ by a bounded symmetric operator.
- The sectors 0 < ε < 2 without a Hermitian choice at the link across v = 0.
- A Hilbert space that also integrates over the sectors ε. Theorem 2 is about one sector at a time.
- Theorem 3 does not decide whether the weight of a state stays at bounded volumes or escapes through the rare exceptional volumes. Whether it holds without them is an open question.
- Theorem 4 says nothing about the spectrum of Θ on the whole space.

## What a reader should check
The proofs are by hand and are given in full. The parts to read with most care are Lemma 4 (independent phases), Lemmas 5 to 7 (one random link), and for Theorems 3 and 4 the two bounds in Section 8.3.

## Programs
No theorem depends on the programs.

| File | What it does |
|---|---|
| `programs/check_exact.py` | exact rational arithmetic, about two seconds, standard library only: the printed operator, its symmetry and the exceptional link, the fibre formula, the transfer matrices, the trace formula and the Green function, on finitely many cases, with three controls |
| `programs/control.sh` | runs a copy of this program with a wrong coefficient, which must not pass |
| `programs/illustration.py` | numerical illustration, not a proof: growth of products of transfer matrices (needs `numpy`) |
| `programs/run_and_check.sh` | runs a program and fails unless its one RESULT line says that all checks passed |

    cd programs
    ./run_and_check.sh python3 check_exact.py
    ./control.sh
    python3 illustration.py

The workflow `.github/workflows/checks.yml` runs the same commands.

## Use of artificial intelligence
Artificial intelligence was used for assistance. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
