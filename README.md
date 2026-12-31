# Experimental Validation of the Offline and Online Phases of Our Attack on IASTA-4/5
This repository contains two C programs for the experimental validation of the offline and online phases of the IASTA-4/5 attack model on a scaled-down instance of the IASTA-4/5 family.

### `offline_validate.c` — nonce-search experiment

The offline program searches nonce values until the nonce-derived final affine-layer matrix matches a selected target matrix. It records the number of nonce/XOF evaluations required for each successful trial and compares the observed search cost with the theoretical estimate used by the model.

### `online_validate.c` — online rank experiment

The online program constructs the coefficient matrix `W` for the double-stripping attack online-phase linearized system over the finite field `F_65537`. It computes the rank of `W` for each sampled instance and checks whether it reaches the claimed value

`N_M^Ext = C(4n - 2, 2) - 1`.

It tests whether the sampled coefficient matrices have the claimed full rank, which supports uniqueness for the represented linearized system.

## 2. Requirements

- GCC or another C compiler with C11-compatible support.
- OpenMP support.
- Standard C math library.

The programs use finite-field arithmetic modulo `65537`. The online program supports `n = 2, 4, 8`. The offline program accepts power-of-two dimensions from `2` through `64`, subject to its internal limits.

## 3. Compile

Compile the offline program:

```bash
gcc -O3 -march=native -fopenmp offline_validate.c -o offline_validate -lm
```

Compile the online extended program:

```bash
gcc -O3 -march=native -fopenmp online_validate.c -o online_validate -lm
```

If the executable must run on different CPU models, remove `-march=native` and compile for the intended target platform.

## 4. Run

Both programs use the command-line format:

```text
program [n] [nruns] [seed]
```

- `n`: ring dimension (allowed values depend on the program).
- `nruns`: number of experimental trials.
- `seed`: seed used to generate deterministic pseudo-random trial starting points.

Example: run 1,000 trials with `n = 8` and seed `1`:

```bash
./offline_validate 8 1000 1
./online_validate 8 1000 1
```

