# Analytic 2PN N-body Acceleration

A standalone C11 library for instantaneous point-mass acceleration in harmonic
coordinates through conservative 2PN order. The public interface is
`acceleration_2PN()`. The model applies to nonspinning point masses in the
weak-field, slow-motion regime.

The closed terms follow
[*2PN point-mass N-body equations of motion in harmonic gauge: A computable formulation*](https://doi.org/10.1103/y8nj-tmz3)
(Paper I). The analytic kernels follow
[*Fully Analytic 2PN Metric and Equations of Motion for Point-Mass N-Body Systems in Harmonic Coordinates*](https://doi.org/10.48550/arXiv.2612.16234)
(Paper II).

## Build

Run `make` with GNU Make and a C11 compiler. On Windows with native MinGW,
run `mingw32-make`. The build produces `build/libanalytic_2pn.a`.

Add `include/` to your compiler's header search path and link the static library
and the system math library (`-lm`).
Compile without `-ffast-math`, `-Ofast`, or `-ffinite-math-only`.

## Interface

Include [acceleration_2PN.h](include/acceleration_2PN.h) and call
`acceleration_2PN(n, mode, x, v, m, G, c, a)` from your C or C++ program.
Use `acceleration_2pn_real` (`long double`) for `x`, `v`, `m`, `G`, `c`, and `a`.

| Argument | Meaning |
|---|---|
| `n` | Number of bodies, at least 2 |
| `mode` | Acceleration to return (see table below) |
| `x`, `v` | Positions and velocities in harmonic coordinates, each with `3*n` elements |
| `m` | Positive body masses, with `n` elements |
| `G`, `c` | Positive gravitational constant and speed of light |
| `a` | Caller-allocated output array with `3*n` elements |

The three Cartesian components of body `i` occupy indices `3*i` through
`3*i+2` in `x`, `v`, and `a`. The mass of that body is `m[i]`.
Use a consistent unit system and finite inputs. Positions must be distinct,
and the output array must be separate from the input arrays. Supply every
argument in all modes.

| `mode` | Acceleration |
|:---:|---|
| `0` | Total through 2PN, `a_N + a_1PN/c^2 + a_2PN/c^4` |
| `1` | Total through 1PN, `a_N + a_1PN/c^2` |
| `2` | Newtonian, `a_N` |
| `3` | 1PN correction, `a_1PN/c^2` |
| `4` | 2PN correction, `a_2PN/c^4` |

The function writes `a` only on `ACCELERATION_2PN_OK`. It returns
`ACCELERATION_2PN_INVALID_ARGUMENT` for invalid input,
`ACCELERATION_2PN_OUT_OF_MEMORY` if allocation fails, or
`ACCELERATION_2PN_RANGE_ERROR` if the calculation encounters a numerical
range error, including overflow or underflow in an intermediate result.

## Numerical accuracy

All calculations use `long double`, whose precision depends on the compiler and platform. Users requiring higher precision may adapt the floating-point type and corresponding mathematical functions.

Numerical tests show good accuracy for well-conditioned configurations. However, extreme ratios of interbody separations may cause floating-point cancellation and loss of numerical accuracy.

A return value of `ACCELERATION_2PN_OK` indicates successful completion, not a guarantee of a specified numerical accuracy.

## License

Distributed under the MIT License. See [LICENSE](LICENSE).
