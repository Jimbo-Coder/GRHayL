# Hybrid EOS: constant-sound-speed core

The hybrid (piecewise-polytrope + thermal) EOS can end in a **core with constant sound
speed** above a density `rho_core`, following Alford, Han & Prakash 2013
([arXiv:1302.4732](https://arxiv.org/abs/1302.4732)). This is how hybrid hadron-quark
EOSs such as ALF2cc are built.

## Equations

With `rho_c, P_c, h_c, e_c` the polytrope's values at `rho_core` (e = rho(1+eps) is the
total energy density) and `cs2 = dP/de`:

    P = P_c + cs2 (e - e_c)

Using the cold first law de/drho = h, this gives closed forms (`ghl_nrpyeos_hybrid.h`):

    h          = h_c (rho/rho_c)^cs2
    (1 + cs2) P = cs2 rho h + P_c - cs2 e_c
    dP/drho    = cs2 h
    rho h      = rho_c h_c (rho/rho_c)^(1+cs2)       (P -> rho inverse)

P and eps are continuous at `rho_core`. The thermal part is unchanged.
`ghl_hybrid_get_K_and_Gamma` returns the local power law (Gamma = dlnP/dlnrho = cs2 rho h/P,
K = P/rho^Gamma), so code written for polytropes (enthalpy and cs2, Noble con2prim,
HLL flux speeds) works without changes.

## Use

    ghl_initialize_hybrid_eos_functions_and_params(..., &eos);
    ghl_hybrid_set_core(rho_core, cs2_core, &eos);   // optional

In GRHayLib, set `GRHayLib::rho_core` (default 0 = no core) and `GRHayLib::cs2_core`
(default 1). `rho_core` must be at or above the last polytrope boundary, and `cs2_core`
in (0, 1].

**Limitation:** the hybrid entropy S = P/rho^(Gamma-1) assumes polytropes, so a core
can't be combined with `evolve_entropy`. GRHayLib stops at startup if you try. The
Palenzuela1D and Noble2D con2prim routines are fine.
