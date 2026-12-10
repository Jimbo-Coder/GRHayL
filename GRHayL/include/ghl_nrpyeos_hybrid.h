#ifndef NRPYEOS_HYBRID_H_
#define NRPYEOS_HYBRID_H_

#include "ghl.h"

#ifdef __cplusplus
extern "C" {
#endif

int NRPyEOS_find_polytropic_index(
      const ghl_eos_parameters *restrict eos,
      const double rho_in);

int NRPyEOS_find_polytropic_index_from_P(
      const ghl_eos_parameters *restrict eos,
      const double P_in);

void NRPyEOS_get_K_and_Gamma(
      const ghl_eos_parameters *restrict eos,
      const double rho_in,
      double *restrict K,
      double *restrict Gamma);

void NRPyEOS_set_K_ppoly_and_eps_integ_consts(
      ghl_eos_parameters *restrict eos);

void NRPyEOS_compute_P_cold(
      const ghl_eos_parameters *restrict eos,
      const double rho_in,
      double *restrict P_cold_ptr);

void NRPyEOS_compute_P_cold_and_eps_cold(
      const ghl_eos_parameters *restrict eos,
      const double rho_in,
      double *restrict P_cold_ptr,
      double *restrict eps_cold_ptr);

double NRPyEOS_hybrid_compute_rho_cold_from_P_cold(
      const ghl_eos_parameters *restrict eos,
      const double P_in);

double NRPyEOS_hybrid_compute_epsilon(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double P);

double NRPyEOS_compute_entropy_function(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double P);

void NRPyEOS_initialize_hybrid_functions();

bool NRPyEOS_hybrid_enforce_bounds__rho(const ghl_eos_parameters *restrict eos, double *restrict rho);

ghl_error_codes_t NRPyEOS_hybrid_compute_enthalpy_and_cs2(
      const ghl_eos_parameters *restrict eos,
      ghl_primitive_quantities *restrict prims,
      double *restrict enthalpy_ptr,
      double *restrict cs2_ptr);

/* Constant-sound-speed core (Alford, Han & Prakash 2013, arXiv:1302.4732) above
 * rho_c = eos->rho_core, joined to the polytrope's P_c, h_c, e_c there:
 *   P = P_c + cs2 (e - e_c),  e = rho h - P.
 * With the cold first law de/drho = h:
 *   h = h_c (rho/rho_c)^cs2,  (1 + cs2) P = cs2 rho h + P_c - cs2 e_c,  dP/drho = cs2 h.
 */
static inline bool ghl_hybrid_in_core(const ghl_eos_parameters *restrict eos, const double rho) {
  return eos->rho_core > 0 && rho >= eos->rho_core;
}

static inline double ghl_hybrid_core_h(const ghl_eos_parameters *restrict eos, const double rho) {
  return eos->h_core*pow(rho/eos->rho_core, eos->cs2_core);
}

static inline double ghl_hybrid_core_P(const ghl_eos_parameters *restrict eos, const double rho) {
  const double cs2 = eos->cs2_core;
  return (cs2*rho*ghl_hybrid_core_h(eos, rho) + eos->P_core - cs2*eos->e_core)/(1.0 + cs2);
}

// Inverse of ghl_hybrid_core_P, using rho h = rho_c h_c (rho/rho_c)^(1 + cs2)
static inline double ghl_hybrid_core_rho_from_P(const ghl_eos_parameters *restrict eos, const double P) {
  const double cs2 = eos->cs2_core;
  const double rho_h = ((1.0 + cs2)*P - eos->P_core + cs2*eos->e_core)/cs2;
  return eos->rho_core*pow(rho_h/(eos->rho_core*eos->h_core), 1.0/(1.0 + cs2));
}

#ifdef __cplusplus
}
#endif

#endif // NRPYEOS_HYBRID_H_
