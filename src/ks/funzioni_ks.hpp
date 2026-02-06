#pragma once
#include <vector>
#include <cmath>
#include "parametri.hpp"

const double HBAR2_2M_KS = 0.5;  // hbar^2 / (2m) in unità atomiche

// ============================================================
// POTENZIALI
// ============================================================

// Potenziale esterno: campo elettrico + buca di potenziale
double v_ext(double z, double E_field, double z_start, double z_end, double V0);

// Potenziale di Coulomb (eq. 3.21 Galletti)
// V_Coul(z) = -2*pi * K_coul * integral[(n(z') - n_bg(z')) * |z - z'|] dz'
void calcola_potenziale_coulomb(const std::vector<double>& mesh,
                                 const Parameters& par,
                                 const std::vector<double>& pesi,
                                 const std::vector<double>& n,
                                 const std::vector<double>& n_bg,
                                 std::vector<double>& V_coul);

// Potenziale di scambio-correlazione LDA (Perdew-Zunger)
double v_xc(double n_val);

// Energia di scambio-correlazione per particella
double eps_xc(double n_val);

// ============================================================
// COSTRUZIONE MATRICI
// ============================================================

// Matrice cinetica tridiagonale: T = -hbar^2/(2m) * d^2/dz^2
void costruisci_matrice_cinetica(const std::vector<double>& mesh,
                                  std::vector<double>& T_diag,
                                  std::vector<double>& T_offdiag);

// Hamiltoniana KS: H = T + V_eff
void costruisci_hamiltoniana_KS(const std::vector<double>& T_diag,
                                 const std::vector<double>& T_offdiag,
                                 const std::vector<double>& V_eff,
                                 std::vector<double>& H_diag,
                                 std::vector<double>& H_offdiag);

// ============================================================
// DIAGONALIZZAZIONE
// ============================================================

// Diagonalizza matrice tridiagonale simmetrica
// Usa LAPACK dstev
void diagonalizza_tridiagonale(std::vector<double>& diag,
                                std::vector<double>& offdiag,
                                std::vector<double>& autovalori,
                                std::vector<double>& autovettori,
                                int N);

// ============================================================
// CALCOLO DENSITÀ E ENERGIA DI FERMI
// ============================================================

// Energia di Fermi tramite bisezione (eq. 4.26 Galletti)
// sigma = (1/pi) * sum_alpha' (mu - eps_alpha)
double calcola_energia_fermi(const std::vector<double>& autovalori,
                              double sigma_target,
                              double mu_min, double mu_max,
                              double tol_mu, int max_iter);

// Densità elettronica (eq. 4.32 Galletti)
// n(z) = (1/pi) * sum_alpha' (mu - eps_alpha) * |psi_alpha(z)|^2
void calcola_densita(const std::vector<double>& autovalori,
                      const std::vector<double>& autovettori,
                      double mu, int Nz, double dz,
                      std::vector<double>& n);

// ============================================================
// SCF UTILITIES
// ============================================================

// Errore SCF: integral (n_new - n_old)^2 dz
double calcola_errore_scf(const std::vector<double>& pesi,
                           const std::vector<double>& n_new,
                           const std::vector<double>& n_old);

// Mixing: n = (1-alpha)*n_old + alpha*n_new
void applica_mixing(std::vector<double>& n_old,
                     const std::vector<double>& n_new,
                     double alpha);

// ============================================================
// ENERGIE
// ============================================================

// Energia cinetica KS (eq. 4.12 Galletti)
double calcola_energia_cinetica(const std::vector<double>& autovalori,
                                 const std::vector<double>& autovettori,
                                 const std::vector<double>& mesh,
                                 double mu, int Nz);

// Energia di Coulomb (eq. 3.22 Galletti)
double calcola_energia_coulomb(const std::vector<double>& mesh,
                                const std::vector<double>& pesi,
                                const std::vector<double>& n,
                                const std::vector<double>& n_bg,
                                const std::vector<double>& V_coul);

// Energia potenziale esterna
double calcola_energia_ext(const std::vector<double>& pesi,
                            const std::vector<double>& vext,
                            const std::vector<double>& n);

// Energia di scambio-correlazione
double calcola_energia_xc(const std::vector<double>& pesi,
                           const std::vector<double>& n);

// ============================================================
// UTILITIES
// ============================================================

// Integrazione trapezi
double integrale_trapezi(const std::vector<double>& pesi,
                          const std::vector<double>& f);

// Conta bande occupate
int conta_bande_occupate(const std::vector<double>& autovalori, double mu);

// Calcola la frazione di spillout: carica fuori dal jellium / carica totale
// Restituisce anche spillout_left e spillout_right separatamente
double calcola_spillout_fraction(const std::vector<double>& mesh,
                                  const std::vector<double>& pesi,
                                  const std::vector<double>& n,
                                  double z_start, double z_end,
                                  double* spillout_left = nullptr,
                                  double* spillout_right = nullptr);
