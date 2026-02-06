#pragma once
#include <vector>
#include <cmath>
#include "parametri.hpp"

double calcola_pref();

double calcola_Cx(const Parameters& par);

double calcola_background(double z, double z_start, double z_end, double n_bar);

double v_ext(double z, double E, double z_start, double z_end, double V0);

// Integrazione col metodo dei trapezi su mesh non uniforme
// pesi_trapezi: vettore con i pesi w'_i ottimizzati (dimensione = mesh.size())
// f: vettore con i valori della funzione nei punti della mesh
// Formula efficiente: integral f(z) dz ≈ sum_i f(z_i) * w'_i
double integrale_trapezi(const std::vector<double>& pesi_trapezi,
                         const std::vector<double>& f);

// Calcola i pesi ottimizzati per il metodo dei trapezi
// Input: delta_z[i] = z[i+1] - z[i] (dimensione = mesh.size() - 1)
// Output: pesi_trapezi[i] = peso per f(z_i) (dimensione = mesh.size())
void calcola_pesi_trapezi(const std::vector<double>& delta_z,
                          std::vector<double>& pesi_trapezi);

void calcola_potenziale_hartree(const std::vector<double>& mesh,
                                const Parameters& par,
                                const std::vector<double>& pesi,
                                const std::vector<double>& n,
                                const std::vector<double>& n_bg,
                                std::vector<double>& VH);

double v_exchange(double n, double Cx);

void risolvi_TF(double mu,
                const Parameters& par,
                const std::vector<double>& mesh,
                const std::vector<double>& pesi, 
                const std::vector<double>& n_bg,
                const std::vector<double>& vext,
                const std::vector<double>& n_old,
                std::vector<double>& n_new,
                double pref, double Cx);

void inizializza_densita(std::vector<double>& n, const std::vector<double>& mesh,
                         const Parameters& par, double z_start, double z_end, double n_bar);

// Calcola spillout fraction
double calcola_spillout(const std::vector<double>& mesh,
                        const std::vector<double>& pesi,
                        const std::vector<double>& n,
                        double z_start, double z_end,
                        double* spill_left, double* spill_right);

// Energia cinetica TF: T = (3/5) * (3π²)^(2/3) * integral n^(5/3) dz
double calcola_energia_cinetica_tf(const std::vector<double>& pesi,
                                   const std::vector<double>& n);

// Energia Coulomb: E_coul = (1/2) * integral (n - n_bg) * V_H dz
double calcola_energia_coulomb_tf(const std::vector<double>& pesi,
                                  const std::vector<double>& n,
                                  const std::vector<double>& n_bg,
                                  const std::vector<double>& VH);

// Energia exchange: E_xc = (3/4) * Cx * integral n^(4/3) dz
double calcola_energia_xc_tf(const std::vector<double>& pesi,
                             const std::vector<double>& n,
                             double Cx);

// Energia potenziale esterno
double calcola_energia_ext_tf(const std::vector<double>& pesi,
                              const std::vector<double>& vext,
                              const std::vector<double>& n);

// Calcola il momento di dipolo: d = integral z * n(z) dz
double calcola_dipolo(const std::vector<double>& mesh,
                      const std::vector<double>& pesi,
                      const std::vector<double>& n);