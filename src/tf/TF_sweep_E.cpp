#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <iomanip>

#include "parametri.hpp"
#include "funzioni.hpp"

using namespace std;

int main() {
    cout << "\n";
    cout << "========================================\n";
    cout << "  SWEEP SU E - THOMAS-FERMI\n";
    cout << "  Calcolo E_break vs sigma\n";
    cout << "========================================\n\n";

    // 1) leggi parametri
    Parameters par;
    if (!leggi_input("input.txt", par)) return 1;
    stampa_parametri(par);

    // Parametri dello sweep su E da input.txt
    double E_min = par.E_min;
    double E_max = par.E_max;
    double dE = par.dE;
    int N_E = (int)((E_max - E_min) / dE) + 1;

    // Parametri dello sweep su sigma
    double sigma_min = par.sigma_min;
    double sigma_max = par.sigma_max;
    double d_sigma = par.d_sigma;
    int N_sigma = (int)((sigma_max - sigma_min) / d_sigma) + 1;

    double tol_spill = par.tol_spill;  // tolleranza per definire E_break

    cout << "\n=== SWEEP PARAMETERS ===\n";
    cout << "E_min     = " << E_min << "\n";
    cout << "E_max     = " << E_max << "\n";
    cout << "dE        = " << dE << "\n";
    cout << "N_E       = " << N_E << "\n";
    cout << "sigma_min = " << sigma_min << "\n";
    cout << "sigma_max = " << sigma_max << "\n";
    cout << "d_sigma   = " << d_sigma << "\n";
    cout << "N_sigma   = " << N_sigma << "\n";
    cout << "tol_spill = " << tol_spill << "\n\n";

    // File di output per E_break vs sigma
    ofstream out_ebreak("E_break_vs_sigma.txt");
    out_ebreak << "# E_break in funzione di sigma - Thomas-Fermi\n";
    out_ebreak << "# tol_spill = " << tol_spill << "\n";
    out_ebreak << "#\n";
    out_ebreak << "# sigma  E_break\n";
    out_ebreak << setprecision(12);

    // 2) griglia (uguale per tutti i punti)
    double z_start = -par.L_core / 2.0;
    double z_end   =  par.L_core / 2.0;
    double dz = par.L_tot / (par.Nz - 5);

    bool start_done = false;
    bool end_done = false;
    int offset = 0;

    vector<double> mesh(par.Nz);
    
    for (int i = 0; i < par.Nz - 4; ++i) {
        double test = -par.L_tot/2.0 + i * dz;
        
        if (test > z_start && !start_done) {
            mesh[i + offset] = z_start - par.eps;
            offset++;
            mesh[i + offset] = z_start + par.eps;
            offset++;
            start_done = true;
        }
        if (test > z_end && !end_done) {
            mesh[i + offset] = z_end - par.eps;
            offset++;
            mesh[i + offset] = z_end + par.eps;
            offset++;
            end_done = true;
        }
        mesh[i + offset] = test;
    }
    
    // vettore delta_z per integrazione trapezi (mesh non uniforme)
    vector<double> delta_z(par.Nz - 1);
    for(int i = 0; i < par.Nz - 1; i++)
        delta_z[i] = mesh[i+1] - mesh[i];

    // Calcola pesi ottimizzati per formula efficiente: ∑ f(z_i) * w'_i
    vector<double> pesi;
    calcola_pesi_trapezi(delta_z, pesi);

    cout << "\n=== Griglia ===\n";
    cout << "dz       = " << dz << "\n";
    cout << "z_start  = " << z_start << "\n";
    cout << "z_end    = " << z_end << "\n";
    
    // 3) TF const
    double pref = calcola_pref();
    cout << "pref     = " << pref << "\n";

    double Cx = calcola_Cx(par);
    cout << "Cx       = " << Cx << "\n\n";

    // Vettori da dichiarare una volta sola
    vector<double> VH(par.Nz, 0.0);
    vector<double> Vxc(par.Nz, 0.0);
    vector<double> Vtot(par.Nz, 0.0);
    vector<double> n(par.Nz, 0.0);
    vector<double> n_bg(par.Nz, 0.0);
    vector<double> n_new(par.Nz, 0.0);
    vector<double> vext(par.Nz, 0.0);

    // ==================================================
    // --------- CICLO ESTERNO SU SIGMA -----------------
    // ==================================================

    for (int i_sigma = 0; i_sigma < N_sigma; ++i_sigma) {
        double sigma_current = sigma_min + i_sigma * d_sigma;
        
        if (sigma_current < 1e-6) {
            cout << "\n[Sigma " << i_sigma+1 << "/" << N_sigma << "] Skipping sigma = " << sigma_current << " (too small)\n";
            out_ebreak << sigma_current << "  -1\n";  // -1 indica nessun E_break trovato
            continue;
        }

        cout << "\n================================================\n";
        cout << "[Sigma " << i_sigma+1 << "/" << N_sigma << "] SIGMA = " << sigma_current << "\n";
        cout << "================================================\n";

        par.sigma_target = sigma_current;
        double n_bar = par.sigma_target / par.L_core;

        double E_break = -1.0;  // inizializza a -1 (non trovato)
        bool break_found = false;

        // ==================================================
        // --------- CICLO INTERNO SU E ---------------------
        // ==================================================

        for (int i_E = 0; i_E < N_E; ++i_E) {
            double E_current = E_min + i_E * dE;
            
            cout << "\n  [E " << i_E+1 << "/" << N_E << "] E = " << E_current << "\n";

            par.E = E_current;

            // Ricalcola v_ext con il nuovo campo
            for (int i = 0; i < par.Nz; ++i) {
                vext[i] = v_ext(mesh[i], par.E, z_start, z_end, par.V0);
            }

            // Inizializza n_bg
            for (int i = 0; i < par.Nz; ++i) {
                double z = mesh[i];
                if (z >= z_start && z <= z_end) {
                    n_bg[i] = n_bar;
                } else {
                    n_bg[i] = 0.0;
                }
            }

            // ==================================================
            // --------- CICLO SU μ (bisezione) -----------------
            // ==================================================

            double mu_min = par.mu_min;
            double mu_max = par.mu_max;
            double sigma_target = par.sigma_target;

            for (int iter_mu = 0; iter_mu < par.iter_max_mu; ++iter_mu) {
                // Reinizializza n
                for (int i = 0; i < par.Nz; ++i) {
                    double z = mesh[i];
                    if (z >= z_start && z <= z_end) {
                        n[i] = n_bar;
                    } else {
                        n[i] = 0.0;
                    }
                }
                
                double mu_try = 0.5 * (mu_min + mu_max);

                // =================================
                // ------ INIZIO SCF INTERNO -------
                // =================================

                int iter;
                for (iter = 0; iter < par.max_iter; ++iter) {
                    const int Nz = par.Nz;
                    vector<double> diff_sq(Nz, 0.0);
                    
                    calcola_potenziale_hartree(mesh, par, pesi, n, n_bg, VH);

                    for (int i = 0; i < Nz; ++i) {
                        double Vxc_val = v_exchange(n[i], Cx);
                        double Ekin = mu_try - vext[i] - VH[i] - Vxc_val;
                        
                        if (Ekin <= 0.0) {
                            n_new[i] = 0.0;
                        } else {
                            n_new[i] = pow(pref * Ekin, 1.5);
                        }
                    }

                    for (int i = 0; i < Nz; ++i) {
                        diff_sq[i] = pow(n_new[i] - n[i], 2);
                        n[i] = (1.0 - par.alpha) * n[i] + par.alpha * n_new[i];
                    }

                    double sigma_curr = integrale_trapezi(pesi, n);
                    double n_corr = (sigma_curr - par.sigma_target) / par.L_tot;
                    
                    for (int i = 0; i < Nz; ++i) {
                        double z = mesh[i];
                        if (z >= z_start && z <= z_end) {
                            n_bg[i] = n_bar + n_corr;
                        } else {
                            n_bg[i] = n_corr;
                        }
                    }

                    double err = integrale_trapezi(pesi, diff_sq);

                    if (iter > 5 && err < par.tol_scf) {
                        break;
                    }
                }

                // Verifica sigma
                double sigma = integrale_trapezi(pesi, n);
                double delta = sigma - sigma_target;

                if (std::fabs(delta) < par.tol_sigma) {
                    break;
                }

                if (delta > 0.0) {
                    mu_max = mu_try;
                } else {
                    mu_min = mu_try;
                }

            }

            // ==================================================
            // ------ FINE CICLO SU μ ---------------------------
            // ==================================================

            // Calcola spillout
            double spill_left, spill_right;
            double spillout = calcola_spillout(mesh, pesi, n, z_start, z_end, &spill_left, &spill_right);

            cout << "    spillout = " << spillout*100 << "%\n";

            // Verifica se abbiamo superato la soglia
            if (spillout > tol_spill && !break_found) {
                E_break = E_current;
                break_found = true;
                cout << "  *** E_break trovato: " << E_break << " ***\n";
                break;  // esci dal loop su E
            }
        }

        // ==================================================
        // ------ FINE CICLO SU E ---------------------------
        // ==================================================

        if (!break_found) {
            cout << "  *** E_break NON trovato (spillout sempre < tol) ***\n";
            E_break = -1.0;  // indica che non è stato trovato
        }

        out_ebreak << sigma_current << "  " << E_break << "\n";
        out_ebreak.flush();
    }

    // ==================================================
    // ------ FINE CICLO SU SIGMA -----------------------
    // ==================================================

    out_ebreak.close();

    cout << "\n========================================\n";
    cout << "  SWEEP COMPLETATO!\n";
    cout << "========================================\n";
    cout << "Risultati salvati in E_break_vs_sigma.txt\n\n";

    return 0;
}
