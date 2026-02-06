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
    cout << "  SWEEP SU SIGMA - THOMAS-FERMI\n";
    cout << "========================================\n\n";

    // 1) leggi parametri
    Parameters par;
    if (!leggi_input("input.txt", par)) return 1;
    stampa_parametri(par);

    // Parametri dello sweep da input.txt
    double sigma_min = par.sigma_min;
    double sigma_max = par.sigma_max;
    double d_sigma = par.d_sigma;
    int N_sigma = (int)((sigma_max - sigma_min) / d_sigma) + 1;

    cout << "\n=== SWEEP PARAMETERS ===\n";
    cout << "sigma_min = " << sigma_min << "\n";
    cout << "sigma_max = " << sigma_max << "\n";
    cout << "d_sigma   = " << d_sigma << "\n";
    cout << "N_points  = " << N_sigma << "\n\n";

    // File di output per i risultati del sweep
    ofstream out_sweep("sweep_sigma_results.txt");
    out_sweep << "# Sweep su sigma - Thomas-Fermi\n";
    out_sweep << "# E_field = " << par.E << " a.u.\n";
    out_sweep << "#\n";
    out_sweep << "# Columns:\n";
    out_sweep << "# sigma  E_kin  E_coul  E_ext  E_xc  E_tot  spillout_tot  spill_left  spill_right  mu_found\n";
    out_sweep << setprecision(12);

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
    cout << "Cx       = " << Cx << "\n";

    // 4) v_ext pre-calcolato
    vector<double> vext(par.Nz, 0.0);
    for (int i = 0; i < par.Nz; ++i) {
        vext[i] = v_ext(mesh[i], par.E, z_start, z_end, par.V0);
    }

    // Vettori da allocare una volta sola
    vector<double> VH(par.Nz, 0.0);
    vector<double> Vxc(par.Nz, 0.0);
    vector<double> Vtot(par.Nz, 0.0);
    vector<double> n(par.Nz, 0.0);
    vector<double> n_bg(par.Nz, 0.0);
    vector<double> n_new(par.Nz, 0.0);

    // ==================================================
    // --------- CICLO PRINCIPALE SU SIGMA --------------
    // ==================================================

    for (int i_sigma = 0; i_sigma < N_sigma; ++i_sigma) {
        double sigma_current = sigma_min + i_sigma * d_sigma;
        
        // Salta sigma = 0 se vuoi evitare problemi numerici
        if (sigma_current < 1e-6) {
            cout << "\n[" << i_sigma+1 << "/" << N_sigma << "] Skipping sigma = " << sigma_current << " (too small)\n";
            out_sweep << sigma_current << "  0  0  0  0  0  0  0  0  0\n";
            continue;
        }

        cout << "\n================================================\n";
        cout << "[" << i_sigma+1 << "/" << N_sigma << "] SIGMA = " << sigma_current << "\n";
        cout << "================================================\n";

        par.sigma_target = sigma_current;
        double n_bar = par.sigma_target / par.L_core;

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
        // --------- CICLO ESTERNO SU μ (bisezione) ---------
        // ==================================================

        double mu_min = par.mu_min;
        double mu_max = par.mu_max;
        double sigma_target = par.sigma_target;
        double mu_found = 0.0;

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
                
                // Calcola potenziale Hartree
                calcola_potenziale_hartree(mesh, par, pesi, n, n_bg, VH);

                // Calcola nuova densità dalla Thomas-Fermi
                for (int i = 0; i < Nz; ++i) {
                    double Vxc_val = v_exchange(n[i], Cx);
                    double Ekin = mu_try - vext[i] - VH[i] - Vxc_val;
                    
                    if (Ekin <= 0.0) {
                        n_new[i] = 0.0;
                    } else {
                        n_new[i] = pow(pref * Ekin, 1.5);
                    }
                }

                // alpha-mixing
                for (int i = 0; i < Nz; ++i) {
                    diff_sq[i] = pow(n_new[i] - n[i], 2);
                    n[i] = (1.0 - par.alpha) * n[i] + par.alpha * n_new[i];
                }

                // Aggiorna n_bg dalla densità corrente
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

                // Calcola errore
                double err = integrale_trapezi(pesi, diff_sq);
                
                /*
                // Debug ogni 500 iterazioni
                if (iter % 500 == 0) {
                    cout << iter << ") mu: " << mu_try << "; err: " << err 
                        << "; sigma: " << sigma_curr << endl;
                }
                */

                if (iter > 5 && err < par.tol_scf) {
                    //cout << "SCF converso in " << iter << " iterazioni, err = " << err 
                         //<< ", sigma = " << sigma_curr << endl;
                    break;
                }
            }

            // ==============================
            // ------ FINE SCF INTERNO ------
            // ==============================

            // Verifica sigma
            double sigma = integrale_trapezi(pesi, n);
            double delta = sigma - sigma_target;
            
            /*
            // debug
            if (iter_mu % 10 == 0) {
                cout << "[iter_mu " << iter_mu << "] mu = " << mu_try 
                     << ", sigma = " << sigma 
                     << ", diff = " << delta << endl;
            }
            */

            if (std::fabs(delta) < par.tol_sigma) {
                cout << "CONVERGENZA RAGGIUNTA! mu = " << mu_try << "\n";
                mu_found = mu_try;
                break;
            }

            if (delta > 0.0) {
                mu_max = mu_try;
            } else {
                mu_min = mu_try;
            }

            mu_found = mu_try;
        }

        // ==================================================
        // ------ FINE CICLO ESTERNO SU μ (bisezione) -------
        // ==================================================

        cout << "*** mu finale = " << mu_found << " ***\n";

        // Calcola quantità finali
        calcola_potenziale_hartree(mesh, par, pesi, n, n_bg, VH);
        for(int i = 0; i < par.Nz; i++) 
            Vxc[i] = v_exchange(n[i], Cx);

        for(int i = 0; i < par.Nz; i++) {
            Vtot[i] = vext[i] + VH[i] + Vxc[i];
        }

        // Spillout
        double spill_left, spill_right;
        double spillout = calcola_spillout(mesh, pesi, n, z_start, z_end, &spill_left, &spill_right);

        // Energie
        double E_kin = calcola_energia_cinetica_tf(pesi, n);
        double E_coul = calcola_energia_coulomb_tf(pesi, n, n_bg, VH);
        double E_ext = calcola_energia_ext_tf(pesi, vext, n);
        double E_xc = calcola_energia_xc_tf(pesi, n, Cx);
        double E_tot = E_kin + E_coul + E_ext + E_xc;

        // Scrivi risultati
        out_sweep << sigma_current << "  " 
                  << E_kin << "  " << E_coul << "  " << E_ext << "  " 
                  << E_xc << "  " << E_tot << "  "
                  << spillout << "  " << spill_left << "  " << spill_right << "  "
                  << mu_found << "\n";
        out_sweep.flush();

        cout << "E_tot = " << E_tot << ", spillout = " << spillout*100 << "%\n";
    }

    out_sweep.close();

    cout << "\n========================================\n";
    cout << "  SWEEP COMPLETATO!\n";
    cout << "========================================\n";
    cout << "Risultati salvati in sweep_sigma_results.txt\n\n";

    return 0;
}