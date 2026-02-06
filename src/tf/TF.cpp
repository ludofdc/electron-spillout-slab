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
    cout << "  GAS ELETTRONICO IN CAMPO ESTERNO\n";
    cout << "========================================\n\n";

    // 1) leggi parametri
    Parameters par;
    if (!leggi_input("input.txt", par)) return 1;
    stampa_parametri(par);

    // 2) griglia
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

    // Calcola pesi ottimizzati per formula efficiente: sum f(z_i) * w'_i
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
    cout << "Cx.      = " << Cx << "\n";

    // 4) v_ext pre-calcolato, definisco potenziali
    vector<double> VH(par.Nz, 0.0);
    vector<double> Vxc(par.Nz, 0.0);
    vector<double> vext(par.Nz, 0.0);
    for (int i = 0; i < par.Nz; ++i) {
        vext[i] = v_ext(mesh[i], par.E, z_start, z_end, par.V0);
    }

    // 5) densità iniziale (verrà aggiornato dinamicamente nell'SCF)
    vector<double> n(par.Nz, 0.0);
    double n_bar = par.sigma_target / par.L_core; // densità di gellio iniziale
    cout << "n_bar    = " << n_bar << "\n";

    // 6) definisco n_bg
    vector<double> n_bg(par.Nz, 0.0);
    for (int i = 0; i < par.Nz; ++i) {
        double z = mesh[i];
        if (z >= z_start && z <= z_end) {
            n_bg[i] = n_bar;
            //cout << " z = " << z << " n_bg[z] = " << n_bg[i] << "\n";
        }
    }

    vector<double> n_new(par.Nz, 0.0);

    // ==================================================
    // --------- CICLO ESTERNO SU μ (bisezione) ---------
    // ==================================================

    cout << "=== BISEZIONE SU mu ===\n";

    double mu_min = par.mu_min;
    double mu_max = par.mu_max;
    double sigma_target = par.sigma_target;
    double mu_found = 0.0;

    for (int iter_mu = 0; iter_mu < par.iter_max_mu; ++iter_mu) {
        // Reinizializza n al valore target per l'inizio di ogni ciclo mu
        for (int i = 0; i < par.Nz; ++i) {
            double z = mesh[i];
            if (z >= z_start && z <= z_end) {
                n[i] = n_bar;
                //cout << " z = " << z << " n_bg[z] = " << n_bg[i] << "\n";
            } else {
                n[i] = 0.0;
            }
        }
        
        double mu_try = 0.5 * (mu_min + mu_max);  // mu di prova con media


        // =================================
        // ------ INIZIO SCF INTERNO -------
        // =================================

        int iter;
        for (iter = 0; iter < par.max_iter; ++iter) {
            const int Nz = par.Nz;
            vector<double> diff_sq(Nz, 0.0);
            
            // 2. Calcola termine coulombiano
            calcola_potenziale_hartree(mesh, par, pesi, n, n_bg, VH);
            //for (int i = 0; i < par.Nz; i++) 
            //cout << "z = " << mesh[i] << " VH[z] = " << VH[i] << "\n";

            // 3. Calcola nuova densità dalla Thomas-Fermi
            for (int i = 0; i < Nz; ++i) {
                double Vxc = v_exchange(n[i], Cx);
                double Ekin = mu_try - vext[i] - VH[i] - Vxc;
                
                if (Ekin <= 0.0) {
                    n_new[i] = 0.0;
                } else {
                    n_new[i] = pow(pref * Ekin, 1.5);
                }
            }

            // 4. alpha-mixing
            for (int i = 0; i < Nz; ++i) {
                diff_sq[i] = pow(n_new[i] - n[i], 2);
                n[i] = (1.0 - par.alpha) * n[i] + par.alpha * n_new[i];
            }

            // . ====== MODIFICA CHIAVE: aggiorna n_bg dalla densità corrente (come Galletti) ======
            double sigma_current = integrale_trapezi(pesi, n);
            double n_corr = (sigma_current - par.sigma_target) / par.L_tot;
            //cout << "n_corr = " << n_corr << "\n";
            // Aggiorna background: n_bar nel core, 0 fuori
            for (int i = 0; i < Nz; ++i) {
                double z = mesh[i];
                if (z >= z_start && z <= z_end) {
                    n_bg[i] = n_bar + n_corr;
                    //cout << " z = " << z << " n_bg[z] = " << n_bg[i] << "\n";
                } else {
                    n_bg[i] = n_corr;
                }
            }
            // ==================================================================================

            // 5. calcola errore
            double err = integrale_trapezi(pesi, diff_sq); // integra (n_new - n_old)^2 in dz per l'errore

            // Debug ogni 500 iterazioni
            if (iter % 500 == 0) {
                cout << iter << ") mu: " << mu_try << "; err: " << err 
                    << "; sigma: " << sigma_current << endl;
            }

            if (iter > 5 && err < par.tol_scf) {    // fermo il ciclo quando viene soddisfatta la condizione di convergenza
                cout << "SCF converso in " << iter << " iterazioni, err = " << err 
                     << ", sigma = " << sigma_current << endl;
                break;
            }
        }

        // ==============================
        // ------ FINE SCF INTERNO ------
        // ==============================

        // VERIFICA SE CON LA DENSITÀ CALCOLATA SI RAGGIUNGE LA SIGMA TARGET
        // carica totale
        double sigma = integrale_trapezi(pesi, n); // integrazione numerica della densità calcolata
        double delta = sigma - sigma_target;

        cout << "[iter_mu " << iter_mu << "] mu = " << mu_try 
             << ", sigma = " << sigma 
             << ", diff = " << delta << endl;

        /*
        if (std::fabs(delta) < par.tol_sigma*2) {
            cout << "\n CONVERGENZA QUASI RAGGIUNTA, CAMBIO ALPHA\n\n";
            par.alpha = par.alpha2;
        }
        */

        if (std::fabs(delta) < par.tol_sigma) {
            cout << "\n CONVERGENZA RAGGIUNTA!\n\n";
            mu_found = mu_try;
            break;
        }

        // ci si arriva solo se non si è raggiunta la convergenza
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


    cout << "\n*** RADICE mu = " << mu_found << " ***\n";
    cout << "sigma_target = " << sigma_target << endl;
    cout << "sigma_found  = " << integrale_trapezi(pesi, n) << endl;

    // Per l'output finale, ricalcola n_bg con la densità finale
    double sigma_final = integrale_trapezi(pesi, n);
    double n_bar_final = sigma_final / par.L_core;
    cout << "n_bar_final = " << n_bar_final << "\n";

    calcola_potenziale_hartree(mesh, par, pesi, n, n_bg, VH); // calcolo V Hartree a n trovata per check
    for(int i = 0; i < par.Nz; i++) 
        Vxc[i] = v_exchange(n[i], Cx);

    //somma dei potenziali
    vector <double> Vtot(par.Nz, 0.0);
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

    // 7) OUTPUT
    ofstream out("output.txt");

    // Intestazione simulazione
    out << "# ============================================\n";
    out << "# SIMULATION PARAMETERS\n";
    out << "# ============================================\n";
    out << "# Method:        Thomas-Fermi\n";
    out << "# E_field:       " << par.E << " a.u.\n";
    out << "# Sigma_target:  " << par.sigma_target << " a.u.\n";
    out << "#\n";

    // Header con informazioni energetiche e spillout
    out << "# ============================================\n";
    out << "# ENERGIES (a.u.)\n";
    out << "# ============================================\n";
    out << "# E_kinetic    = " << setprecision(12) << E_kin << endl;
    out << "# E_coulomb    = " << E_coul << endl;
    out << "# E_external   = " << E_ext << endl;
    out << "# E_xc         = " << E_xc << endl;
    out << "# E_total      = " << E_tot << endl;
    out << "#\n";
    out << "# ============================================\n";
    out << "# SPILLOUT\n";
    out << "# ============================================\n";
    out << "# Spillout_tot = " << spillout << " (" << spillout*100 << "%)" << endl;
    out << "# Spill_left   = " << spill_left << " (" << spill_left*100 << "%)" << endl;
    out << "# Spill_right  = " << spill_right << " (" << spill_right*100 << "%)" << endl;
    out << "#\n";
    out << "# ============================================\n";
    out << "# DENSITY AND POTENTIALS\n";
    out << "# ============================================\n";
    out << "# z  n(z)  n_bg(z)  V_ext(z)  V_H(z)  Vxc(z)  Vtot(z)  n_new\n";
    
    for (int i = 0; i < par.Nz; ++i) {
        double z = mesh[i];
        out << z << "  " << setprecision(9) << n[i] << "  " << n_bg[i] << "  " 
            << vext[i] << "  " << VH[i] << "  " << Vxc[i] << "  " << Vtot[i] 
            << "  " << n_new[i] << endl;
    }
    out.close();

    cout << "\n Output scritto in output.txt\n";
    cout << "  Colonne: z  n(z)  n_bg(z)  V_ext(z)  V_H(z)  Vxc(z)  Vtot(z)\n\n";

    return 0;
}