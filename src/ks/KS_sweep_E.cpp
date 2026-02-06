/*
 * KS_sweep_E.cpp
 * 
 * Sweep del campo elettrico E per studiare lo spillout elettronico.
 * Per ogni valore di E, esegue il ciclo SCF e calcola la spillout fraction.
 * Output: file con E, spillout_tot, spillout_left, spillout_right, E_tot, mu
 */

#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <iomanip>

#include "parametri.hpp"
#include "funzioni_ks.hpp"

using namespace std;

int main() {
    cout << "\n";
    cout << "================================================\n";
    cout << "  KOHN-SHAM DFT - SWEEP CAMPO ELETTRICO E\n";
    cout << "  Calcolo spillout fraction vs E\n";
    cout << "================================================\n\n";

    // 1) Leggi parametri
    Parameters par;
    if (!leggi_input("input_ks.txt", par)) return 1;
    
    // Parametri sweep da input
    double E_min = par.E_min;
    double E_max = par.E_max;
    double dE = par.dE;
    int N_steps = (int)((E_max - E_min) / dE) + 1;
    
    cout << "=== Parametri Sweep ===\n";
    cout << "E_min = " << E_min << " Ha/a0\n";
    cout << "E_max = " << E_max << " Ha/a0\n";
    cout << "dE    = " << dE << " Ha/a0\n";
    cout << "N_steps = " << N_steps << "\n";
    cout << "sigma_target = " << par.sigma_target << " a0^-2\n\n";

    // 2) Costruzione griglia (fissa per tutto lo sweep)
    double z_start = -par.L_core / 2.0;
    double z_end   =  par.L_core / 2.0;
    double z_min   = -par.L_tot / 2.0;
    //double z_max   =  par.L_tot / 2.0;  //commentata perché non utilizzo la variabile, così non da warning
    
    double dz = par.L_tot / (par.Nz - 1);
    
    vector<double> mesh(par.Nz);
    for (int i = 0; i < par.Nz; ++i) {
        mesh[i] = z_min + i * dz;
    }
    
    vector<double> pesi(par.Nz - 1);
    for (int i = 0; i < par.Nz - 1; ++i) {
        pesi[i] = mesh[i + 1] - mesh[i];
    }

    int N_interni = par.Nz - 2;
    double n_bar = par.sigma_target / par.L_core;

    // Background jellium (fisso)
    vector<double> n_bg(par.Nz, 0.0);
    for (int i = 0; i < par.Nz; ++i) {
        double z = mesh[i];
        if (z >= z_start && z <= z_end) {
            n_bg[i] = n_bar;
        }
    }
    
    // Matrice cinetica (costante)
    vector<double> T_diag(N_interni);
    vector<double> T_offdiag(N_interni - 1);
    costruisci_matrice_cinetica(mesh, T_diag, T_offdiag);

    // 3) Output file
    ofstream out("sweep_E_spillout.txt");
    out << "# Sweep campo elettrico E - Spillout fraction e Dipolo\n";
    out << "# sigma_target = " << par.sigma_target << " a0^-2\n";
    out << "# L_tot = " << par.L_tot << ", L_core = " << par.L_core << "\n";
    out << "# Colonne: E  spillout_tot  spillout_left  spillout_right  dipolo  E_tot  mu  n_bande  iter_scf\n";
    
    // Output autovalori (file separato)
    ofstream out_eps("sweep_E_autovalori.txt");
    out_eps << "# Autovalori vs campo elettrico E\n";
    out_eps << "# sigma_target = " << par.sigma_target << " a0^-2\n";
    out_eps << "# Colonne: E  eps_0  eps_1  eps_2  eps_3  eps_4  eps_5  eps_6  eps_7  eps_8  eps_9\n";
    
    // 4) SWEEP su E
    cout << "=== Inizio Sweep ===\n";
    cout << setw(10) << "E" << setw(12) << "spill_tot" << setw(12) << "spill_L" 
         << setw(12) << "spill_R" << setw(12) << "dipolo" << setw(12) << "E_tot" << setw(8) << "bande" << endl;
    cout << string(78, '-') << endl;
    
    for (int step = 0; step < N_steps; ++step) {
        double E_field = E_min + step * dE;
        
        // Potenziale esterno per questo E
        vector<double> vext(par.Nz);
        for (int i = 0; i < par.Nz; ++i) {
            vext[i] = v_ext(mesh[i], E_field, z_start, z_end, par.V0);
        }
        
        // Densità iniziale (uniforme nel core)
        vector<double> n(par.Nz, 0.0);
        for (int i = 0; i < par.Nz; ++i) {
            double z = mesh[i];
            if (z >= z_start && z <= z_end) {
                n[i] = n_bar;
            }
        }
        
        // Variabili SCF
        vector<double> V_coul(par.Nz, 0.0);
        vector<double> V_xc_vec(par.Nz, 0.0);
        vector<double> V_eff(N_interni, 0.0);
        vector<double> H_diag(N_interni);
        vector<double> H_offdiag(N_interni - 1);
        vector<double> autovalori(N_interni);
        vector<double> autovettori;
        vector<double> n_new(par.Nz, 0.0);
        
        double mu = 0.0;
        double err_scf = 1.0;
        int iter;
        
        // CICLO SCF
        for (iter = 0; iter < par.max_iter; ++iter) {
            calcola_potenziale_coulomb(mesh, par, pesi, n, n_bg, V_coul);
            
            for (int i = 0; i < par.Nz; ++i) {
                V_xc_vec[i] = par.exc * v_xc(n[i]);
            }
            
            for (int i = 0; i < N_interni; ++i) {
                V_eff[i] = vext[i + 1] + V_coul[i + 1] + V_xc_vec[i + 1];
            }
            
            costruisci_hamiltoniana_KS(T_diag, T_offdiag, V_eff, H_diag, H_offdiag);
            diagonalizza_tridiagonale(H_diag, H_offdiag, autovalori, autovettori, N_interni);
            
            mu = calcola_energia_fermi(autovalori, par.sigma_target,
                                        autovalori[0] - 1.0,
                                        autovalori[N_interni - 1] + 1.0,
                                        par.tol_mu, par.iter_max_mu);
            
            calcola_densita(autovalori, autovettori, mu, par.Nz, dz, n_new);
            err_scf = calcola_errore_scf(pesi, n_new, n);
            applica_mixing(n, n_new, par.alpha);
            
            if (iter > 5 && err_scf < par.tol_scf) break;
        }
        
        // Calcolo risultati per questo E
        double spillout_left, spillout_right;
        double spillout_tot = calcola_spillout_fraction(mesh, pesi, n, z_start, z_end,
                                                         &spillout_left, &spillout_right);
        
        int n_bande = conta_bande_occupate(autovalori, mu);
        
        // Energia totale
        double E_kin = calcola_energia_cinetica(autovalori, autovettori, mesh, mu, par.Nz);
        double E_coul = calcola_energia_coulomb(mesh, pesi, n, n_bg, V_coul);
        double E_ext = calcola_energia_ext(pesi, vext, n);
        double E_xc = calcola_energia_xc(pesi, n);
        double E_tot = E_kin + E_coul + E_ext + E_xc;
        
        // Output
        out << fixed << setprecision(6) << E_field << "  "
            << scientific << setprecision(6) << spillout_tot << "  "
            << spillout_left << "  " << spillout_right << "  " << E_tot << "  " << mu << "  "
            << n_bande << "  " << iter << endl;
        
        // Output autovalori (primi 10)
        out_eps << fixed << setprecision(6) << E_field;
        for (int i = 0; i < min(10, N_interni); ++i) {
            out_eps << "  " << scientific << setprecision(6) << autovalori[i];
        }
        out_eps << endl;
        
        cout << fixed << setprecision(4) << setw(10) << E_field
             << scientific << setprecision(3) << setw(12) << spillout_tot
             << setw(12) << spillout_left << setw(12) << spillout_right
             << setw(12) << setw(12) << E_tot << setw(8) << n_bande << endl;
    }
    
    out.close();
    out_eps.close();
    cout << "\n=== Sweep completato ===\n";
    cout << "Output:\n";
    cout << "  - sweep_E_spillout.txt (grandezze principali)\n";
    cout << "  - sweep_E_autovalori.txt (livelli energetici)\n";

    return 0;
}