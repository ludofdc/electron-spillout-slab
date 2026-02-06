/*
 * main_sweep_sigma.cpp
 * 
 * Sweep sulla densità superficiale sigma per studiare:
 * - Numero bande occupate
 * - Autovalori (primi N livelli)
 * - Energia totale e componenti
 * - Spillout fraction
 * - Dipolo elettrico
 * - Potenziale chimico mu
 * - Work function W = -mu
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
    cout << "  KOHN-SHAM DFT - SWEEP DENSITA' SIGMA\n";
    cout << "  Calcolo grandezze vs sigma\n";
    cout << "================================================\n\n";

    // 1) Leggi parametri
    Parameters par;
    if (!leggi_input("input_ks.txt", par)) return 1;
    
    // Parametri sweep sigma (da input)
    double sigma_min = par.sigma_min;
    double sigma_max = par.sigma_max;
    double d_sigma = par.d_sigma;
    
    int N_steps = (int)((sigma_max - sigma_min) / d_sigma) + 1;
    
    // Campo elettrico fisso (da input)
    double E_field = par.E;
    
    cout << "=== Parametri Sweep Sigma ===\n";
    cout << "sigma_min = " << sigma_min << " a0^-2\n";
    cout << "sigma_max = " << sigma_max << " a0^-2\n";
    cout << "d_sigma   = " << d_sigma << " a0^-2\n";
    cout << "N_steps   = " << N_steps << "\n";
    cout << "E_field   = " << E_field << " Ha/a0 (fisso)\n\n";

    // 2) Costruzione griglia (fissa)
    double z_start = -par.L_core / 2.0;
    double z_end   =  par.L_core / 2.0;
    double z_min   = -par.L_tot / 2.0;
    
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

    // Potenziale esterno (fisso per tutto lo sweep)
    vector<double> vext(par.Nz);
    for (int i = 0; i < par.Nz; ++i) {
        vext[i] = v_ext(mesh[i], E_field, z_start, z_end, par.V0);
    }
    
    // Matrice cinetica (costante)
    vector<double> T_diag(N_interni);
    vector<double> T_offdiag(N_interni - 1);
    costruisci_matrice_cinetica(mesh, T_diag, T_offdiag);

    // 3) Output file principale
    ofstream out("sweep_sigma.txt");
    out << "# Sweep densità sigma - Kohn-Sham\n";
    out << "# E_field = " << E_field << " Ha/a0\n";
    out << "# L_tot = " << par.L_tot << ", L_core = " << par.L_core << "\n";
    out << "# Colonne:\n";
    out << "# 1:sigma  2:n_bande  3:mu  4:E_tot  5:E_kin  6:E_coul  7:E_ext  8:E_xc\n";
    out << "#          9:spillout_tot  10:spillout_L  11:spillout_R  12:dipolo  13:iter\n";
    
    // Output autovalori (file separato)
    ofstream out_eps("sweep_sigma_autovalori.txt");
    out_eps << "# Autovalori vs sigma\n";
    out_eps << "# Colonne: sigma  eps_0  eps_1  eps_2  eps_3  eps_4  eps_5  eps_6  eps_7  eps_8  eps_9\n";
    
    // 4) SWEEP su sigma
    cout << "=== Inizio Sweep ===\n";
    cout << setw(8) << "sigma" << setw(8) << "bande" << setw(12) << "mu" 
         << setw(12) << "E_tot" << setw(10) << "spill%" << setw(10) << "dipolo" 
         << setw(6) << "iter" << endl;
    cout << string(66, '-') << endl;
    
    for (int step = 0; step < N_steps; ++step) {
        double sigma = sigma_min + step * d_sigma;
        
        // Densità media jellium per questo sigma
        double n_bar = sigma / par.L_core;
        
        // Background jellium
        vector<double> n_bg(par.Nz, 0.0);
        for (int i = 0; i < par.Nz; ++i) {
            double z = mesh[i];
            if (z >= z_start && z <= z_end) {
                n_bg[i] = n_bar;
            }
        }
        
        // Densità iniziale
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
            
            mu = calcola_energia_fermi(autovalori, sigma,
                                        autovalori[0] - 1.0,
                                        autovalori[N_interni - 1] + 1.0,
                                        par.tol_mu, par.iter_max_mu);
            
            calcola_densita(autovalori, autovettori, mu, par.Nz, dz, n_new);
            err_scf = calcola_errore_scf(pesi, n_new, n);
            applica_mixing(n, n_new, par.alpha);
            
            if (iter > 5 && err_scf < par.tol_scf) break;
        }
        
        // === CALCOLO GRANDEZZE ===
        
        // Bande occupate
        int n_bande = conta_bande_occupate(autovalori, mu);
        
        // Spillout
        double spillout_left, spillout_right;
        double spillout_tot = calcola_spillout_fraction(mesh, pesi, n, z_start, z_end,
                                                         &spillout_left, &spillout_right);
        
        // Energie
        double E_kin = calcola_energia_cinetica(autovalori, autovettori, mesh, mu, par.Nz);
        double E_coul = calcola_energia_coulomb(mesh, pesi, n, n_bg, V_coul);
        double E_ext = calcola_energia_ext(pesi, vext, n);
        double E_xc = calcola_energia_xc(pesi, n);
        double E_tot = E_kin + E_coul + E_ext + E_xc;
        
        // Output file principale
        out << fixed << setprecision(4) << sigma << "  "
            << n_bande << "  "
            << scientific << setprecision(6) << mu << "  "
            << E_tot << "  " << E_kin << "  " << E_coul << "  " 
            << E_ext << "  " << E_xc << "  "
            << spillout_tot << "  " << spillout_left << "  " << spillout_right << "  " << iter << endl;
        
        // Output autovalori (primi 10)
        out_eps << fixed << setprecision(4) << sigma;
        for (int i = 0; i < min(10, N_interni); ++i) {
            out_eps << "  " << scientific << setprecision(6) << autovalori[i];
        }
        out_eps << endl;
        
        // Console
        cout << fixed << setprecision(3) << setw(8) << sigma
             << setw(8) << n_bande
             << scientific << setprecision(3) << setw(12) << mu
             << setw(12) << E_tot
             << fixed << setprecision(2) << setw(10) << spillout_tot * 100
             << scientific << setprecision(2) << setw(10)
             << setw(6) << iter << endl;
    }
    
    out.close();
    out_eps.close();
    
    cout << "\n=== Sweep completato ===\n";
    cout << "Output:\n";
    cout << "  - sweep_sigma.txt (grandezze principali)\n";
    cout << "  - sweep_sigma_autovalori.txt (livelli energetici)\n";

    return 0;
}