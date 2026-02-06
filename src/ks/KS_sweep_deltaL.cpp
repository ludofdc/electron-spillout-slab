/**
 * KS_sweep_deltaL.cpp
 * 
 * Sweep su Delta_L = L_tot - L_core per analisi spillout.
 * dz FISSO per accuratezza costante, Nz varia di conseguenza.
 */

#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <iomanip>

#include "parametri.hpp"
#include "funzioni_ks.hpp"

using namespace std;

int main() {
    // Leggi parametri
    Parameters par;
    leggi_input("input_ks.txt", par);
    
    double L_core = par.L_core;
    double delta_L_min = par.delta_L_min;
    double delta_L_max = par.delta_L_max;
    double d_delta_L = par.d_delta_L;
    
    // dz fisso dalla configurazione iniziale
    double dz = (L_core + delta_L_min) / (par.Nz - 1);
    
    // Arrotonda step a multiplo di dz
    d_delta_L = max(1, (int)round(d_delta_L / dz)) * dz;
    
    // Output file
    ofstream out("sweep_deltaL_spillout.txt");
    out << "# delta_L  spillout_tot%  spillout_L%  spillout_R%\n";
    
    cout << "Sweep deltaL: " << delta_L_min << " -> " << delta_L_max << " (dz=" << dz << ")\n\n";
    
    // ==========================================
    // LOOP SU DELTA_L
    // ==========================================
    for (double delta_L = delta_L_min; delta_L <= delta_L_max + 1e-10; delta_L += d_delta_L) {
        
        double L_tot = L_core + delta_L;
        int Nz = (int)round(L_tot / dz) + 1;
        double dz_eff = L_tot / (Nz - 1);
        int N_int = Nz - 2;
        
        double z_start = -L_core / 2.0;
        double z_end = L_core / 2.0;
        double z_min = -L_tot / 2.0;
        double n_bar = par.sigma_target / L_core;
        
        // Griglia e pesi
        vector<double> mesh(Nz), pesi(Nz - 1);
        for (int i = 0; i < Nz; ++i) mesh[i] = z_min + i * dz_eff;
        for (int i = 0; i < Nz - 1; ++i) pesi[i] = dz_eff;
        
        // Background e potenziale esterno
        vector<double> n_bg(Nz, 0.0), vext(Nz), n(Nz, 0.0);
        for (int i = 0; i < Nz; ++i) {
            double z = mesh[i];
            if (z >= z_start && z <= z_end) {
                n_bg[i] = n_bar;
                n[i] = n_bar;
            }
            vext[i] = v_ext(z, par.E, z_start, z_end, par.V0);
        }
        
        // Matrice cinetica
        vector<double> T_diag(N_int), T_offdiag(N_int - 1);
        costruisci_matrice_cinetica(mesh, T_diag, T_offdiag);
        
        // Variabili SCF
        vector<double> V_coul(Nz), V_xc(Nz), V_eff(N_int);
        vector<double> H_diag(N_int), H_offdiag(N_int - 1);
        vector<double> autovalori(N_int), autovettori, n_new(Nz);
        
        // Ciclo SCF
        for (int iter = 0; iter < par.max_iter; ++iter) {
            calcola_potenziale_coulomb(mesh, par, pesi, n, n_bg, V_coul);
            for (int i = 0; i < Nz; ++i) V_xc[i] = par.exc * v_xc(n[i]);
            for (int i = 0; i < N_int; ++i) V_eff[i] = vext[i+1] + V_coul[i+1] + V_xc[i+1];
            
            costruisci_hamiltoniana_KS(T_diag, T_offdiag, V_eff, H_diag, H_offdiag);
            diagonalizza_tridiagonale(H_diag, H_offdiag, autovalori, autovettori, N_int);
            
            double mu = calcola_energia_fermi(autovalori, par.sigma_target,
                            autovalori[0] - 1.0, autovalori[N_int-1] + 1.0, par.tol_mu, par.iter_max_mu);
            calcola_densita(autovalori, autovettori, mu, Nz, dz_eff, n_new);
            
            double err = calcola_errore_scf(pesi, n_new, n);
            applica_mixing(n, n_new, par.alpha);
            
            if (iter > 5 && err < par.tol_scf) break;
        }
        
        // Calcola spillout
        double spill_L, spill_R;
        double spill_tot = calcola_spillout_fraction(mesh, pesi, n, z_start, z_end, &spill_L, &spill_R);
        
        // Output
        cout << "dL=" << fixed << setprecision(1) << delta_L 
             << "  spill=" << setprecision(2) << spill_tot*100 << "%\n";
        
        out << fixed << setprecision(2) << delta_L << "  " 
            << spill_tot*100 << "  " << spill_L*100 << "  " << spill_R*100 << "\n";
    }
    
    out.close();
    cout << "\nOutput: sweep_deltaL_spillout.txt\n";
    return 0;
}