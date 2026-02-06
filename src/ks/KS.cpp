#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <iomanip>

#include "parametri.hpp"
#include "funzioni_ks.hpp"

// utilizzeremo griglia uniforme perché lapack lo richiede 
// le psi sono lisce ai bordi e di conseguenza la densità

using namespace std;

int main() {
    cout << "\n";
    cout << "================================================\n";
    cout << "  KOHN-SHAM DFT - GAS ELETTRONICO CONFINATO\n";
    cout << "  (Jellium finito in buca infinita)\n";
    cout << "================================================\n\n";

    // 1) Leggi parametri
    Parameters par;
    if (!leggi_input("input_ks.txt", par)) return 1;
    stampa_parametri(par);

    // 2) Costruzione griglia
    // Dominio: [-L_tot/2, +L_tot/2] con jellium in [-L_core/2, +L_core/2]
    double z_start = -par.L_core / 2.0;  // Inizio jellium
    double z_end   =  par.L_core / 2.0;  // Fine jellium
    double z_min   = -par.L_tot / 2.0;   // Bordo sinistro dominio
    double z_max   =  par.L_tot / 2.0;   // Bordo destro dominio
    
    double dz = par.L_tot / (par.Nz - 1);
    
    vector<double> mesh(par.Nz);
    for (int i = 0; i < par.Nz; ++i) {
        mesh[i] = z_min + i * dz;
    }
    
    // Pesi per integrazione trapezi
    vector<double> pesi(par.Nz - 1);
    for (int i = 0; i < par.Nz - 1; ++i) {
        pesi[i] = mesh[i + 1] - mesh[i];
    }

    cout << "\n=== Griglia ===\n";
    cout << "z_min (bordo dominio) = " << z_min << " a0\n";
    cout << "z_max (bordo dominio) = " << z_max << " a0\n";
    cout << "z_start (jellium)     = " << z_start << " a0\n";
    cout << "z_end (jellium)       = " << z_end << " a0\n";
    cout << "dz                    = " << dz << " a0\n";
    cout << "Nz                    = " << par.Nz << "\n";
    cout << "Punti interni (matrice) = " << par.Nz - 2 << "\n";

    // 3) Inizializzazione
    int N_interni = par.Nz - 2;  // Punti per la matrice (esclusi i bordi)
    
    // Densità media del jellium
    double n_bar = par.sigma_target / par.L_core;
    cout << "\nn_bar (densità jellium) = " << n_bar << " a0^-3\n";
    
    // Background di carica positiva (jellium)
    vector<double> n_bg(par.Nz, 0.0);
    for (int i = 0; i < par.Nz; ++i) {
        double z = mesh[i];
        if (z >= z_start && z <= z_end) {
            n_bg[i] = n_bar;
        }
    }
    
    // Potenziale esterno v_ext(z) = E*z (+ V0 fuori dal core se V0 > 0)
    vector<double> vext(par.Nz);
    for (int i = 0; i < par.Nz; ++i) {
        vext[i] = v_ext(mesh[i], par.E, z_start, z_end, par.V0);
    }
    
    // Densità elettronica iniziale (uniforme nel core)
    vector<double> n(par.Nz, 0.0);
    for (int i = 0; i < par.Nz; ++i) {
        double z = mesh[i];
        if (z >= z_start && z <= z_end) {
            n[i] = n_bar;
        }
    }
    
    // Costruisci matrice cinetica (costante durante SCF)
    vector<double> T_diag(N_interni);
    vector<double> T_offdiag(N_interni - 1);
    costruisci_matrice_cinetica(mesh, T_diag, T_offdiag);
    
    cout << "\n=== Inizio ciclo SCF ===\n";
    
    // Variabili per SCF
    vector<double> V_coul(par.Nz, 0.0);
    vector<double> V_xc(par.Nz, 0.0);
    vector<double> V_eff(N_interni, 0.0);
    vector<double> H_diag(N_interni);
    vector<double> H_offdiag(N_interni - 1);
    vector<double> autovalori(N_interni);
    vector<double> autovettori;
    vector<double> n_new(par.Nz, 0.0);
    
    double mu = 0.0;
    double err_scf = 1.0;
    int iter;
    
    // ==========================================
    // CICLO SCF AUTOCONSISTENTE
    // ==========================================
    for (iter = 0; iter < par.max_iter; ++iter) {
        
        // 1. Calcola potenziale di Coulomb dalla densità corrente
        calcola_potenziale_coulomb(mesh, par, pesi, n, n_bg, V_coul);
        
        // 2. Calcola potenziale xc dalla densità corrente
        for (int i = 0; i < par.Nz; ++i) {
            V_xc[i] = par.exc * v_xc(n[i]);
        }
        
        // 3. Costruisci potenziale efficace V_eff = v_ext + V_coul + V_xc
        for (int i = 0; i < N_interni; ++i) {
            V_eff[i] = vext[i + 1] + V_coul[i + 1] + V_xc[i + 1];
        }
        
        // 4. Costruisci Hamiltoniana KS
        costruisci_hamiltoniana_KS(T_diag, T_offdiag, V_eff, H_diag, H_offdiag);
        
        // 5. Diagonalizza
        diagonalizza_tridiagonale(H_diag, H_offdiag, autovalori, autovettori, N_interni);
        
        // 6. Calcola energia di Fermi per avere sigma_target
        mu = calcola_energia_fermi(autovalori, par.sigma_target,
                                    autovalori[0] - 1.0,              // mu_min sotto il primo livello
                                    autovalori[N_interni - 1] + 1.0,  // mu_max sopra l'ultimo
                                    par.tol_mu, par.iter_max_mu);
        
        // 7. Calcola nuova densità
        calcola_densita(autovalori, autovettori, mu, par.Nz, dz, n_new);
        
        // 8. Calcola errore SCF
        err_scf = calcola_errore_scf(pesi, n_new, n);
        
        // 9. Mixing
        applica_mixing(n, n_new, par.alpha);
        
        /*
        // Debug ogni 100 iterazioni
        if (iter % 100 == 0 || iter < 10) {
            double sigma_calc = integrale_trapezi(pesi, n);
            int n_bande = conta_bande_occupate(autovalori, mu);
            cout << "iter " << setw(4) << iter 
                 << " | err = " << scientific << setprecision(3) << err_scf
                 << " | mu = " << fixed << setprecision(4) << mu
                 << " | sigma = " << setprecision(4) << sigma_calc
                 << " | bande = " << n_bande << endl;
        }
        */
        
        // 10. Verifica convergenza
        if (iter > 5 && err_scf < par.tol_scf) {
            cout << "\n*** SCF CONVERGENZA raggiunta in " << iter << " iterazioni ***\n";
            cout << "Errore finale: " << scientific << err_scf << endl;
            break;
        }
    }
    
    if (iter >= par.max_iter) {
        cout << "\n!!! Warning: SCF non convergente dopo " << par.max_iter << " iterazioni !!!\n";
    }

    // ==========================================
    // CALCOLO ENERGIE
    // ==========================================
    cout << "\n=== Risultati finali ===\n";
    
    double sigma_finale = integrale_trapezi(pesi, n);
    int n_bande_occ = conta_bande_occupate(autovalori, mu);
    
    cout << "Energia di Fermi mu = " << mu << " Ha\n";
    cout << "sigma calcolata     = " << sigma_finale << " a0^-2\n";
    cout << "sigma target        = " << par.sigma_target << " a0^-2\n";
    cout << "Bande occupate      = " << n_bande_occ << "\n";
    
    // Stampa primi autovalori
    cout << "\nPrimi autovalori (Ha):\n";
    for (int i = 0; i < min(10, N_interni); ++i) {
        cout << "  eps[" << i << "] = " << autovalori[i];
        if (autovalori[i] < mu) cout << " (occupato)";
        cout << endl;
    }
    
    // Energie
    double E_kin = calcola_energia_cinetica(autovalori, autovettori, mesh, mu, par.Nz);
    double E_coul = calcola_energia_coulomb(mesh, pesi, n, n_bg, V_coul);
    double E_ext = calcola_energia_ext(pesi, vext, n);
    double E_xc = calcola_energia_xc(pesi, n);
    double E_tot = E_kin + E_coul + E_ext + E_xc;
    
    cout << "\n=== Energie (per unità di superficie) ===\n";
    cout << "E_cinetica  = " << E_kin << " Ha/a0^2\n";
    cout << "E_coulomb   = " << E_coul << " Ha/a0^2\n";
    cout << "E_ext       = " << E_ext << " Ha/a0^2\n";
    cout << "E_xc        = " << E_xc << " Ha/a0^2\n";
    cout << "------------------------\n";
    cout << "E_totale    = " << E_tot << " Ha/a0^2\n";

    // ==========================================
    // OUTPUT SU FILE
    // ==========================================
    ofstream out("output_ks.txt");
    out << "# Kohn-Sham DFT output\n";
    out << "# sigma_target = " << par.sigma_target << " a0^-2\n";
    out << "# E = " << par.E << " Ha/a0\n";
    out << "# mu = " << mu << " Ha\n";
    out << "# E_tot = " << E_tot << " Ha/a0^2\n";
    out << "# Colonne: z  n(z)  n_bg(z)  V_ext(z)  V_coul(z)  V_xc(z)  V_eff(z)\n";
    
    for (int i = 0; i < par.Nz; ++i) {
        double V_eff_i = vext[i] + V_coul[i] + V_xc[i];
        out << mesh[i] << "  " << n[i] << "  " << n_bg[i] << "  " 
            << vext[i] << "  " << V_coul[i] << "  " << V_xc[i] << "  "
            << V_eff_i << endl;
    }
    out.close();
    
    // Output autofunzioni
    ofstream out_psi("autofunzioni_ks.txt");
    out_psi << "# Autofunzioni KS\n";
    out_psi << "# Colonne: z  |psi_0|^2  |psi_1|^2  |psi_2|^2  ...\n";
    
    int n_psi_out = min(10, N_interni);  // Stampa max 10 autofunzioni
    for (int i = 0; i < par.Nz; ++i) {
        out_psi << mesh[i];
        for (int alpha = 0; alpha < n_psi_out; ++alpha) {
            double psi_sq = 0.0;
            if (i > 0 && i < par.Nz - 1) {
                double psi = autovettori[alpha * N_interni + (i - 1)];
                psi_sq = psi * psi;
            }
            out_psi << "  " << psi_sq;
        }
        out_psi << endl;
    }
    out_psi.close();
    
    // Output autovalori
    ofstream out_eig("eigenvalues.txt");
    out_eig << "# Autovalori KS (Ha)\n";
    out_eig << "# mu = " << mu << " Ha\n";
    out_eig << "# Colonna: epsilon_alpha\n";
    out_eig << scientific << setprecision(12);
    for (int i = 0; i < N_interni; ++i) {
        out_eig << autovalori[i] << endl;
    }
    out_eig.close();

    cout << "\nOutput scritti in:\n";
    cout << "  - output_ks.txt (densità e potenziali)\n";
    cout << "  - autofunzioni_ks.txt (|ψ_α|²)\n";
    cout << "  - eigenvalues.txt (autovalori)\n";

    return 0;
}