#include "funzioni_ks.hpp"
#include <iostream>
#include <cmath>
#include <algorithm>
#include <cstring>

// Dichiarazione LAPACK per matrice tridiagonale simmetrica
extern "C" {
    // dstev: calcola autovalori e autovettori di una matrice simmetrica tridiagonale in double
    //
    // Argomenti della routine LAPACK dstev (double, symmetric tridiagonal):
    //   jobz : char
    //       'V' → calcola autovalori + autovettori
    //       'N' → calcola solo autovalori
    //   n : int
    //       Dimensione della matrice tridiagonale (N×N)
    //   d : double[N]
    //       Input  → elementi diagonali della matrice
    //       Output → autovalori ordinati in modo crescente
    //   e : double[N-1]
    //       Input  → elementi della sotto-diagonale
    //       Output → sovrascritti (non più utilizzabili)
    //   z : double[N×N]
    //       Output → autovettori: la colonna j è l’autovettore j-esimo
    //   ldz : int
    //       Leading dimension di Z (per matrici N×N vale ldz = N)
    //   work : double[max(1, 2*N - 2)]
    //       Array di lavoro temporaneo richiesto dalla routine
    //   info : int
    //       = 0  → successo
    //       > 0 → l’algoritmo non ha convergiuto

    void dstev_(char* jobz, int* n, double* d, double* e, 
                double* z, int* ldz, double* work, int* info);
}

double v_ext(double z, double E_field, double z_start, double z_end, double V0) {
    // Potenziale esterno = campo elettrico + buca di potenziale
    // V = E*z all'interno del core
    // V = E*z + V0 fuori dal core (se V0 > 0)
    double V = E_field * z;
    if (z < z_start || z > z_end) {
        V += V0;
    }
    return V;
}

void calcola_potenziale_coulomb(const std::vector<double>& mesh,
                                 const Parameters& par,
                                 const std::vector<double>& pesi,
                                 const std::vector<double>& n,
                                 const std::vector<double>& n_bg,
                                 std::vector<double>& V_coul) {
    // V_Coul(z) = -2*pi * K_coul * integral[(n(z') - n_bg(z')) * |z - z'|] dz'
    
    int Nz = mesh.size();
    std::vector<double> integrando(Nz);
    
    for (int j = 0; j < Nz; ++j) {
        double z = mesh[j];
        
        // Costruisci integrando: (n(z') - n_bg(z')) * |z - z'|
        for (int i = 0; i < Nz; ++i) {
            integrando[i] = (n[i] - n_bg[i]) * std::abs(z - mesh[i]);
        }
        
        // V_Coul(z) = -2*pi * K_coul * integral
        V_coul[j] = -2.0 * M_PI * par.K_coul * integrale_trapezi(pesi, integrando);
    }
}

// ============================================================
// SCAMBIO-CORRELAZIONE LDA (Perdew-Zunger)
// ============================================================

double eps_xc(double n_val) {
    // Energia di scambio-correlazione per particella, serve per calcolo energia
    
    if (n_val <= 1e-15) return 0.0;
    
    // rs = (3 / (4*pi*n))^(1/3)
    double rs = std::pow(3.0 / (4.0 * M_PI * n_val), 1.0/3.0);
    
    // === SCAMBIO (Slater) ===
    // eps_x = -0.4582 / rs
    double eps_x = -0.4582 / rs;
    
    // === CORRELAZIONE (Perdew-Zunger) ===
    double eps_c;
    
    // Parametri PZ
    const double gamma_PZ = -0.1423;  // E_Ha
    const double beta1_PZ = 1.0529;
    const double beta2_PZ = 0.3334;
    const double A_PZ = 0.0311;       // E_Ha
    const double B_PZ = -0.0475;       // E_Ha  
    const double C_PZ = 0.002;        // E_Ha
    const double D_PZ = -0.0116;      // E_Ha
    
    if (rs >= 1.0) {
        // rs >= 1: parametrizzazione con sqrt(rs)
        double sqrt_rs = std::sqrt(rs);
        eps_c = gamma_PZ / (1.0 + beta1_PZ * sqrt_rs + beta2_PZ * rs);
    } else {
        // rs < 1: parametrizzazione logaritmica
        double log_rs = std::log(rs);
        eps_c = A_PZ * log_rs + B_PZ + C_PZ * rs * log_rs + D_PZ * rs;
    }
    
    return eps_x + eps_c;
}

double v_xc(double n_val) {
    // Potenziale di scambio-correlazione LDA
    // v_xc = d(n * eps_xc)/dn = eps_xc + n * d(eps_xc)/dn
    // = eps_xc - (rs/3) * d(eps_xc)/d(rs)
    
    if (n_val <= 1e-15) return 0.0;
    
    double rs = std::pow(3.0 / (4.0 * M_PI * n_val), 1.0/3.0);
    
    // Parametri PZ come nel paper originale        // scritti come nella tesi
    const double gamma_PZ = -0.1423;                // -B_LDA
    const double beta1_PZ = 1.0529;                 //  C_LDA
    const double beta2_PZ = 0.3334;                 //  D_LDA
    const double A_PZ = 0.0311;                     //  F_LDA
    const double B_PZ = -0.048;                     // -E_LDA (0.0475)
    const double C_PZ = 0.002;                      //  H_LDA
    const double D_PZ = -0.0116;                    // -G_LDA
    
    // === SCAMBIO ===
    // v_x = (4/3) * eps_x = -4/3 * 0.4582 / rs = -0.6109 / rs
    double v_x = -4.0/3.0 * 0.4582 / rs;
    
    // === CORRELAZIONE ===
    double v_c;
    
    if (rs >= 1.0) {
        double sqrt_rs = std::sqrt(rs);
        double denom = 1.0 + beta1_PZ * sqrt_rs + beta2_PZ * rs;
        double eps_c = gamma_PZ / denom;
        // d(eps_c)/d(rs) = -gamma * (beta1/(2*sqrt(rs)) + beta2) / denom^2
        double d_eps_c = -gamma_PZ * (beta1_PZ / (2.0 * sqrt_rs) + beta2_PZ) / (denom * denom);
        v_c = eps_c - (rs / 3.0) * d_eps_c;
    } else {
        double log_rs = std::log(rs);
        double eps_c = A_PZ * log_rs + B_PZ + C_PZ * rs * log_rs + D_PZ * rs;
        // d(eps_c)/d(rs) = A/rs + C*log(rs) + C + D
        double d_eps_c = A_PZ / rs + C_PZ * log_rs + C_PZ + D_PZ;
        v_c = eps_c - (rs / 3.0) * d_eps_c;
    }
    
    return v_x + v_c;
}

// ============================================================
// COSTRUZIONE MATRICI
// ============================================================

void costruisci_matrice_cinetica(const std::vector<double>& mesh,
                                  std::vector<double>& T_diag,
                                  std::vector<double>& T_offdiag) {
    // Matrice cinetica: T = -hbar^2/(2m) * d^2/dz^2
    // Discretizzazione a 3 punti per derivata seconda:
    // d^2f/dz^2 ≈ (f_{i+1} - 2*f_i + f_{i-1}) / dz^2
    // La matrice agisce sui punti interni (1 a Nz-2), non sui bordi dove psi=0
    // Dimensione: (Nz-2) x (Nz-2)
    
    int N = mesh.size();
    int N_int = N - 2;  // Punti interni
    
    T_diag.resize(N_int);
    T_offdiag.resize(N_int - 1);
    
    // Per mesh uniforme: dz = mesh[1] - mesh[0]
    double dz = mesh[1] - mesh[0];
    double dz2 = dz * dz;
    
    // T = -0.5 * d^2/dz^2
    // Elementi diagonali: -0.5 * (-2/dz^2) = +1/dz^2
    for (int i = 0; i < N_int; ++i) {
        T_diag[i] = HBAR2_2M_KS * 2.0 / dz2;  // = 1.0 / dz^2 in u.a.
    }
    
    // Elementi off-diagonali: -0.5 * (1/dz^2) = -0.5/dz^2
    for (int i = 0; i < N_int - 1; ++i) {
        T_offdiag[i] = -HBAR2_2M_KS / dz2;  // = -0.5 / dz^2 in u.a.
    }
}

void costruisci_hamiltoniana_KS(const std::vector<double>& T_diag,
                                 const std::vector<double>& T_offdiag,
                                 const std::vector<double>& V_eff,
                                 std::vector<double>& H_diag,
                                 std::vector<double>& H_offdiag) {
    // H = T + V_eff
    // La matrice è tridiagonale simmetrica
    
    int N = T_diag.size();
    
    H_diag.resize(N);
    H_offdiag.resize(N - 1);
    
    // Elementi diagonali: T_ii + V_eff(z_i)
    for (int i = 0; i < N; ++i) {
        H_diag[i] = T_diag[i] + V_eff[i];
    }
    
    // Elementi off-diagonali: solo dalla parte cinetica
    for (int i = 0; i < N - 1; ++i) {
        H_offdiag[i] = T_offdiag[i];
    }
}

// ============================================================
// DIAGONALIZZAZIONE (LAPACK)
// ============================================================

void diagonalizza_tridiagonale(std::vector<double>& diag,
                                std::vector<double>& offdiag,
                                std::vector<double>& autovalori,
                                std::vector<double>& autovettori,
                                int N) {
    // Usa LAPACK dstev per diagonalizzare matrice tridiagonale simmetrica
    // Input:
    //   diag: elementi diagonali (N elementi)
    //   offdiag: elementi sotto-diagonali (N-1 elementi)
    // Output:
    //   autovalori: N autovalori ordinati
    //   autovettori: N*N elementi, autovettore i in colonna i
    
    autovalori.resize(N);
    autovettori.resize(N * N);
    
    // Copia diag e offdiag (LAPACK li modifica)
    std::vector<double> d = diag;
    std::vector<double> e = offdiag;
    e.resize(N);  // LAPACK vuole N elementi per e (l'ultimo non c'era)
    
    // dstev richiede array work con almeno 2N-2 elementi
    std::vector<double> work(2 * N - 2);
    
    char jobz = 'V';  // Calcola autovalori e autovettori
    int ldz = N;
    int info;
    
    // Matrice Z per autovettori
    std::vector<double> Z(N * N);
    
    //chiamata lapack
    dstev_(&jobz, &N, d.data(), e.data(), Z.data(), &ldz, work.data(), &info);
    
    if (info != 0) {
        std::cerr << "ERRORE: dstev fallita con info = " << info << std::endl;
        return;
    }
    
    // Copia autovalori
    autovalori = d;
    
    // Converti autovettori da dstev a C++ in autovettori[]
    // il vettore è lungo N*N e lo indicizzo io
    // Z[i + j*N] = elemento (i,j) in Fortran = autovettore j, componente i
    // autovettori[j*N + i] = autovettore j, componente i
    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < N; ++i) {
            autovettori[j * N + i] = Z[i + j * N];
        }
    }
}

double calcola_energia_fermi(const std::vector<double>& autovalori,
                              double sigma_target,
                              double mu_min, double mu_max,
                              double tol_mu, int max_iter) {
    // Calcolo diretto di mu usando la formula (123) della tesi:
    // In unità atomiche hbar^2/m_e = 1, quindi:
    //  mu = (1/n_lev) * (pi * sigma + sum_alpha' eps_alpha)
    //
    // dove n_lev è il numero di livelli occupati (con eps_alpha < mu)
    // e la somma sum_alpha' è su tutti i livelli occupati.
    //
    // Siccome per sapere quali livelli sono occupati serve mu, usiamo
    // un approccio iterativo: iniziamo assumendo un certo numero di livelli
    // e iteriamo fino a convergenza.
    
    int N = autovalori.size();
    
    // Gli autovalori sono ordinati in modo crescente.
    // Partiamo con una stima iniziale: assumiamo che tutti i livelli
    // sotto mu_max siano potenzialmente occupati.
    
    // Proviamo con un numero crescente di livelli occupati
    // finché la formula dà un mu consistente
    
    for (int n_lev = 1; n_lev <= N; ++n_lev) {
        // Somma degli autovalori dei primi n_lev livelli
        double sum_eps = 0.0;
        for (int alpha = 0; alpha < n_lev; ++alpha) {
            sum_eps += autovalori[alpha];
        }
        
        // Formula (123):
        double mu = (M_PI * sigma_target + sum_eps) / n_lev;
        
        // Verifica consistenza: mu deve essere tale che: 
        // - tutti i livelli alpha < n_lev abbiano eps_alpha < mu
        // - il livello n_lev ha eps_n_lev >= mu
        // ergo per μ deve valere ε_{n_lev -1} < μ <= ε_{n_lev}
        
        bool consistente = true;
        
        // Il livello n_lev-1 deve essere sotto mu
        if (autovalori[n_lev - 1] >= mu) {
            consistente = false;
        }
        
        // Il livello n_lev (se esiste) deve essere sopra o uguale a mu
        if (n_lev < N && autovalori[n_lev] < mu) {
            consistente = false;
        }
        
        if (consistente) {
            return mu;
        }
    }
    
    // Se arriviamo qui, tutti i livelli sono occupati
    // Questo non dovrebbe succedere per sistemi fisici sensati
    double sum_eps = 0.0;
    for (int alpha = 0; alpha < N; ++alpha) {
        sum_eps += autovalori[alpha];
    }
    return (M_PI * sigma_target + sum_eps) / N;
}

void calcola_densita(const std::vector<double>& autovalori,
                      const std::vector<double>& autovettori,
                      double mu, int Nz, double dz,
                      std::vector<double>& n) {
    // n(z) = (1/pi) * sum_alpha' (mu - eps_alpha) * |psi_alpha(z)|^2
    // autovettori è un array: autovettori[alpha * N_int + i]
    // dove N_int = Nz - 2 (punti interni)
    // La densità n ha Nz punti, con n[0] = n[Nz-1] = 0 (bordi)
    
    int N_int = Nz - 2;
    n.assign(Nz, 0.0);
    
    for (int alpha = 0; alpha < N_int; ++alpha) {
        if (autovalori[alpha] < mu) {
            double weight = (mu - autovalori[alpha]) / M_PI;
            
            for (int i = 0; i < N_int; ++i) {
                double psi = autovettori[alpha * N_int + i];
                // n[i+1] perché i punti interni vanno da 1 a Nz-2
                n[i + 1] += weight * psi * psi;
            }
        } else {
            break;
        }
    }
    
    for (int i = 0; i < Nz; ++i) {
        n[i] /= dz;
    }
}

double calcola_errore_scf(const std::vector<double>& pesi,
                           const std::vector<double>& n_new,
                           const std::vector<double>& n_old) {
    // Errore = integral (n_new - n_old)^2 dz
    
    int Nz = n_new.size();
    std::vector<double> diff_sq(Nz);
    
    for (int i = 0; i < Nz; ++i) {
        double diff = n_new[i] - n_old[i];
        diff_sq[i] = diff * diff;
    }
    
    return integrale_trapezi(pesi, diff_sq);
}

void applica_mixing(std::vector<double>& n_old,
                     const std::vector<double>& n_new,
                     double alpha) {
    // n = (1 - alpha) * n_old + alpha * n_new
    
    int Nz = n_old.size();
    for (int i = 0; i < Nz; ++i) {
        n_old[i] = (1.0 - alpha) * n_old[i] + alpha * n_new[i];
    }
}

// ============================================================
// ENERGIE
// ============================================================

double calcola_energia_cinetica(const std::vector<double>& autovalori,
                                 const std::vector<double>& autovettori,
                                 const std::vector<double>& mesh,
                                 double mu, int Nz) {
    
    int N_int = Nz - 2;
    double dz = mesh[1] - mesh[0];
    
    double T_ks = 0.0;
    
    for (int alpha = 0; alpha < N_int; ++alpha) {
        if (autovalori[alpha] < mu) {
            double delta_mu = mu - autovalori[alpha];
            
            // Calcola <psi_alpha | -d^2/dz^2 | psi_alpha> usando differenze finite
            // -d^2psi/dz^2 ≈ -(psi_{i+1} - 2*psi_i + psi_{i-1}) / dz^2
            // e poi sommo psi_i * (-d^2psi/dz^2)_i sui punti interni della griglia.
            double kz2_expect = 0.0;
            double dz2 = dz * dz;
            
            for (int i = 0; i < N_int; ++i) {
                double psi_i = autovettori[alpha * N_int + i];
                double psi_im1 = (i > 0) ? autovettori[alpha * N_int + (i-1)] : 0.0;
                double psi_ip1 = (i < N_int - 1) ? autovettori[alpha * N_int + (i+1)] : 0.0;
                
                double d2psi = -(psi_ip1 - 2.0 * psi_i + psi_im1) / dz2;
                kz2_expect += psi_i * d2psi;  // * dz per integrale, ma /dz per normalizzazione
            }
            // kz2_expect già contiene il fattore giusto dalla normalizzazione LAPACK
            
            // Formula 4.12: (1/2pi) * [(mu - eps)^2 + (mu - eps) * <kz^2>]
            // dove <kz^2> = 2 * <T> = 2 * <psi|-0.5*d^2/dz^2|psi>
            // = <psi|-d^2/dz^2|psi> = kz2_expect / dz (per normalizzazione)
            
            T_ks += (delta_mu * delta_mu + delta_mu * kz2_expect) / (2.0 * M_PI);
        }
    }
    
    return T_ks;
}

double calcola_energia_coulomb(const std::vector<double>& mesh,
                                const std::vector<double>& pesi,
                                const std::vector<double>& n,
                                const std::vector<double>& n_bg,
                                const std::vector<double>& V_coul) {
    // E_Coul/A = (1/2) * integral n(z) * V_coul(z) dz

    int Nz = mesh.size();
    std::vector<double> integrando(Nz);
    
    for (int i = 0; i < Nz; ++i) {
        integrando[i] = 0.5 * (n[i] - n_bg[i]) * V_coul[i];
    }
    
    return integrale_trapezi(pesi, integrando);
}

double calcola_energia_ext(const std::vector<double>& pesi,
                            const std::vector<double>& vext,
                            const std::vector<double>& n) {
    // E_ext/A = integral v_ext(z) * n(z) dz
    
    int Nz = vext.size();
    std::vector<double> integrando(Nz);
    
    for (int i = 0; i < Nz; ++i) {
        integrando[i] = vext[i] * n[i];
    }
    
    return integrale_trapezi(pesi, integrando);
}

double calcola_energia_xc(const std::vector<double>& pesi,
                           const std::vector<double>& n) {
    // E_xc/A = integral eps_xc(n(z)) * n(z) dz
    
    int Nz = n.size();
    std::vector<double> integrando(Nz);
    
    for (int i = 0; i < Nz; ++i) {
        integrando[i] = eps_xc(n[i]) * n[i];
    }
    
    return integrale_trapezi(pesi, integrando);
}

// ============================================================
// UTILITIES
// ============================================================

double integrale_trapezi(const std::vector<double>& pesi,
                          const std::vector<double>& f) {
    // Integrazione col metodo dei trapezi su mesh non uniforme
    // pesi[i] = mesh[i+1] - mesh[i]
    
    double integrale = 0.0;
    int N = pesi.size();
    
    for (int i = 0; i < N; ++i) {
        integrale += 0.5 * (f[i] + f[i+1]) * pesi[i];
    }
    
    return integrale;
}

int conta_bande_occupate(const std::vector<double>& autovalori, double mu) {
    int count = 0;
    for (size_t i = 0; i < autovalori.size(); ++i) {
        if (autovalori[i] < mu) ++count;
    }
    return count;
}

double calcola_spillout_fraction(const std::vector<double>& mesh,
                                  const std::vector<double>& pesi,
                                  const std::vector<double>& n,
                                  double z_start, double z_end,
                                  double* spillout_left,
                                  double* spillout_right) {
    // Calcola la frazione di carica fuori dalla regione del jellium
    // spillout_fraction = (sigma_left + sigma_right) / sigma_tot
    
    int Nz = mesh.size();
    
    double sigma_left = 0.0;
    double sigma_right = 0.0;
    double sigma_tot = 0.0;
    
    for (int i = 0; i < Nz - 1; ++i) {
        double z_mid = 0.5 * (mesh[i] + mesh[i + 1]);
        double contrib = 0.5 * (n[i] + n[i + 1]) * pesi[i];
        
        sigma_tot += contrib;
        
        if (z_mid < z_start) {
            sigma_left += contrib;
        } else if (z_mid > z_end) {
            sigma_right += contrib;
        }
    }
    
    // Restituisci spillout separati se richiesto
    if (spillout_left != nullptr) {
        *spillout_left = (sigma_tot > 1e-15) ? sigma_left / sigma_tot : 0.0;
    }
    if (spillout_right != nullptr) {
        *spillout_right = (sigma_tot > 1e-15) ? sigma_right / sigma_tot : 0.0;
    }
    
    // Spillout totale
    double spillout_total = (sigma_tot > 1e-15) ? (sigma_left + sigma_right) / sigma_tot : 0.0;
    
    return spillout_total;
}
