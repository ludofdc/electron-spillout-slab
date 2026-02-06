#include <vector>
#include <cmath>
#include <iostream>

#include "funzioni.hpp"

double calcola_pref() {
    return 2./(std::pow(3*M_PI*M_PI, 2./3.));
}

double calcola_Cx(const Parameters& par) {
    return -par.exc * std::pow(3/M_PI, 1./3.);
}

double v_exchange(double n, double Cx) {
    if (n <= 0) return 0.0;
    return Cx * std::pow(n, 1./3.);
}

// Integrazione col metodo dei trapezi su mesh non uniforme
// pesi_trapezi: vettore con i pesi w'_i ottimizzati (dimensione = mesh.size())
// f: vettore con i valori della funzione nei punti della mesh
// Formula efficiente: integral f(z) dz ≈ sum_i f(z_i) * w'_i
// dove w'_0 = w_0/2, w'_i = (w_{i-1} + w_i)/2 per i interni, w'_{N-1} = w_{N-2}/2
double integrale_trapezi(const std::vector<double>& pesi_trapezi,
                         const std::vector<double>& f) {
    double integrale = 0.0;
    int N = pesi_trapezi.size();  // N = mesh.size()

    for (int i = 0; i < N; ++i) {
        integrale += f[i] * pesi_trapezi[i];
    }

    return integrale;
}

// Calcola i pesi ottimizzati per il metodo dei trapezi
// Input: delta_z[i] = z[i+1] - z[i] (dimensione = mesh.size() - 1)
// Output: pesi_trapezi[i] = peso per f(z_i) (dimensione = mesh.size())
void calcola_pesi_trapezi(const std::vector<double>& delta_z,
                          std::vector<double>& pesi_trapezi) {
    int N = delta_z.size() + 1;  // numero di punti della mesh
    pesi_trapezi.resize(N);

    // Primo punto: w'_0 = w_0/2 = 0 nel mio caso
    pesi_trapezi[0] = 0.5 * delta_z[0];

    // Punti interni: w'_i = (w_{i-1} + w_i)/2
    for (int i = 1; i < N - 1; ++i) {
        pesi_trapezi[i] = 0.5 * (delta_z[i-1] + delta_z[i]);
    }

    // Ultimo punto: w'_{N-1} = w_{N-2}/2 = 0 nel mio caso
    pesi_trapezi[N-1] = 0.5 * delta_z[N-2];
}

double v_ext(double z, double E, double z_start, double z_end, double V0) {
    double V = E * z;
    double well = V0;
    if (z >= z_start && z <= z_end) return V;
    return V + well;
}

void calcola_potenziale_hartree(const std::vector<double>& mesh,
                                       const Parameters& par,
                                       const std::vector<double>& pesi,
                                       const std::vector<double>& n,
                                       const std::vector<double>& n_bg,
                                       std::vector<double>& VH) {
    int Nz = mesh.size();
    std::vector<double> integrando(Nz);
    
    for (int j = 0; j < Nz; ++j) {
        double z = mesh[j];
        
        // Costruisci integrando: (n(z') - n_bg(z'))|z - z'|
        for (int i = 0; i < Nz; ++i) {
            integrando[i] = (n[i] - n_bg[i]) * std::abs(z - mesh[i]);
        }
        
        // VH(z) = -2π int (n(z') - n̄)|z - z'| dz'
        VH[j] = -2.0 * par.K_coul * M_PI * integrale_trapezi(pesi, integrando);
    }
}


// Calcola spillout fraction
// Usa la formula efficiente dei trapezi: contributo di ogni punto = n[i] * pesi_trapezi[i]
double calcola_spillout(const std::vector<double>& mesh,
                        const std::vector<double>& pesi_trapezi,
                        const std::vector<double>& n,
                        double z_start, double z_end,
                        double* spill_left, double* spill_right) {
    int Nz = mesh.size();
    double sigma_left = 0.0, sigma_right = 0.0, sigma_tot = 0.0;

    for (int i = 0; i < Nz; ++i) {
        double contrib = n[i] * pesi_trapezi[i];
        sigma_tot += contrib;
        if (mesh[i] < z_start) sigma_left += contrib;
        else if (mesh[i] > z_end) sigma_right += contrib;
    }

    if (spill_left) *spill_left = (sigma_tot > 1e-15) ? sigma_left / sigma_tot : 0.0;
    if (spill_right) *spill_right = (sigma_tot > 1e-15) ? sigma_right / sigma_tot : 0.0;

    return (sigma_tot > 1e-15) ? (sigma_left + sigma_right) / sigma_tot : 0.0;
}

// Energia cinetica TF: T = (3/5) * (3π²)^(2/3) * integral n^(5/3) dz
double calcola_energia_cinetica_tf(const std::vector<double>& pesi,
                                    const std::vector<double>& n) {
    int Nz = n.size();
    std::vector<double> integrando(Nz);
    double coeff = (3.0/5.0) * pow(3.0 * M_PI * M_PI, 2.0/3.0);
    
    for (int i = 0; i < Nz; ++i) {
        if (n[i] > 0) {
            integrando[i] = coeff * pow(n[i], 5.0/3.0);
        } else {
            integrando[i] = 0.0;
        }
    }
    return integrale_trapezi(pesi, integrando);
}

// Energia Coulomb: E_coul = (1/2) * integral (n - n_bg) * V_H dz
double calcola_energia_coulomb_tf(const std::vector<double>& pesi,
                                   const std::vector<double>& n,
                                   const std::vector<double>& n_bg,
                                   const std::vector<double>& VH) {
    int Nz = n.size();
    std::vector<double> integrando(Nz);
    
    for (int i = 0; i < Nz; ++i) {
        integrando[i] = 0.5 * (n[i] - n_bg[i]) * VH[i];
    }
    return integrale_trapezi(pesi, integrando);
}

// Energia exchange: E_xc = (3/4) * Cx * integral n^(4/3) dz
double calcola_energia_xc_tf(const std::vector<double>& pesi,
                              const std::vector<double>& n,
                              double Cx) {
    int Nz = n.size();
    std::vector<double> integrando(Nz);
    
    for (int i = 0; i < Nz; ++i) {
        if (n[i] > 0) {
            integrando[i] = (3.0/4.0) * Cx * pow(n[i], 4.0/3.0);
        } else {
            integrando[i] = 0.0;
        }
    }
    return integrale_trapezi(pesi, integrando);
}

// Energia potenziale esterno
double calcola_energia_ext_tf(const std::vector<double>& pesi,
                               const std::vector<double>& vext,
                               const std::vector<double>& n) {
    int Nz = n.size();
    std::vector<double> integrando(Nz);
    
    for (int i = 0; i < Nz; ++i) {
        integrando[i] = vext[i] * n[i];
    }
    return integrale_trapezi(pesi, integrando);
}
