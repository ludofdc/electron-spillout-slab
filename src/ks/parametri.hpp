#pragma once
#include <string>

// Struttura con tutti i parametri del sistema
struct Parameters {
    double L_tot = 40.0;
    double L_core = 20.0;
    double V0 = 0.0;
    double K_coul = 1.0;      
    double exc = 1.0;
    double sigma_target = 0.1;
    double E = 0.0;

    // Parametri sweep E
    double E_min = 0.0;
    double E_max = 1.0;
    double dE = 0.0001;

    // Parametri sweep Ltot
    int delta_L_min = 2;
    int delta_L_max = 40;
    double d_delta_L = 1.0;
    
    // Parametri sweep sigma
    double sigma_min = 0.02;
    double sigma_max = 0.30;
    double d_sigma = 0.02;
    
    int    Nz = 650;
    double tol_scf = 1e-12;
    double alpha = 0.01;
    int    max_iter = 500;
};

// Funzioni di input/output parametri
bool leggi_input(const std::string& filename, Parameters& par);
void stampa_parametri(const Parameters& par);