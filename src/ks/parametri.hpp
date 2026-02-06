#pragma once
#include <string>

// Struttura con tutti i parametri del sistema
struct Parameters {
    double L_tot = 30.0;
    double L_core = 20.0;
    double V0 = 0.0;
    double K_coul = 1.0;      
    double exc = 1.0;
    double sigma_target = 0.05;
    int    iter_max_mu = 200;
    double E = 0.0;
    double E_min = 0.0;
    double E_max = 1.0;
    double dE = 0.0001;
    double tol_spill = 0.001;

    // Parametri sweep Ltot
    int delta_L_min = 2;
    int delta_L_max = 40;
    double d_delta_L = 1.0;
    
    // Parametri sweep sigma
    double sigma_min = 0.02;
    double sigma_max = 0.30;
    double d_sigma = 0.02;
    
    int    Nz = 500;
    double eps = 1e-16;
    double tol_sigma = 1e-3;
    double tol_scf = 1e-8;
    double alpha = 0.01;
    double mu_min = -2.0;
    double mu_max = 2.0;
    double tol_mu = 1e-6;
    int    max_iter = 500;
};

// Funzioni di input/output parametri
bool leggi_input(const std::string& filename, Parameters& par);
void stampa_parametri(const Parameters& par);