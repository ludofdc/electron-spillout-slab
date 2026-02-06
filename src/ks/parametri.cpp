#include "parametri.hpp"
#include <iostream>
#include <fstream>
#include <sstream>

bool leggi_input(const std::string& filename, Parameters& par) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cout << "Errore: impossibile aprire " << filename << std::endl;
        return false;
    }

    std::string line, key;
    double value;

    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;

        std::istringstream iss(line);
        iss >> key >> value;

        if (key == "L_tot") par.L_tot = value;
        else if (key == "L_core") par.L_core = value;
        else if (key == "sigma_target") par.sigma_target = value;
        else if (key == "iter_max_mu") par.iter_max_mu = (int)value;
        else if (key == "K_coul") par.K_coul = value;
        else if (key == "exc") par.exc = value;
        else if (key == "V0") par.V0 = value;
        else if (key == "E") par.E = value;
        else if (key == "E_min") par.E_min = value;
        else if (key == "E_max") par.E_max = value;
        else if (key == "dE") par.dE = value;
        else if (key == "delta_L_min") par.delta_L_min = value;
        else if (key == "delta_L_max") par.delta_L_max = value;
        else if (key == "d_delta_L") par.d_delta_L = value;        
        else if (key == "tol_spill") par.tol_spill = value;
        else if (key == "sigma_min") par.sigma_min = value;
        else if (key == "sigma_max") par.sigma_max = value;
        else if (key == "d_sigma") par.d_sigma = value;
        else if (key == "Nz") par.Nz = (int)value;
        else if (key == "eps") par.eps = value;
        else if (key == "tol_sigma") par.tol_sigma = value;
        else if (key == "tol_scf") par.tol_scf = value;
        else if (key == "alpha") par.alpha = value;
        else if (key == "mu_min") par.mu_min = value;
        else if (key == "mu_max") par.mu_max = value;
        else if (key == "tol_mu") par.tol_mu = value;
        else if (key == "max_iter") par.max_iter = (int)value;
    }
    return true;
}

void stampa_parametri(const Parameters& par) {
    std::cout << "=== Parametri del sistema ===\n";
    std::cout << "L_tot        = " << par.L_tot << "\n";
    std::cout << "L_core       = " << par.L_core << "\n";
    std::cout << "V0           = " << par.V0 << "\n";
    std::cout << "K_coul       = " << par.K_coul << "\n";
    std::cout << "exc          = " << par.exc << "\n";
    std::cout << "sigma_target = " << par.sigma_target << "\n";
    std::cout << "E            = " << par.E << "\n";
    std::cout << "Nz           = " << par.Nz << "\n";
    std::cout << "eps          = " << par.eps << "\n";
    std::cout << "alpha        = " << par.alpha << "\n";
    std::cout << "tol_scf      = " << par.tol_scf << "\n";
    std::cout << "tol_sigma    = " << par.tol_sigma << "\n";
    std::cout << "mu_min       = " << par.mu_min << "\n";
    std::cout << "mu_max       = " << par.mu_max << "\n";
    std::cout << "iter_max_mu  = " << par.iter_max_mu << "\n";
    std::cout << "max_iter     = " << par.max_iter << "\n";
}