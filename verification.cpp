#include <iostream>
#include <cmath>
#include <vector>
#include "constantes.hpp"
#include "canal.hpp"
#include "cinetique.hpp"
#include "crayon.hpp"

double ecart(double code, double theorie) {
    return 100. * (code - theorie) / theorie;   
}

int main() {
    Parametres p;
    ParametresCinetique pc;

    std::cout << "===== VERIFICATION =====" << std::endl;

    // ---- Cas 1 : conduction dans la pastille ----
    double q_lin = 27440.;
    double T_surf = 500.;
    double dT_theorie = q_lin / (4. * pi * p.k_UO2);
    double dT_code = conduction_pastille(q_lin, T_surf, 10, p)[0] - T_surf;
    std::cout << "Cas 1 - Conduction pastille (T centre - T surface)" << std::endl;
    std::cout << "  theorie = " << dT_theorie << "  code = " << dT_code
              << "  ecart = " << ecart(dT_code, dT_theorie) << " %" << std::endl;

    // ---- Cas 2 : saut prompt ----
    double beta_tot = 0.;
    for (int i = 0; i < 6; i++) beta_tot += pc.beta_i[i];
    double rho = 0.1 * beta_tot;

    double n = 1.;
    std::vector<double> C(6);
    for (int i = 0; i < 6; i++) C[i] = pc.beta_i[i] / (pc.temps_generation * pc.lambda_i[i]);

    double dt = 0.001;
    for (int k = 0; k < 50; k++) pas_cinetique_6g(n, C, rho, dt, pc);   // t = 0.05 s

    double n_theorie = beta_tot / (beta_tot - rho);
    std::cout << "Cas 2 - Saut prompt (rho = 0.1 beta, t = 0.05 s)" << std::endl;
    std::cout << "  theorie = " << n_theorie << "  code = " << n
              << "  ecart = " << ecart(n, n_theorie) << " %" << std::endl;

    return 0;
}