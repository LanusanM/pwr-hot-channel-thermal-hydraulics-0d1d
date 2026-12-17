#include <cmath>
#include "couplage.hpp"
#include "constantes.hpp"

double temperature_surface_pastille(double T_eau, double q_lin, const Parametres& p) {
    double h = coefficient_echange(p);

    double T_gaine_ext = T_eau + q_lin / (2. * pi * p.r_gaine_ext * h);
    double T_gaine_int = T_gaine_ext + q_lin * std::log(p.r_gaine_ext / p.r_gaine_int) / (2. * pi * p.k_gaine);
    double T_surface = T_gaine_int + q_lin / (2. * pi * p.r_pastille * p.h_jeu);

    return T_surface;
}


std::vector<double> puissance_lineique(double n, const Parametres& p) {
    std::vector<double> w = poids_cosinus(p);
    double dz = p.H / p.N;

    std::vector<double> q_lin(p.N);
    for (int i = 0; i < p.N; i++) {
        q_lin[i] = n * p.puissance * w[i] / dz;
    }
    return q_lin;
}

