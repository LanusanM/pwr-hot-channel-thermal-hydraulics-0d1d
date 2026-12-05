#pragma once

struct ParametresCinetique {
    double beta = 0.0065; // fraction de neutrons retardés
    double lambda_prec = 0.08; // décroissance des précurseurs
    double temps_generation = 2e-5; // temps de vie d'un neutron
};



double puissance_finale(double rho, double t_final, double dt, const ParametresCinetique& pc);
double puissance_finale_implicite(double rho, double t_final, double dt, const ParametresCinetique& pc);

