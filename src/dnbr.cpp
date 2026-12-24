#include <vector>
#include <cmath>
#include "constantes.hpp"
#include "canal.hpp"
#include "couplage.hpp"
#include "eau.hpp"


double flux_critique_W3(double x_e, const Parametres& p) {
    double P = p.pression;                         
    double A = section_passage(p);
    double G = p.debit / A;                         
    double Dh = 4. * A / (pi * p.D);                
    double h_in = enthalpie(p.T_entree, p.pression) / 1000.;   // kJ/kg, IF97

    double F1 = (2.022 - 0.06238 * P) + (0.1722 - 0.01427 * P) * std::exp((18.177 - 0.5987 * P) * x_e);
    double F2 = (0.1484 - 1.596 * x_e + 0.1729 * x_e * std::fabs(x_e)) * 2.326 * G + 3271.;
    double F3 = 1.157 - 0.869 * x_e;
    double F4 = 0.2664 + 0.8357 * std::exp(-124.1 * Dh);
    double F5 = 0.8258 + 0.0003413 * (p.h_f - h_in);

    return F1 * F2 * F3 * F4 * F5 * 1000.;          
}


double dnbr_min(const EtatCoeur& etat, const Parametres& p) {
    std::vector<double> q_lin = puissance_lineique(etat.n, p);
    double dnbr_minimum = 1e9;  

    for (int i = 0; i < p.N; i++) {
        double T_entree_maille;
        if (i == 0) {
            T_entree_maille = p.T_entree;
        } else {
            T_entree_maille = etat.T_canal[i - 1];
        }
        double T_eau = (T_entree_maille + etat.T_canal[i]) / 2.;

        double h = enthalpie(T_eau, p.pression) / 1000.;   // kJ/kg, IF97
        double x_e = (h - p.h_f) / p.h_fg;

        double q_flux = q_lin[i] / (pi * p.D);

        double dnbr = flux_critique_W3(x_e, p) / q_flux;
        if (dnbr < dnbr_minimum) {
            dnbr_minimum = dnbr;
        }
    }
    return dnbr_minimum;
}