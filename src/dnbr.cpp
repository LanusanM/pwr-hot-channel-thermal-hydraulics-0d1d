#include <vector>
#include <cmath>
#include "constantes.hpp"
#include "canal.hpp"


double flux_critique_W3(double x_e, const Parametres& p) {
    double P = p.pression;                         
    double A = section_passage(p);
    double G = p.debit / A;                         
    double Dh = 4. * A / (pi * p.D);                
    double h_in = p.h_f + p.cp / 1000. * (p.T_entree - p.T_sat);   

    double F1 = (2.022 - 0.06238 * P) + (0.1722 - 0.01427 * P) * std::exp((18.177 - 0.5987 * P) * x_e);
    double F2 = (0.1484 - 1.596 * x_e + 0.1729 * x_e * std::fabs(x_e)) * 2.326 * G + 3271.;
    double F3 = 1.157 - 0.869 * x_e;
    double F4 = 0.2664 + 0.8357 * std::exp(-124.1 * Dh);
    double F5 = 0.8258 + 0.0003413 * (p.h_f - h_in);

    return F1 * F2 * F3 * F4 * F5 * 1000.;          
}