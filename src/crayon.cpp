#include <vector>
#include <cmath>
#include "crayon.hpp"
#include "constantes.hpp"
#include "thomas.hpp"



std::vector<double> conduction_pastille(double q_lin, double T_surface, int M, const Parametres& p) {
    double R  = p.r_pastille;
    double k  = p.k_UO2;
    double dr = R / M;
    double q3 = q_lin / (pi * R * R);  

    std::vector<double> a(M), b(M), c(M), d(M);

    for (int j = 0; j < M; j++) {
        double ri = j * dr;        
        double ro = (j + 1) * dr;  

        double W_in  = k * ri / dr;
        double W_out = k * ro / dr;

        if (j == M - 1) {
            W_out = k * R / (dr / 2.);
        }

        a[j] = -W_in;
        b[j] = W_in + W_out;
        c[j] = -W_out;
        d[j] = q3 * (ro * ro - ri * ri) / 2.;  
    }


    c[M - 1] = 0.;
    d[M - 1] += k * R / (dr / 2.) * T_surface;

    return thomas(a, b, c, d);
}

void pas_pastille(std::vector<double>& T, double q_lin, double T_surface, double dt, const Parametres& p) {
    int M = T.size();
    double R = p.r_pastille;
    double k = p.k_UO2;
    double dr = R / M;
    double q3 = q_lin / (pi * R * R);

    std::vector<double> a(M), b(M), c(M), d(M);

    for (int j = 0; j < M; j++) {
        double ri = j * dr;
        double ro = (j + 1) * dr;

        double W_in = k * ri / dr;
        double W_out = k * ro / dr;
        if (j == M - 1) { W_out = k * R / (dr / 2.); }

        double C = p.rho_UO2 * p.cp_UO2 * (ro * ro - ri * ri) / 2.;

        a[j] = -W_in;
        b[j] = W_in + W_out + C / dt;
        c[j] = -W_out;
        d[j] = q3 * (ro * ro - ri * ri) / 2. + C / dt * T[j];
    }

    c[M - 1] = 0.;
    d[M - 1] += k * R / (dr / 2.) * T_surface;

    T = thomas(a, b, c, d);
}
