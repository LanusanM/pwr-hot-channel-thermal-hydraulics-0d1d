#include <vector>
#include <cmath>
#include "canal.hpp"
#include "constantes.hpp"
#include "eau.hpp"


double temperature_sortie(const Parametres& p) {
    return p.T_entree + p.puissance / (p.debit*p.cp);
}


std::vector<double> profil_temperature(const Parametres& p) {

    std::vector<double> T(p.N+1);

    T[0] = p.T_entree;
    for (int i = 0; i < p.N ;i++ ){
        T[i+1] = T[i] + (p.puissance/p.N) / (p.debit*p.cp);
    }

    return T;

}


std::vector<double> profil_temperature_cosinus(const Parametres& p) {
    std::vector<double> T(p.N+1);
    std::vector<double> w(p.N);

    double somme = 0.;
    for (int i = 0; i < p.N ; i++){
        double z = (i+0.5) * p.H/p.N;
        w[i] = cos(pi * (z-p.H/2)/p.H);
        somme += w[i] ;
    }

    T[0]= p.T_entree;
    for (int i = 0; i < p.N ; i++){
        T[i+1] = T[i] +(p.puissance * w[i] / somme ) / (p.debit*p.cp);
    }

    return T;
}


std::vector<double> poids_cosinus(const Parametres& p){
    std::vector<double> w(p.N);

    double somme = 0.;
    for (int i = 0; i < p.N ; i++){
        double z = (i+0.5) * p.H/p.N;
        w[i] = cos(pi * (z-p.H/2)/p.H);
        somme += w[i] ;
    }

    for (int i = 0; i < p.N ; i++){
        w[i] = w[i]/somme;
    }

    return w;

}


std::vector<double> profil_temperature_gaine(const std::vector<double>& T, const Parametres& p){
    std::vector<double> w = poids_cosinus(p);
    double dz = p.H/p.N;
    double surface =  pi * p.D * dz ;
    std::vector<double> T_gaine(p.N);

    for (int i = 0; i < p.N; i++) {
        double P_maille = p.puissance * w[i] ;
        double q = P_maille / surface ;
        double T_eau = (T[i]+T[i+1])/2;
        T_gaine[i] = T_eau + q / coefficient_echange(p) ;
    }
    return T_gaine;
}


std::vector<double> profil_temperature_centre(const std::vector<double>& T_gaine, const Parametres& p) {
    std::vector<double> w = poids_cosinus(p);
    double dz = p.H / p.N;
    std::vector<double> T_centre(p.N);

    for (int i = 0; i < p.N; i++) {
        double q_lin = p.puissance * w[i] / dz;  // puissance linéique [W/m]

        double dT_gaine    = q_lin * std::log(p.r_gaine_ext / p.r_gaine_int) / (2. * pi * p.k_gaine);
        double dT_jeu      = q_lin / (2. * pi * p.r_pastille * p.h_jeu);
        double dT_pastille = q_lin / (4. * pi * p.k_UO2);

        T_centre[i] = T_gaine[i] + dT_gaine + dT_jeu + dT_pastille;
    }
    return T_centre;
}


double coefficient_echange(const Parametres& p){
    double A = p.pas*p.pas - pi * p.D*p.D /4;
    double Dh = (4*A) / (pi*p.D);
    double G = p.debit / A;
    double Re = G*Dh / p.mu;
    double Pr = p.cp*p.mu / p.k_eau;
    double Nu = 0.023 *std::pow(Re, 0.8)* std::pow(Pr, 0.4);
    double h = Nu * p.k_eau / Dh;

    return h;
}

double section_passage(const Parametres& p) {
    return p.pas * p.pas - pi * p.D * p.D / 4.;
}


void pas_canal(std::vector<double>& T, double puissance, double dt, const Parametres& p) {
    std::vector<double> w = poids_cosinus(p);
    double dz = p.H / p.N;

    double T_dessous = p.T_entree;  
    for (int i = 0; i < p.N; i++) {
        // propriétés IF97 à la température actuelle de la maille
        double rho_i = masse_volumique(T[i], p.pression);
        double cp_i  = capacite_thermique(T[i], p.pression);

        double M = rho_i * section_passage(p) * dz * cp_i; 
        double cp_F = capacite_thermique((T_dessous + T[i]) / 2., p.pression);
        double F = p.debit * cp_F;                          

        double q = puissance * w[i];  
        T[i] = (M / dt * T[i] + F * T_dessous + q) / (M / dt + F);
        T_dessous = T[i];
    }
}