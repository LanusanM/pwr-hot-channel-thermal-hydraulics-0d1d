#include <cmath>
#include "couplage.hpp"
#include "constantes.hpp"
#include "cinetique.hpp"
#include "canal.hpp"
#include "crayon.hpp"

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



EtatCoeur etat_initial(int M, const Parametres& p, const ParametresCinetique& pc){
    double n = 1.;
    double C = pc.beta / (pc.temps_generation * pc.lambda_prec);

    std::vector<double> profil_init = profil_temperature_cosinus(p);
    std::vector<double> T_canal(profil_init.begin() + 1, profil_init.end());

    std::vector<double> q_lin = puissance_lineique(n, p);
    std::vector<std::vector<double>> T_pastille(p.N);   

    for (int i = 0; i< M ; i++) {
        double T_entree_maille;
        if (i == 0) {
            T_entree_maille = p.T_entree;
        } else {
            T_entree_maille = T_canal[i - 1];
        }
        double T_eau = (T_entree_maille + T_canal[i]) / 2.;  
        double T_surf = temperature_surface_pastille(T_eau, q_lin[i], p);
        T_pastille[i] = conduction_pastille(q_lin[i], T_surf, M, p);
    }   

    EtatCoeur etat;
    etat.n = n;
    etat.C = C;
    etat.T_canal = T_canal;
    etat.T_pastille = T_pastille;
    return etat;
}

