#include <vector>
#include <cmath>
#include "canal.hpp"
#include "constantes.hpp"


double temperature_sortie(double T_entree, double puissance, double debit, double cp) {
    return T_entree + puissance / (debit*cp);
}


std::vector<double> profil_temperature(double T_entree, double puissance, double debit, double cp, int N) {
    std::vector<double> T(N+1);

    T[0] = T_entree;
    for (int i = 0; i < N ;i++ ){
        T[i+1] = T[i] + (puissance/N) / (debit*cp);
    }

    return T;

}

std::vector<double> profil_temperature_cosinus(double T_entree, double puissance, double debit, double cp, double H, int N) {
    std::vector<double> T(N+1);
    std::vector<double> w(N);

    double somme = 0.;
    for (int i = 0; i < N ; i++){
        double z = (i+0.5) * H/N;
        w[i] = cos(pi * (z-H/2)/H);
        somme += w[i] ;
    }

    T[0]= T_entree;
    for (int i = 0; i < N ; i++){
        T[i+1] = T[i] +(puissance * w[i] / somme ) / (debit*cp);
    }

    return T;
}

std::vector<double> poids_cosinus(double H, int N){
    std::vector<double> w(N);

    double somme = 0.;
    for (int i = 0; i < N ; i++){
        double z = (i+0.5) * H/N;
        w[i] = cos(pi * (z-H/2)/H);
        somme += w[i] ;
    }

    for (int i = 0; i < N ; i++){
        w[i] = w[i]/somme;
    }

    return w;

}


std::vector<double> profil_temperature_gaine(const std::vector<double>& T, double puissance, double H, int N, double D, double h){
    std::vector<double> w = poids_cosinus(H, N);
    double dz = H/N;
    double surface =  pi * D * dz ;
    std::vector<double> T_gaine(N);

    for (int i = 0; i < N; i++) {
        double P_maille = puissance * w[i] ;
        double q = P_maille / surface ;
        double T_eau = (T[i]+T[i+1])/2;
        T_gaine[i] = T_eau + q / h ;
    }
    return T_gaine;
}


std::vector<double> profil_temperature_centre(const std::vector<double>& T_gaine,
                                              double puissance, double H, int N,
                                              double r_pastille, double r_gaine_int,
                                              double r_gaine_ext, double k_gaine,
                                              double h_jeu, double k_UO2) {
    std::vector<double> w = poids_cosinus(H, N);
    double dz = H / N;
    std::vector<double> T_centre(N);

    for (int i = 0; i < N; i++) {
        double q_lin = puissance * w[i] / dz;  // puissance linéique [W/m]

        double dT_gaine    = q_lin * std::log(r_gaine_ext / r_gaine_int) / (2. * pi * k_gaine);
        double dT_jeu      = q_lin / (2. * pi * r_pastille * h_jeu);
        double dT_pastille = q_lin / (4. * pi * k_UO2);

        T_centre[i] = T_gaine[i] + dT_gaine + dT_jeu + dT_pastille;
    }
    return T_centre;
}