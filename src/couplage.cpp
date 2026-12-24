#include <cmath>
#include <fstream> 
#include "couplage.hpp"
#include "constantes.hpp"
#include "cinetique.hpp"
#include "canal.hpp"
#include "crayon.hpp"
#include "dnbr.hpp"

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



EtatCoeur etat_initial(int M, const Parametres& p, const ParametresCinetique& pc) {
    double n = 1.;
    std::vector<double> C(6);
    for (int i = 0; i < 6; i++) {
        C[i] = pc.beta_i[i] / (pc.temps_generation * pc.lambda_i[i]);
    }

    std::vector<double> profil_init = profil_temperature_cosinus(p);
    std::vector<double> T_canal(profil_init.begin() + 1, profil_init.end());

    // convergence vers le régime permanent avec les propriétés IF97
    for (int k = 0; k < 200; k++) {
        pas_canal(T_canal, p.puissance, 1., p);
    }

    std::vector<double> q_lin = puissance_lineique(n, p);
    std::vector<std::vector<double>> T_pastille(p.N);

    for (int i = 0; i < p.N; i++) {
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



double temperature_combustible_moyenne(const EtatCoeur& etat) {
    int N = etat.T_pastille.size();
    int M = etat.T_pastille[0].size();

    double somme = 0.;
    for (int i = 0; i < N; i++) {
        double T_maille = 0.;
        for (int j = 0; j < M; j++) {
            T_maille += etat.T_pastille[i][j] * (2. * j + 1.) / (M * M);
        }
        somme += T_maille;
    }
    return somme / N;
}

double temperature_moderateur_moyenne(const EtatCoeur& etat, const Parametres& p) {
    double somme = 0.;
    for (int i = 0; i < p.N; i++) {
        double T_entree_maille;
        if (i == 0) {
            T_entree_maille = p.T_entree;
        } else {
            T_entree_maille = etat.T_canal[i - 1];
        }
        somme += (T_entree_maille + etat.T_canal[i]) / 2.;
    }
    return somme / p.N;
}


void pas_couple(EtatCoeur& etat, double rho_ext, double T_comb0, double T_mod0,
                double dt, const Parametres& p, const ParametresCinetique& pc) {

    double T_comb = temperature_combustible_moyenne(etat);
    double T_mod  = temperature_moderateur_moyenne(etat, p);

    double rho_cr = reactivite_contre_reaction(T_comb, T_mod, pc)
                  - reactivite_contre_reaction(T_comb0, T_mod0, pc);
    double rho = rho_ext + rho_cr;

    pas_cinetique_6g(etat.n, etat.C, rho, dt, pc);

    std::vector<double> q_lin = puissance_lineique(etat.n, p);

    for (int i = 0; i < p.N; i++) {
        double T_entree_maille;
        if (i == 0) {
            T_entree_maille = p.T_entree;
        } else {
            T_entree_maille = etat.T_canal[i - 1];
        }
        double T_eau = (T_entree_maille + etat.T_canal[i]) / 2.;
        double T_surf = temperature_surface_pastille(T_eau, q_lin[i], p);
        pas_pastille(etat.T_pastille[i], q_lin[i], T_surf, dt, p);
    }

    pas_canal(etat.T_canal, etat.n * p.puissance, dt, p);
}





void transitoire_couple_csv(double rho_ext, double t_final, double dt,
                            const Parametres& p, const ParametresCinetique& pc,
                            std::string nom_fichier) {

    EtatCoeur etat = etat_initial(10, p, pc);
    double T_comb0 = temperature_combustible_moyenne(etat);
    double T_mod0  = temperature_moderateur_moyenne(etat, p);

    std::ofstream fichier(nom_fichier);
        fichier << "t,n,T_comb,T_mod,T_centre_max,T_sortie,DNBR" << std::endl;

    int nb_pas = std::round(t_final / dt);
    for (int k = 0; k <= nb_pas; k++) {
        if (k > 0) {
            pas_couple(etat, rho_ext, T_comb0, T_mod0, dt, p, pc);
        }

        double T_centre_max = etat.T_pastille[0][0];
        for (int i = 1; i < p.N; i++) {
            if (etat.T_pastille[i][0] > T_centre_max) {
                T_centre_max = etat.T_pastille[i][0];
            }
        }

        fichier << k * dt << ","
                << etat.n << ","
                << temperature_combustible_moyenne(etat) << ","
                << temperature_moderateur_moyenne(etat, p) << ","
                << T_centre_max << ","
                << etat.T_canal[p.N - 1] << ","
                << dnbr_min(etat, p) << std::endl;
    }
}



void transitoire_perte_debit_csv(double tau_pompe, double t_arret, double t_final, double dt,
                                 const Parametres& p, const ParametresCinetique& pc,
                                 std::string nom_fichier) {
    EtatCoeur etat = etat_initial(10, p, pc);
    double T_comb0 = temperature_combustible_moyenne(etat);
    double T_mod0  = temperature_moderateur_moyenne(etat, p);

    std::ofstream fichier(nom_fichier);
    fichier << "t,debit,n,T_comb,T_mod,T_centre_max,T_sortie,DNBR" << std::endl;

    int nb_pas = std::round(t_final / dt);
    for (int k = 0; k <= nb_pas; k++) {
        double t = k * dt;

        // copie des paramètres avec le débit qui baisse
        Parametres p_t = p;
        p_t.debit = p.debit / (1. + t / tau_pompe);

        // arrêt d'urgence
        double rho_ext = 0.;
        if (t >= t_arret) {
            rho_ext = -0.05;
        }

        if (k > 0) {
            pas_couple(etat, rho_ext, T_comb0, T_mod0, dt, p_t, pc);
        }

        double T_centre_max = etat.T_pastille[0][0];
        for (int i = 1; i < p.N; i++) {
            if (etat.T_pastille[i][0] > T_centre_max) {
                T_centre_max = etat.T_pastille[i][0];
            }
        }

        fichier << t << ","
                << p_t.debit << ","
                << etat.n << ","
                << temperature_combustible_moyenne(etat) << ","
                << temperature_moderateur_moyenne(etat, p_t) << ","
                << T_centre_max << ","
                << etat.T_canal[p.N - 1] << ","
                << dnbr_min(etat, p_t) << std::endl;
    }
}

