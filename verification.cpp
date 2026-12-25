#include <iostream>
#include <cmath>
#include <vector>
#include "constantes.hpp"
#include "canal.hpp"
#include "cinetique.hpp"
#include "crayon.hpp"
#include "couplage.hpp"
#include "eau.hpp"


double ecart(double code, double theorie) {
    return 100. * (code - theorie) / theorie;   
}

// n à t_final pour rho = 0.1 beta, avec un pas dt (cinétique 6 groupes)
double n_cinetique(double dt, double t_final, const ParametresCinetique& pc) {
    double beta_tot = 0.;
    for (int i = 0; i < 6; i++) beta_tot += pc.beta_i[i];

    double n = 1.;
    std::vector<double> C(6);
    for (int i = 0; i < 6; i++) C[i] = pc.beta_i[i] / (pc.temps_generation * pc.lambda_i[i]);

    int nb_pas = std::round(t_final / dt);
    for (int k = 0; k < nb_pas; k++) pas_cinetique_6g(n, C, 0.1 * beta_tot, dt, pc);
    return n;
}

// T centre de la pastille à t = 1 s avec M anneaux (départ à 500 °C)
double T_centre_pastille(int M, const Parametres& p) {
    std::vector<double> T(M, 500.);
    for (int k = 0; k < 1000; k++) pas_pastille(T, 27440., 500., 0.001, p);
    return T[0];
}

// Résout l'équation de Nordheim  rho = L*w + somme beta_i*w/(w+lambda_i)  par dichotomie
double omega_nordheim(double rho, const ParametresCinetique& pc) {
    double a = 1e-6, b = 1.;
    for (int k = 0; k < 200; k++) {
        double w = (a + b) / 2.;
        double f = pc.temps_generation * w - rho;
        for (int i = 0; i < 6; i++) {
            f += pc.beta_i[i] * w / (w + pc.lambda_i[i]);
        }
        if (f > 0.) b = w;   // w trop grand
        else        a = w;   // w trop petit
    }
    return (a + b) / 2.;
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


    // ---- Cas 3 : ordre en temps (Euler implicite) ----
    std::cout << "Cas 3 - Ordre en temps (cinetique, n a t = 1 s)" << std::endl;
    double n_ref = n_cinetique(1e-6, 1., pc);
    double erreur_prec = 0.;
    for (double dt_c : {0.1, 0.05, 0.025, 0.0125}) {
        double erreur = std::fabs(n_cinetique(dt_c, 1., pc) - n_ref);
        std::cout << "  dt = " << dt_c << "  erreur = " << erreur;
        if (erreur_prec > 0.) std::cout << "  ordre = " << std::log2(erreur_prec / erreur);
        std::cout << std::endl;
        erreur_prec = erreur;
    }

    // ---- Cas 4 : ordre en espace (volumes finis radiaux) ----
    std::cout << "Cas 4 - Ordre en espace (pastille, T centre a t = 1 s)" << std::endl;
    double T_ref = T_centre_pastille(320, p);
    erreur_prec = 0.;
    for (int M : {5, 10, 20, 40}) {
        double erreur = std::fabs(T_centre_pastille(M, p) - T_ref);
        std::cout << "  M = " << M << "  erreur = " << erreur;
        if (erreur_prec > 0.) std::cout << "  ordre = " << std::log2(erreur_prec / erreur);
        std::cout << std::endl;
        erreur_prec = erreur;
    }


        // ---- Cas 5 : période stable (Nordheim) ----
    double beta_t = 0.;
    for (int i = 0; i < 6; i++) beta_t += pc.beta_i[i];
    double rho5 = 0.1 * beta_t;
    double w_theorie = omega_nordheim(rho5, pc);

    double n5 = 1.;
    std::vector<double> C5(6);
    for (int i = 0; i < 6; i++) C5[i] = pc.beta_i[i] / (pc.temps_generation * pc.lambda_i[i]);
    double dt5 = 0.01;
    double n_300 = 0.;
    for (int k = 1; k <= 40000; k++) {            // jusqu'à 400 s
        pas_cinetique_6g(n5, C5, rho5, dt5, pc);
        if (k == 30000) n_300 = n5;              // t = 300 s
    }
    double w_code = std::log(n5 / n_300) / 100.;

    std::cout << "Cas 5 - Periode stable (rho = 0.1 beta)" << std::endl;
    std::cout << "  theorie : T = " << 1. / w_theorie << " s   code : T = " << 1. / w_code
              << " s   ecart = " << ecart(w_code, w_theorie) << " %" << std::endl;

    // ---- Cas 6 : bilan d'énergie global ----
    EtatCoeur e6 = etat_initial(10, p, pc);
    double dh_code = enthalpie(e6.T_canal[p.N - 1], p.pression) - enthalpie(p.T_entree, p.pression);
    double dh_theorie = p.puissance / p.debit;
    std::cout << "Cas 6 - Bilan d'energie (h sortie - h entree)" << std::endl;
    std::cout << "  theorie = " << dh_theorie << "  code = " << dh_code
              << "  ecart = " << ecart(dh_code, dh_theorie) << " %" << std::endl;

    return 0;
}