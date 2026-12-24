#include <iostream>
#include <cassert>
#include <cmath>
#include "constantes.hpp"
#include "canal.hpp"
#include "cinetique.hpp"
#include "thomas.hpp"
#include "crayon.hpp"
#include "couplage.hpp"
#include "dnbr.hpp"
#include "eau.hpp"



int main() {

    Parametres p;
    double T_s = temperature_sortie(p);
    std::vector<double> T_unif   = profil_temperature(p);
    std::vector<double> w        = poids_cosinus(p);
    std::vector<double> T        = profil_temperature_cosinus(p);
    std::vector<double> T_gaine  = profil_temperature_gaine(T, p);
    std::vector<double> T_centre = profil_temperature_centre(T_gaine, p);

    std::cout << "T sortie       = " << T_s << std::endl;          // 329.394
    std::cout << "T gaine maille 7  = " << T_gaine[7] << std::endl;  // 342.26
    std::cout << "T centre maille 5 = " << T_centre[5] << std::endl; // 1312.75  
    std::cout << "h = " << coefficient_echange(p) << std::endl; // 1312.75 



    ParametresCinetique pc;
    double rho = 0.1 * pc.beta;

      std::cout << " ////EXPLICITE//// " << std::endl; 

    std::cout << "n (rho = 0, 1 s)         = " << puissance_finale(0.,  1.,   1e-4, pc) << std::endl;  // 1
    std::cout << "n (saut prompt, 0.05 s)  = " << puissance_finale(rho, 0.05, 1e-4, pc) << std::endl;  // 1.1115
    std::cout << "n (rho = 0.1 beta, 1 s)  = " << puissance_finale(rho, 1.,   1e-4, pc) << std::endl;  // 1.1210

    std::cout << " ////IMPLICITE//// " << std::endl; 

    std::cout << "n (rho = 0, 1 s)         = " << puissance_finale_implicite(0.,  1.,   1e-4, pc) << std::endl;  // 1
    std::cout << "n (saut prompt, 0.05 s)  = " << puissance_finale_implicite(rho, 0.05, 1e-4, pc) << std::endl;  // 1.1115
    std::cout << "n (rho = 0.1 beta, 1 s)  = " << puissance_finale_implicite(rho, 1.,   1e-2, pc) << std::endl;  // 1.1210

    
    
    std::cout << "rho_cr (700, 310) = " << reactivite_contre_reaction(700., 310., pc) << std::endl;  // 0
    std::cout << "rho_cr (710, 310) = " << reactivite_contre_reaction(710., 310., pc) << std::endl;  // -2.5e-4
    std::cout << "rho_cr (700, 312) = " << reactivite_contre_reaction(700., 312., pc) << std::endl;  // -6e-4
    std::cout << "rho_cr (710, 312) = " << reactivite_contre_reaction(710., 312., pc) << std::endl;  // -8.5e-4



    double rho_ext = 0.1 * pc.beta;
    std::cout << "couplee, 1 s   = " << puissance_couplee(rho_ext, 1.,   1e-3, pc) << std::endl;  // 1.0419
    std::cout << "couplee, 10 s  = " << puissance_couplee(rho_ext, 10.,  1e-3, pc) << std::endl;  // 1.0508
    std::cout << "couplee, 100 s = " << puissance_couplee(rho_ext, 100., 1e-3, pc) << std::endl;  // 1.0665


    std::cout << "inertie, 1 s   = " << puissance_couplee_inertie(rho_ext, 1.,   1e-3, pc) << std::endl;  // 1.0875
    std::cout << "inertie, 10 s  = " << puissance_couplee_inertie(rho_ext, 10.,  1e-3, pc) << std::endl;  // 1.0573
    std::cout << "inertie, 100 s = " << puissance_couplee_inertie(rho_ext, 100., 1e-3, pc) << std::endl;  // 1.0666


    std::vector<double> profil_init = profil_temperature_cosinus(p);
    std::vector<double> T_canal(profil_init.begin() + 1, profil_init.end());   // T_canal[i] = sortie de la maille i

    for (int k = 0; k < 50; k++) pas_canal(T_canal, 71500., 0.01, p);  // 0.5 s
    std::cout << "T sortie 0.5 s = " << T_canal[p.N - 1] << std::endl;  // 332.016
    for (int k = 0; k < 50; k++) pas_canal(T_canal, 71500., 0.01, p);  // 1 s
    std::cout << "T sortie 1 s   = " << T_canal[p.N - 1] << std::endl;  // 333.235
    for (int k = 0; k < 400; k++) pas_canal(T_canal, 71500., 0.01, p); // 5 s
    std::cout << "T sortie 5 s   = " << T_canal[p.N - 1] << std::endl;  // 333.333

    std::vector<double> x = thomas({0., -1., -1.}, {2., 2., 2.}, {-1., -1., 0.}, {0., 0., 4.});
    std::cout << "thomas : x = " << x[0] << " " << x[1] << " " << x[2] << std::endl;  // 1 2 3

    std::vector<double> T_past = conduction_pastille(27440., 500., 10, p);
    std::cout << "T centre pastille = " << T_past[0] << std::endl;  // 1227.87


        // ---- pas_pastille (transitoire) ----
    std::vector<double> T_anneaux(10, 500.);   // 10 anneaux à 500 °C
    double dt_past = 0.1;
    double t_past = 0.;

    std::vector<double> instants = {1., 5., 20., 60.};
    for (double t_cible : instants) {
        int nb_pas = std::round((t_cible - t_past) / dt_past);
        for (int i = 0; i < nb_pas; i++) {
            pas_pastille(T_anneaux, 27440., 500., dt_past, p);
        }
        t_past = t_cible;
        std::cout << "pastille t = " << t_past << " s : T centre = " << T_anneaux[0] << std::endl;
    }
    // attendu : 664.67 / 1068.54 / 1226.64 / 1227.87

    std::cout << "T surface pastille = " << temperature_surface_pastille(310., 20000., p) << std::endl;  // 508.72

    std::vector<double> q_lin = puissance_lineique(1., p);
    std::cout << "q_lin maille 0 = " << q_lin[0] << std::endl;   // 4346.07
    std::cout << "q_lin maille 4 = " << q_lin[4] << std::endl;   // 27440

    double somme_q = 0.;
    for (int i = 0; i < p.N; i++) somme_q += q_lin[i] * p.H / p.N;
    std::cout << "somme q_lin*dz = " << somme_q << std::endl;    // 65000

    std::cout << "q_lin maille 4 (n=1.1) = " << puissance_lineique(1.1, p)[4] << std::endl;  // 30184

    EtatCoeur etat = etat_initial(10, p, pc);
    std::cout << "T centre pastille maille 4 = " << etat.T_pastille[4][0] << std::endl;            // 1307.17
    std::cout << "T comb moyenne = " << temperature_combustible_moyenne(etat) << std::endl;     // 724.05
    std::cout << "T mod moyenne  = " << temperature_moderateur_moyenne(etat, p) << std::endl;   // 309.70

    transitoire_couple_csv(0.1 * pc.beta, 100., 0.01, p, pc, "couple.csv");
    std::cout << "couple.csv ecrit" << std::endl;
    // 1re ligne : 0,1,724.05,309.70,1313.25,329.39
    // derniere  : 100,1.0388,740.88,310.46,1352.91,330.92

    std::cout << "CHF W-3 (x=-0.2) = " << flux_critique_W3(-0.2, p) << std::endl;   // 4.12519e+06
    std::cout << "CHF W-3 (x=0)    = " << flux_critique_W3(0., p) << std::endl;     // 2.21339e+06

    // on fait avancer etat de 100 s avec le couplage
    double T_comb0 = temperature_combustible_moyenne(etat);
    double T_mod0  = temperature_moderateur_moyenne(etat, p);
    for (int k = 0; k < 10000; k++) {
        pas_couple(etat, 0.1 * pc.beta, T_comb0, T_mod0, 0.01, p, pc);
    }
    std::cout << "n a 100 s        = " << etat.n << std::endl;              // 1.0388
    std::cout << "DNBR min a 100 s = " << dnbr_min(etat, p) << std::endl;   // 4.081

    transitoire_couple_csv(0.8 * pc.beta, 10., 0.001, p, pc, "ejection.csv");

    transitoire_perte_debit_csv(5., 1., 10., 0.01, p, pc, "perte_debit.csv");
    std::cout << "perte_debit.csv ecrit" << std::endl;
    // t=0.5 : debit 0.2727, n 0.9718, T sortie 330.25, DNBR 4.153
    // t=1   : debit 0.25,   n 0.1418, T sortie 332.09, DNBR 27.08
    // t=10  : debit 0.1,    n 0.0819, T sortie 299.60, DNBR 40.19

    double n6 = 1.;
    std::vector<double> C6(6);
    for (int i = 0; i < 6; i++) {
        C6[i] = pc.beta_i[i] / (pc.temps_generation * pc.lambda_i[i]);   // équilibre
    }
    double rho6 = 0.1 * 0.006502;
    double dt6 = 0.001;
    int k6 = 0;
    std::vector<double> instants6 = {0.05, 1., 10.};
    for (double t_cible : instants6) {
        int nb = std::round(t_cible / dt6);
        for (; k6 < nb; k6++) {
            pas_cinetique_6g(n6, C6, rho6, dt6, pc);
        }
        std::cout << "6 groupes t = " << t_cible << " s : n = " << n6 << std::endl;
    }
    // attendu : 1.1132 / 1.1478 / 1.3423

    std::cout.precision(9);
    std::cout << "IF97 v (300 K, 3 MPa)  = " << 1. / masse_volumique(26.85, 3.) << std::endl;   // 0.00100215168
    std::cout << "IF97 h (300 K, 3 MPa)  = " << enthalpie(26.85, 3.) << std::endl;              // 115331.273
    std::cout.precision(6);
    std::cout << "rho (290 C, 155 bar) = " << masse_volumique(290., 15.5) << std::endl;      // 746.201
    std::cout << "cp  (290 C, 155 bar) = " << capacite_thermique(290., 15.5) << std::endl;   // 5242.85
    std::cout << "rho (330 C, 155 bar) = " << masse_volumique(330., 15.5) << std::endl;      // 651.527
    std::cout << "cp  (330 C, 155 bar) = " << capacite_thermique(330., 15.5) << std::endl;   // 6759.02
      
    
    return 0;


}