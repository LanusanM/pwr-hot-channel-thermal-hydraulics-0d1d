#pragma once

struct ParametresCinetique {

    double beta = 0.0065; // fraction de neutrons retardés
    double lambda_prec = 0.08; // décroissance des précurseurs
    double temps_generation = 2e-5; // temps de vie d'un neutron

    double alpha_D = -2.5;
    double alpha_M = -30.; 
    double T_comb_ref = 700. ; // température moyenne du combustible au nominal
    double T_mod_ref = 310. ; // température moyenne de l'eau au nominal

    double tau_comb = 5.; // temps caractéristique
    double T_entree = 290. ;
    double tau_mod = 2.;

    std::vector<double> beta_i   = {0.000215, 0.001424, 0.001274, 0.002568, 0.000748, 0.000273};
    std::vector<double> lambda_i = {0.0124, 0.0305, 0.111, 0.301, 1.14, 3.01};   // 1/s

};



double puissance_finale(double rho, double t_final, double dt, const ParametresCinetique& pc);
double puissance_finale_implicite(double rho, double t_final, double dt, const ParametresCinetique& pc);
double reactivite_contre_reaction(double T_comb, double T_mod, const ParametresCinetique& pc);
void pas_cinetique(double& n, double& C, double rho, double dt, const ParametresCinetique& pc);
double puissance_couplee(double rho_ext, double t_final, double dt, const ParametresCinetique& pc);
double puissance_couplee_inertie(double rho_ext, double t_final, double dt, const ParametresCinetique& pc);
void transitoire_csv(double rho_ext, double t_final, double dt, const ParametresCinetique& pc, const std::string& nom_fichier);
void pas_cinetique_6g(double& n, std::vector<double>& C, double rho, double dt, const ParametresCinetique& pc);

