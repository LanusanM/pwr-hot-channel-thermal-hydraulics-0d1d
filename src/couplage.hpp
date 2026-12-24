#pragma once
#include "canal.hpp"
#include "cinetique.hpp"



struct EtatCoeur {
    double n;                                     // puissance relative
    std::vector<double> C;   // 6 groupes de précurseurs                                    // précurseurs
    std::vector<double> T_canal;                  // T eau en sortie de chaque maille (N valeurs)
    std::vector<std::vector<double>> T_pastille;  // T_pastille[i][j] : maille i, anneau j
};

double temperature_surface_pastille(double T_eau, double q_lin, const Parametres& p);
std::vector<double> puissance_lineique(double n, const Parametres& p);
EtatCoeur etat_initial(int M, const Parametres& p, const ParametresCinetique& pc);
double temperature_combustible_moyenne(const EtatCoeur& etat);
double temperature_moderateur_moyenne(const EtatCoeur& etat, const Parametres& p);
void pas_couple(EtatCoeur& etat, double rho_ext, double T_comb0, double T_mod0,
                double dt, const Parametres& p, const ParametresCinetique& pc);
void transitoire_couple_csv(double rho_ext, double t_final, double dt,const Parametres& p, 
                            const ParametresCinetique& pc,std::string nom_fichier);
void transitoire_perte_debit_csv(double tau_pompe, double t_arret, double t_final, double dt,
                                 const Parametres& p, const ParametresCinetique& pc,
                                 std::string nom_fichier);