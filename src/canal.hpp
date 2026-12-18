#pragma once
#include <vector>

struct Parametres {
    // Écoulement 
    double T_entree  = 290.;     // température d'entrée de l'eau [°C]
    double debit     = 0.3;      // débit massique [kg/s]
    double cp        = 5500.;    // capacité thermique de l'eau [J/(kg.K)]
    double h         = 35000.;   // coefficient d'échange gaine/eau [W/(m2.K)]

    // Puissance 
    double puissance = 65000.;   // puissance totale du crayon [W]

    // Géométrie 
    double H           = 3.66;     // hauteur chauffante [m]
    double D           = 9.5e-3;   // diamètre extérieur du crayon [m]
    double r_pastille  = 4.1e-3;   // rayon de la pastille [m]
    double r_gaine_int = 4.18e-3;  // rayon intérieur de la gaine [m]
    double r_gaine_ext = 4.75e-3;  // rayon extérieur de la gaine [m]

    // Matériaux 
    double k_gaine = 17.;    // conductivité du Zircaloy [W/(m.K)]
    double h_jeu   = 5000.;  // conductance du jeu pastille-gaine [W/(m2.K)]
    double k_UO2   = 3.;     // conductivité de l'UO2 [W/(m.K)]

    // Maillage 
    int N = 10;  // nombre de mailles 

    double pas = 12.6e-3;
    double mu = 8.6e-5;
    double k_eau = 0.54;
    double rho_eau = 705.; // (kg/m³, eau à 310 °C et 155 bar)

    double rho_UO2 = 10400.; 
    double cp_UO2 = 300.;

    double pression = 15.5;   // MPa
    double T_sat = 344.8;     // °C
    double h_f = 1630.;       // kJ/kg, enthalpie liquide saturé
    double h_fg = 966.;       // kJ/kg, chaleur latente

};



double temperature_sortie(const Parametres& p);
std::vector<double> profil_temperature(const Parametres& p);
std::vector<double> profil_temperature_cosinus(const Parametres& p);
std::vector<double> poids_cosinus(const Parametres& p);
std::vector<double> profil_temperature_gaine(const std::vector<double>& T, const Parametres& p);
std::vector<double> profil_temperature_centre(const std::vector<double>& T_gaine, const Parametres& p);
double coefficient_echange(const Parametres& p);
void pas_canal(std::vector<double>& T, double puissance, double dt, const Parametres& p);
double section_passage(const Parametres& p);

