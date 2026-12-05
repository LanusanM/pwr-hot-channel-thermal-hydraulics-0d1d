#include <iostream>
#include <cassert>
#include <cmath>
#include "constantes.hpp"
#include "canal.hpp"
#include "cinetique.hpp"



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

    std::cout << "n (rho = 0, 1 s)         = " << puissance_finale(0.,  1.,   1e-4, pc) << std::endl;  // 1
    std::cout << "n (saut prompt, 0.05 s)  = " << puissance_finale(rho, 0.05, 1e-4, pc) << std::endl;  // 1.1115
    std::cout << "n (rho = 0.1 beta, 1 s)  = " << puissance_finale(rho, 1.,   1e-2, pc) << std::endl;  // 1.1210


    std::cout << "n (rho = 0, 1 s)         = " << puissance_finale_implicite(0.,  1.,   1e-4, pc) << std::endl;  // 1
    std::cout << "n (saut prompt, 0.05 s)  = " << puissance_finale_implicite(rho, 0.05, 1e-4, pc) << std::endl;  // 1.1115
    std::cout << "n (rho = 0.1 beta, 1 s)  = " << puissance_finale_implicite(rho, 1.,   1e-2, pc) << std::endl;  // 1.1210
        
        
    
    return 0;


}