#include <iostream>
#include <cassert>
#include <cmath>
#include "constantes.hpp"
#include "canal.hpp"



int main() {

    double T = 100.;
    std::cout << "Code de thermohydraulique" << std::endl;
    std::cout << "T = " << T << std::endl;

    std::cout << "300 + K = " << zero_celsius + 300.0 << std::endl;
    std::cout << "g = " << gr << std::endl;
    std::cout << " bar " << bar_to_pa << std::endl;

    std::cout << " Tsortie = " << temperature_sortie(290., 65000., 0.3, 5500)  << std::endl;
    
    
    std::vector<double> Tvec = profil_temperature(290., 65000., 0.3, 5500., 10);
    std::cout << " Tsortie = " <<  Tvec[10] << std::endl;

    std::vector<double> Tvec2 = profil_temperature_cosinus(290., 65000., 0.3, 5500., 10., 10);
    std::cout << " Tsortie = " <<  Tvec2[10] << std::endl;
    std::cout << " Tsortie = " <<  Tvec2[5] << std::endl;




    // Test : température de gaine
    std::vector<double> Teved = profil_temperature_cosinus(290., 65000., 0.3, 5500., 3.66, 10);
    std::vector<double> T_gaine = profil_temperature_gaine(Teved, 65000., 3.66, 10, 9.5e-3, 35000.);

    // On cherche la maille la plus chaude
    double T_max = T_gaine[0];
    int i_max = 0;
    for (int i = 1; i < 10; i++) {
        if (T_gaine[i] > T_max) {
            T_max = T_gaine[i];
            i_max = i;
        }
    }

    assert(std::abs(T_max - 342.26) < 0.01);  // valeur attendue
    assert(i_max == 7);                        // au-dessus du milieu
    assert(T_max < 344.8);                     // pas d'ébullition à 155 bar



    return 0;


}