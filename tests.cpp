#include <iostream>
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


    return 0;


}