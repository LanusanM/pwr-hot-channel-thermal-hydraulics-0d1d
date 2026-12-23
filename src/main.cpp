#include <iostream>
#include "canal.hpp"
#include "couplage.hpp"
#include "cinetique.hpp"

int main() {

    Parametres p;
    ParametresCinetique pc;

    std::cout << "Scenario 1 : insertion de 0.1 beta" << std::endl;
    transitoire_couple_csv(0.1 * pc.beta, 100., 0.01, p, pc, "insertion.csv");

    std::cout << "Scenario 2 : ejection de grappe (0.8 beta)" << std::endl;
    transitoire_couple_csv(0.8 * pc.beta, 10., 0.001, p, pc, "ejection.csv");

    std::cout << "Scenario 3 : perte de debit avec arret d'urgence a 1 s" << std::endl;
    transitoire_perte_debit_csv(5., 1., 10., 0.01, p, pc, "perte_debit.csv");

    std::cout << "Termine : insertion.csv, ejection.csv, perte_debit.csv" << std::endl;
    return 0;

}