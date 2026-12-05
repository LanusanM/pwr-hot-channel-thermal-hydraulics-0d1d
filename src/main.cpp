#include <iostream>
#include "cinetique.hpp"

int main() {

    ParametresCinetique pc;
    transitoire_csv(0.1 * pc.beta, 100., 1e-3, pc, "transitoire.csv");


}