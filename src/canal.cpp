#include <vector>
#include "canal.hpp"


double temperature_sortie(double T_entree, double puissance, double debit, double cp) {
    return T_entree + puissance / (debit*cp);
}


std::vector<double> profil_temperature(double T_entree, double puissance, double debit, double cp, int N) {
    std::vector<double> T(N+1);

    T[0] = T_entree;
    for (int i = 0; i < N ;i++ ){
        T[i+1] = T[i] + (puissance/N) / (debit*cp);
    }

    return T;

}