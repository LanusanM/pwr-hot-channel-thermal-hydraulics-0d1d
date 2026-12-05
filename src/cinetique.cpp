#include <vector>
#include <cmath>
#include "cinetique.hpp"
#include "constantes.hpp"



double puissance_finale(double rho, double t_final, double dt, const ParametresCinetique& pc){
    double n = 1.;
    double C = pc.beta / (pc.lambda_prec*pc.temps_generation);

    int nb_pas = t_final / dt;

    for (int k = 0 ; k< nb_pas ; k++) {
        double dn = (rho - pc.beta) / pc.temps_generation * n + pc.lambda_prec * C;
        double dC = pc.beta / pc.temps_generation * n - pc.lambda_prec*C ;
        n += dt*dn;
        C += dt*dC;
    }
    return n;
}
