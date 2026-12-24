#include <vector>
#include <cmath>
#include "constantes.hpp"
#include "eau.hpp"


const std::vector<int> I_IF97 = {0,0,0,0,0,0,0,0,1,1,1,1,1,1,2,2,2,2,2,3,3,3,4,4,4,5,8,8,21,23,29,30,31,32};
const std::vector<int> J_IF97 = {-2,-1,0,1,2,3,4,5,-9,-7,-1,0,1,3,-3,0,1,3,17,-4,0,6,-5,-2,10,-8,-11,-6,-29,-31,-38,-39,-40,-41};
const std::vector<double> n_IF97 = {
     0.14632971213167,    -0.84548187169114,    -3.756360367204,      3.3855169168385,
    -0.95791963387872,     0.15772038513228,    -0.016616417199501,   8.1214629983568e-4,
     2.8319080123804e-4,  -6.0706301565874e-4,  -0.018990068218419,  -0.032529748770505,
    -0.021841717175414,   -5.283835796993e-5,   -4.7184321073267e-4, -3.0001780793026e-4,
     4.7661393906987e-5,  -4.4141845330846e-6,  -7.2694996297594e-16,-3.1679644845054e-5,
    -2.8270797985312e-6,  -8.5205128120103e-10, -2.2425281908e-6,    -6.5171222895601e-7,
    -1.4341729937924e-13, -4.0516996860117e-7,  -1.2734301741641e-9, -1.7424871230634e-10,
    -6.8762131295531e-19,  1.4478307828521e-20,  2.6335781662795e-23,-1.1947622640071e-23,
     1.8228094581404e-24, -9.3537087292458e-26};
const double R_eau = 461.526;   // J/kg/K

double masse_volumique(double T, double P) {
    double TK = T + zero_celsius;
    double pi_r = P / 16.53;
    double tau = 1386. / TK;

    double g_pi = 0.;   // dérivée de g par rapport à pi
    for (int k = 0; k < 34; k++) {
        g_pi += -n_IF97[k] * I_IF97[k] * std::pow(7.1 - pi_r, I_IF97[k] - 1) * std::pow(tau - 1.222, J_IF97[k]);
    }
    double v = pi_r * g_pi * R_eau * TK / (P * 1e6);   // volume massique m3/kg
    return 1. / v;
}

double enthalpie(double T, double P) {
    double TK = T + zero_celsius;
    double pi_r = P / 16.53;
    double tau = 1386. / TK;

    double g_tau = 0.;   // dérivée de g par rapport à tau
    for (int k = 0; k < 34; k++) {
        g_tau += n_IF97[k] * std::pow(7.1 - pi_r, I_IF97[k]) * J_IF97[k] * std::pow(tau - 1.222, J_IF97[k] - 1);
    }
    return tau * g_tau * R_eau * TK;
}

double capacite_thermique(double T, double P) {
    double TK = T + zero_celsius;
    double pi_r = P / 16.53;
    double tau = 1386. / TK;

    double g_tautau = 0.;   // dérivée seconde de g par rapport à tau
    for (int k = 0; k < 34; k++) {
        g_tautau += n_IF97[k] * std::pow(7.1 - pi_r, I_IF97[k]) * J_IF97[k] * (J_IF97[k] - 1) * std::pow(tau - 1.222, J_IF97[k] - 2);
    }
    return -tau * tau * g_tautau * R_eau;
}